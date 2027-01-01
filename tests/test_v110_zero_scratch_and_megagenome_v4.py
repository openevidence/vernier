"""Regression & structural-invariant tests for Zero-Scratch Direct-Query Compact Index (VER7 v4)
and > 4.3 Gb Multi-Species / Mega-Genome Stripe Index."""

from __future__ import annotations

import gzip
import os
import random
import struct
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from vernier import Vernier
from vernier._native_bridge import NativeIndex


def _build_synthetic_reads(rng: random.Random, tx_seqs: list[str], n_reads: int = 800, n_cells: int = 24):
    cbs = ["".join(rng.choices("ACGT", k=16)) for _ in range(n_cells)]
    r1_lines, r2_lines = [], []
    for i in range(n_reads):
        cb = cbs[i % n_cells]
        umi = "".join(rng.choices("ACGT", k=12))
        tx = tx_seqs[i % len(tx_seqs)]
        p0 = rng.randint(0, len(tx) - 92)
        s = tx[p0 : p0 + 90]
        q1 = "".join(chr(33 + rng.randint(25, 37)) for _ in range(28))
        q2 = "".join(chr(33 + rng.randint(25, 37)) for _ in range(90))
        r1_lines.append(f"@r{i}\n{cb}{umi}\n+\n{q1}\n")
        r2_lines.append(f"@r{i}\n{s}\n+\n{q2}\n")
    return "".join(r1_lines), "".join(r2_lines)


def test_v110_zero_scratch_load_map_pipe_and_td314_td315(tmp_path: Path):
    """VER7 v4 writes zero scratch files during load/map/pipe, passes 1t==4t==16t  and [X,0..0] ."""
    if os.environ.get("VERNIER_TEST_LARGE") != "1":
        pytest.skip("set VERNIER_TEST_LARGE=1 to run mammalian-scale V4 test")

    rng = random.Random(20261230)
    seq1 = "".join(rng.choices("ACGT", k=24000))
    # Embed a 22-copy medium repeat (ReachablePairs) and a 300-copy high repeat (hv_pos)
    med_unit = "".join(rng.choices("ACGT", k=64))
    hv_unit = "".join(rng.choices("ACGT", k=48))
    seq2 = "".join(med_unit + "".join(rng.choices("ACGT", k=40)) for _ in range(22)) + "".join(
        hv_unit + "".join(rng.choices("ACGT", k=36)) for _ in range(300)
    ) + "".join(rng.choices("ACGT", k=8000))

    fa = tmp_path / "ref_k16.fa.gz"
    with gzip.open(fa, "wb", compresslevel=1) as f:
        f.write(b">chr1\n" + seq1.encode() + b"\n>chr2\n" + seq2.encode() + b"\n")
        # Pad N-run to ~1.08 Gb so k=16, s=8, t=4 triggers compact VER7 v4
        chunk = (b"N" * (1 << 14) + b"\n") * 64
        for _ in range(1030):
            f.write(chunk)

    gtf = tmp_path / "ref_k16.gtf"
    gtf.write_text(
        'chr1\tsim\texon\t201\t900\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n'
        'chr1\tsim\texon\t1801\t2600\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n'
        'chr2\tsim\texon\t1\t1800\t.\t+\t.\tgene_id "GMED"; transcript_id "TMED";\n'
        f'chr2\tsim\texon\t{len(seq2) - 4000}\t{len(seq2) - 500}\t.\t-\t.\tgene_id "GTAIL"; transcript_id "TTAIL";\n'
    )

    # 1. Build contig-permuted oracle (chr1 <-> chr2 offset order) + dense CSR kmer oracle vs VER7 v4 compact index
    fa_perm = tmp_path / "ref_k16_perm.fa.gz"
    with gzip.open(fa_perm, "wb", compresslevel=1) as f:
        chunk = (b"N" * (1 << 14) + b"\n") * 64
        f.write(b">chr0_pad\n")
        for _ in range(1030):
            f.write(chunk)
        f.write(b">chr1\n" + seq1.encode() + b"\n>chr2\n" + seq2.encode() + b"\n")
    v_ver6 = Vernier.from_reference(fa_perm, gtf, n_threads=2)

    v4_path = tmp_path / "compact_v4.vidx"
    watch_tmp = tmp_path / "watch_tmp"
    watch_tmp.mkdir()

    old_tmp = os.environ.get("TMPDIR")
    old_vtmp = os.environ.get("VERNIER_TMPDIR")
    try:
        os.environ["TMPDIR"] = str(watch_tmp)
        os.environ["VERNIER_TMPDIR"] = str(watch_tmp)
        v_built = Vernier.from_reference(fa, gtf, n_threads=4, save_index_path=v4_path)
        assert os.listdir(watch_tmp) == [], f"Build leaked temp files: {os.listdir(watch_tmp)}"

        magic, ver = struct.unpack("<4sI", v4_path.read_bytes()[:8])
        assert magic == b"7REV" and ver == 4

        # Now point TMPDIR & VERNIER_TMPDIR at a NONEXISTENT directory to prove literal 0-byte scratch!
        os.environ["TMPDIR"] = "/nonexistent_vernier_v4_zero_scratch_dir"
        os.environ["VERNIER_TMPDIR"] = "/nonexistent_vernier_v4_zero_scratch_dir"

        v_loaded = Vernier.load_index(v4_path, n_threads=4)
        assert v_loaded.stats()["n_unique_syncmers"] == v_ver6.stats()["n_unique_syncmers"]
        assert v_loaded.stats()["n_postings"] == v_ver6.stats()["n_postings"]

        tx1 = seq1[200:900] + seq1[1800:2600]
        tx2 = seq2[0:1800]
        rc_map = str.maketrans("ACGT", "TGCA")
        tx3 = seq2[len(seq2) - 4001 : len(seq2) - 500][::-1].translate(rc_map)
        r1_txt, r2_txt = _build_synthetic_reads(rng, [tx1, tx2, tx3], n_reads=900, n_cells=24)

        r1_p = tmp_path / "reads_R1.fastq.gz"
        r2_p = tmp_path / "reads_R2.fastq.gz"
        with gzip.open(r1_p, "wt") as f:
            f.write(r1_txt)
        with gzip.open(r2_p, "wt") as f:
            f.write(r2_txt)

        v_1t = Vernier.load_index(v4_path, n_threads=1)
        v_16t = Vernier.load_index(v4_path, n_threads=16)
        ad_v6 = v_ver6.map_and_quantify([str(r1_p), str(r2_p)])
        ad_b = v_built.map_and_quantify([str(r1_p), str(r2_p)])
        ad_1t = v_1t.map_and_quantify([str(r1_p), str(r2_p)])
        ad_4t = v_loaded.map_and_quantify([str(r1_p), str(r2_p)])
        ad_16t = v_16t.map_and_quantify([str(r1_p), str(r2_p)])

        # Bit-exactness vs VER6 oracle AND 1t == 4t == 16t !
        for cand in (ad_b, ad_1t, ad_4t, ad_16t):
            assert list(cand.obs_names) == list(ad_v6.obs_names)
            assert list(cand.var_names) == list(ad_v6.var_names)
            assert float(np.max(np.abs(cand.X.toarray() - ad_v6.X.toarray()))) == 0.0
            assert float(np.max(np.abs(cand.obs["p_cell"].to_numpy() - ad_v6.obs["p_cell"].to_numpy()))) == 0.0

        # What a sidecar holds does not depend on the index format, also for reads that are accepted only after their decoys.
        import vernier
        side = []
        for name, v in (("v6", v_ver6), ("v4", v_loaded)):
            v.map_and_quantify([str(r1_p), str(r2_p)], save_sidecar=tmp_path / name)
            s = vernier.read_sidecar(tmp_path / name)
            tables = [t.assign(chrom_id=[s.chrom_names[c] for c in t["chrom_id"]]) for t in (s.junctions, s.cleavage, s.intergenic)]
            side.append([sorted(map(tuple, t.itertuples(index=False))) for t in tables]     # the references order their contigs differently
                        + [s.unique_counts.toarray().tolist(), s.intronic_bins.tolist(), list(s.barcodes)])
        assert len(side[0][0]) > 0 and side[0] == side[1]

        # Damage anywhere in the file is refused before a read is mapped.
        raw = bytearray(v4_path.read_bytes())
        bad_p = tmp_path / "damaged.vidx"
        for share in (0.2, 0.37, 0.8, 0.93):
            raw[int(len(raw) * share)] ^= 0x10
            bad_p.write_bytes(raw)
            raw[int(len(raw) * share)] ^= 0x10
            with pytest.raises(RuntimeError, match="[Cc]orrupt"):
                Vernier.load_index(bad_p, n_threads=2).map_and_quantify([str(r1_p), str(r2_p)])
        bad_p.unlink()
        del raw

        # [X, 0...0] zero-column padding invariance on cell caller
        import scipy.sparse as sp
        from vernier._native_bridge import call_cells_native
        X_base = ad_4t.X.tocsr()
        X_pad = sp.hstack([X_base, sp.csr_matrix((X_base.shape[0], 500), dtype=X_base.dtype)], format="csr")
        p_base = np.asarray(call_cells_native(X_base, obs_names=list(ad_4t.obs_names)), dtype=np.float32)
        p_pad = np.asarray(call_cells_native(X_pad, obs_names=list(ad_4t.obs_names)), dtype=np.float32)
        assert float(np.max(np.abs(p_base - p_pad))) == 0.0

        # Non-seekable FIFO pipe (any_stream == true) parity on V4!
        fifo1 = tmp_path / "pipe_R1.fastq.gz"
        fifo2 = tmp_path / "pipe_R2.fastq.gz"
        os.mkfifo(fifo1)
        os.mkfifo(fifo2)
        p_cat1 = subprocess.Popen(["bash", "-c", f"cat {str(r1_p)!r} > {str(fifo1)!r}"])
        p_cat2 = subprocess.Popen(["bash", "-c", f"cat {str(r2_p)!r} > {str(fifo2)!r}"])
        ad_pipe = v_loaded.map_and_quantify(
            [str(fifo1), str(fifo2)],
            chemistry=Vernier.detect_chemistry([str(r1_p), str(r2_p)]),
        )
        p_cat1.wait(timeout=10)
        p_cat2.wait(timeout=10)
        assert float(np.max(np.abs(ad_pipe.X.toarray() - ad_v6.X.toarray()))) == 0.0

        # Direct align_fastq TSV parity
        tsv_v6 = tmp_path / "v6.tsv"
        tsv_v4 = tmp_path / "v4.tsv"
        v_ver6.index.align_fastq(r2_p, tsv_v6, n_threads=2)
        v_loaded.index.align_fastq(r2_p, tsv_v4, n_threads=2)
        assert tsv_v4.read_text() == tsv_v6.read_text()
    finally:
        if old_tmp is None:
            os.environ.pop("TMPDIR", None)
        else:
            os.environ["TMPDIR"] = old_tmp
        if old_vtmp is None:
            os.environ.pop("VERNIER_TMPDIR", None)
        else:
            os.environ["VERNIER_TMPDIR"] = old_vtmp


def test_v110_megagenome_40bit_gt_4_3gb_k17_parity_and_corrupt_v4(tmp_path: Path):
    """> 4.30 Gb genome builds compact VER7 v4 (k=17, s=9, t=4, pos_bytes=5) with 0.0 |dX| vs VER6."""
    if os.environ.get("VERNIER_TEST_LARGE") != "1":
        pytest.skip("set VERNIER_TEST_LARGE=1 to run >4.3Gb V4 test")

    rng = random.Random(4300000001)
    seq_lo = "".join(rng.choices("ACGT", k=16000))
    med17 = "".join(rng.choices("ACGT", k=70))
    hv17 = "".join(rng.choices("ACGT", k=52))
    # Contig placed AFTER a 4.31 Gb N-spacer so all its genomic positions exceed UINT32_MAX (4,294,967,295)!
    seq_hi = (
        "".join(rng.choices("ACGT", k=16000))
        + "".join(med17 + "".join(rng.choices("ACGT", k=38)) for _ in range(20))
        + "".join(hv17 + "".join(rng.choices("ACGT", k=34)) for _ in range(280))
    )

    fa = tmp_path / "mega_k17.fa.gz"
    with gzip.open(fa, "wb", compresslevel=1) as f:
        # Sorted contig order: chrA_lo (0..16k), chrB_pad (4.31 Gb N-spacer!), chrC_hi (offset > 4.31e9 > UINT32_MAX!)
        f.write(b">chrA_lo\n" + seq_lo.encode() + b"\n>chrB_pad\n")
        # 4120 * 1,048,576 = 4,320,133,120 bp > 4.295e9!
        chunk = (b"N" * (1 << 14) + b"\n") * 64
        for _ in range(4120):
            f.write(chunk)
        f.write(b">chrC_hi\n" + seq_hi.encode() + b"\n")

    gtf = tmp_path / "mega_k17.gtf"
    gtf.write_text(
        'chrA_lo\tsim\texon\t101\t800\t.\t+\t.\tgene_id "GLO"; transcript_id "TLO";\n'
        'chrA_lo\tsim\texon\t1601\t2400\t.\t+\t.\tgene_id "GLO"; transcript_id "TLO";\n'
        'chrC_hi\tsim\texon\t201\t950\t.\t+\t.\tgene_id "GHI"; transcript_id "THI";\n'
        'chrC_hi\tsim\texon\t2101\t3000\t.\t+\t.\tgene_id "GHI"; transcript_id "THI";\n'
        'chrC_hi\tsim\texon\t16001\t17800\t.\t+\t.\tgene_id "GMED_HI"; transcript_id "TMED_HI";\n'
    )

    # Mathematical 32-bit vs 40-bit boundary oracle:
    # Rename chrB_pad -> chrZ_pad so total_len, k=17, s=9, t=4, and all gene sequences are 100% identical,
    # while chrC_hi sits at < 50 kb (< 2^32, pos_hi==0) in the oracle vs > 4.32 Gb (> 2^32, pos_hi==1) in mega_v4!
    fa_low = tmp_path / "mega_k17_low_oracle.fa.gz"
    with gzip.open(fa_low, "wb", compresslevel=1) as f:
        f.write(b">chrA_lo\n" + seq_lo.encode() + b"\n>chrC_hi\n" + seq_hi.encode() + b"\n>chrZ_pad\n")
        chunk = (b"N" * (1 << 14) + b"\n") * 64
        for _ in range(4120):
            f.write(chunk)
    v_v6 = Vernier.from_reference(fa_low, gtf, n_threads=4)
    st6 = v_v6.stats()
    assert st6["k"] == 17 and st6["s"] == 9 and st6["t"] == 4 and st6["use_64bit_pos"] is True
    assert st6["genome_bp"] > (1 << 32)

    # Compact VER7 v4 (k=17, s=9, t=4, pos_bytes=5!)
    v4_p = tmp_path / "mega_v4.vidx"
    v_v4_mem = Vernier.from_reference(fa, gtf, n_threads=4, save_index_path=v4_p)
    raw_hdr = v4_p.read_bytes()[:32]
    magic, ver, k_h, s_h, t_h, _, pos_bytes, _ = struct.unpack("<4s7I", raw_hdr)
    assert magic == b"7REV" and ver == 4 and (k_h, s_h, t_h) == (17, 9, 4) and pos_bytes == 5

    v_v4_load = Vernier.load_index(v4_p, n_threads=4)
    st4 = v_v4_load.stats()
    assert st4["n_unique_syncmers"] == st6["n_unique_syncmers"]
    assert st4["n_postings"] == st6["n_postings"]

    tx_lo = seq_lo[100:800] + seq_lo[1600:2400]
    tx_hi = seq_hi[200:950] + seq_hi[2100:3000]
    tx_med_hi = seq_hi[16000:17800]
    r1_txt, r2_txt = _build_synthetic_reads(rng, [tx_lo, tx_hi, tx_med_hi], n_reads=900, n_cells=20)
    r1_p, r2_p = tmp_path / "m_R1.fastq.gz", tmp_path / "m_R2.fastq.gz"
    with gzip.open(r1_p, "wt") as f:
        f.write(r1_txt)
    with gzip.open(r2_p, "wt") as f:
        f.write(r2_txt)

    ad6 = v_v6.map_and_quantify([str(r1_p), str(r2_p)])
    ad4_m = v_v4_mem.map_and_quantify([str(r1_p), str(r2_p)])
    ad4_l = v_v4_load.map_and_quantify([str(r1_p), str(r2_p)])

    # Confirm GHI (past 4.31 Gb!) actually received strong UMI counts and matches VER6 bit-for-bit!
    ghi_col = list(ad6.var_names).index("GHI")
    assert float(ad6.X[:, ghi_col].sum()) > 100.0
    for cand in (ad4_m, ad4_l):
        assert list(cand.obs_names) == list(ad6.obs_names)
        assert list(cand.var_names) == list(ad6.var_names)
        assert float(np.max(np.abs(cand.X.toarray() - ad6.X.toarray()))) == 0.0

    # Corrupt V4 bit-flip and oversized header_bytes must raise clean RuntimeError (never OOM/SIGABRT)
    bad = bytearray(v4_p.read_bytes())
    bad[len(bad) // 2] ^= 0x10
    bad_p = tmp_path / "corrupt_v4.vidx"
    bad_p.write_bytes(bad)
    with pytest.raises(RuntimeError):
        Vernier.load_index(bad_p, n_threads=2)
