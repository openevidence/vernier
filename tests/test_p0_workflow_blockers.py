"""SAM and BAM output, thread scaling, GFF3 and chromosome names that differ, and the tables written."""
from __future__ import annotations

import gzip
import shutil
import os
import random
import struct
import subprocess
import sys
import threading
import time
import zlib
from pathlib import Path

import anndata as ad
import numpy as np
import pytest

from vernier import Vernier
from vernier.chemistry import ChemistrySpec


def _parse_bgzf_bam(bam_path: Path) -> tuple[str, list[tuple[str, int]], list[dict]]:
    raw = bam_path.read_bytes()
    # Verify mandatory 28-byte BGZF EOF block
    eof_marker = bytes([
        0x1F, 0x8B, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xFF,
        0x06, 0x00, 0x42, 0x43, 0x02, 0x00, 0x1B, 0x00, 0x03, 0x00,
        0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    ])
    assert raw.endswith(eof_marker), "BAM file missing mandatory 28-byte BGZF EOF marker"

    # Decompress every BGZF block checking RFC-1952 framing, CRC32, and ISIZE
    out = bytearray()
    pos = 0
    while pos < len(raw):
        assert raw[pos : pos + 4] == b"\x1f\x8b\x08\x04", f"Bad BGZF magic at {pos}"
        xlen = struct.unpack_from("<H", raw, pos + 10)[0]
        assert xlen == 6 and raw[pos + 12 : pos + 14] == b"BC"
        bsize = struct.unpack_from("<H", raw, pos + 16)[0] + 1
        cdata = raw[pos + 18 : pos + bsize - 8]
        crc_exp, isize_exp = struct.unpack_from("<II", raw, pos + bsize - 8)
        dec = zlib.decompress(cdata, -15)
        assert len(dec) == isize_exp
        assert (zlib.crc32(dec) & 0xFFFFFFFF) == crc_exp
        out.extend(dec)
        pos += bsize

    buf = bytes(out)
    assert buf[:4] == b"BAM\x01", "Bad BAM magic"
    l_text = struct.unpack_from("<I", buf, 4)[0]
    header = buf[8 : 8 + l_text].decode("ascii")
    off = 8 + l_text
    n_ref = struct.unpack_from("<I", buf, off)[0]
    off += 4
    refs = []
    for _ in range(n_ref):
        l_name = struct.unpack_from("<I", buf, off)[0]
        off += 4
        rname = buf[off : off + l_name - 1].decode("ascii")
        off += l_name
        rlen = struct.unpack_from("<I", buf, off)[0]
        off += 4
        refs.append((rname, rlen))

    seq_lut = "=ACMGRSVTWYHKDBN"
    cig_lut = "MIDNSHP=X"
    recs = []
    while off < len(buf):
        bsize = struct.unpack_from("<I", buf, off)[0]
        off += 4
        end = off + bsize
        ref_id, pos0, l_rn, mapq, _bin, n_cig, flag, l_seq = struct.unpack_from("<iiBBHHHI", buf, off)
        p = off + 32
        qname = buf[p : p + l_rn - 1].decode("ascii")
        p += l_rn
        cigar = []
        for _ in range(n_cig):
            cv = struct.unpack_from("<I", buf, p)[0]
            p += 4
            cigar.append((cv >> 4, cig_lut[cv & 0xF]))
        seq_bytes = buf[p : p + (l_seq + 1) // 2]
        p += (l_seq + 1) // 2
        seq = "".join(seq_lut[(seq_bytes[i // 2] >> (4 if i % 2 == 0 else 0)) & 0xF] for i in range(l_seq))
        qual_raw = buf[p : p + l_seq]
        p += l_seq
        qual = "".join(chr(q + 33) for q in qual_raw)
        tags = {}
        while p < end:
            tkey = buf[p : p + 2].decode("ascii")
            ttype = chr(buf[p + 2])
            p += 3
            if ttype == "Z":
                z_end = buf.index(0, p)
                tags[tkey] = buf[p:z_end].decode("ascii")
                p = z_end + 1
            elif ttype == "i":
                tags[tkey] = struct.unpack_from("<i", buf, p)[0]
                p += 4
            elif ttype == "A":
                tags[tkey] = chr(buf[p])
                p += 1
            else:
                raise AssertionError(f"Unexpected BAM aux tag type {ttype!r}")
        recs.append({"qname": qname, "ref_id": ref_id, "pos0": pos0, "mapq": mapq, "flag": flag,
                     "cigar": cigar, "seq": seq, "qual": qual, "tags": tags})
        off = end
    return header, refs, recs


def _make_spliced_ref(tmp_path: Path, chrom_name: str = "chr1", gtf_chrom: str | None = None, as_gff3: bool = False):
    rng = random.Random(20261)
    rseq = lambda n: "".join(rng.choices("ACGT", k=n))
    flank = rseq(300)
    e1 = rseq(180)
    intron = "GT" + rseq(150) + "AG"
    e2 = rseq(180)
    tail = rseq(300)
    chrom = flank + e1 + intron + e2 + tail
    fa = tmp_path / "ref.fa"
    fa.write_text(f">{chrom_name}\n{chrom}\n")

    gc = gtf_chrom if gtf_chrom is not None else chrom_name
    e1_s, e1_e = len(flank) + 1, len(flank) + len(e1)
    e2_s, e2_e = e1_e + len(intron) + 1, e1_e + len(intron) + len(e2)
    if as_gff3:
        ann = tmp_path / "ref.gff3"
        ann.write_text(
            "##gff-version 3\n"
            f"{gc}\tsrc\tgene\t{e1_s}\t{e2_e}\t.\t+\t.\tID=GENE_GFF1;Name=ACTB_GFF\n"
            f"{gc}\tsrc\tmRNA\t{e1_s}\t{e2_e}\t.\t+\t.\tID=TX_GFF1;Parent=GENE_GFF1\n"
            f"{gc}\tsrc\texon\t{e1_s}\t{e1_e}\t.\t+\t.\tID=EX1;Parent=TX_GFF1\n"
            f"{gc}\tsrc\texon\t{e2_s}\t{e2_e}\t.\t+\t.\tID=EX2;Parent=TX_GFF1\n"
        )
    else:
        ann = tmp_path / "ref.gtf"
        ann.write_text(
            f'{gc}\tsrc\texon\t{e1_s}\t{e1_e}\t.\t+\t.\tgene_id "ENSG0001"; transcript_id "ENST0001"; gene_name "ACTB";\n'
            f'{gc}\tsrc\texon\t{e2_s}\t{e2_e}\t.\t+\t.\tgene_id "ENSG0001"; transcript_id "ENST0001"; gene_name "ACTB";\n'
        )
    return fa, ann, e1 + e2


def test_p0_2_sam_and_bgzf_bam_cellranger_tags_qual_and_correction(tmp_path: Path):
    fa, gtf, spliced_tx = _make_spliced_ref(tmp_path)
    v = Vernier.from_reference(str(fa), str(gtf), n_threads=2)

    # Dominant barcode & UMI plus 1-bp mutated barcode & 1-bp mutated UMI reads with real varying Phred qualities!
    cb_dom = "ACGTACGTACGTACGT"
    cb_mut = "ACGTACGTACGTACGA"  # 1-bp diff from cb_dom
    umi_dom = "TTTTTTTTAAAA"
    umi_mut = "TTTTTTTTAAAC"     # 1-bp diff from umi_dom

    # Spliced junction read spanning exon1->exon2 (positions 135..225 of spliced_tx)
    cdna_spl = spliced_tx[135:225]
    q_cdna = "".join(chr(33 + 25 + (i % 15)) for i in range(len(cdna_spl)))
    q_r1 = "I" * 28

    r1_p = tmp_path / "R1.fastq.gz"
    r2_p = tmp_path / "R2.fastq.gz"
    rng = random.Random(77)
    with gzip.open(r1_p, "wt") as f1, gzip.open(r2_p, "wt") as f2:
        idx_r = 0
        # 40 dominant CB + dominant UMI reads (ensures strong parent count for both CB and UMI correction)
        for _ in range(40):
            f1.write(f"@dom_{idx_r}\n{cb_dom}{umi_dom}\n+\n{q_r1}\n")
            f2.write(f"@dom_{idx_r}\n{cdna_spl}\n+\n{q_cdna}\n")
            idx_r += 1
        # 20 distinct UMIs on dominant CB so CB has >= 20 UMIs
        for k in range(20):
            u = "".join(rng.choices("ACGT", k=12))
            f1.write(f"@domu_{k}\n{cb_dom}{u}\n+\n{q_r1}\n")
            f2.write(f"@domu_{k}\n{cdna_spl}\n+\n{q_cdna}\n")
        # 2 mutated-CB reads (Hamming 1 to cb_dom)
        for k in range(2):
            f1.write(f"@mutcb_{k}\n{cb_mut}{umi_dom}\n+\n{q_r1}\n")
            f2.write(f"@mutcb_{k}\n{cdna_spl}\n+\n{q_cdna}\n")
        # 2 mutated-UMI reads on dominant CB (Hamming 1 to umi_dom)
        for k in range(2):
            f1.write(f"@mutumi_{k}\n{cb_dom}{umi_mut}\n+\n{q_r1}\n")
            f2.write(f"@mutumi_{k}\n{cdna_spl}\n+\n{q_cdna}\n")

    chem = ChemistrySpec(
        mode="paired", cb_stream=0,
        cb_spans=((0, 16),), umi_span=(16, 28), strand="forward",
    )
    sam_p = tmp_path / "out.sam"
    bam_p = tmp_path / "out.bam"
    adata_s = v.map_and_quantify([str(r1_p), str(r2_p)], chemistry=chem, out_sam=str(sam_p))
    adata_b = v.map_and_quantify([str(r1_p), str(r2_p)], chemistry=chem, out_sam=str(bam_p))

    # Schema and h5ad round-trip checks
    assert "is_cell" in adata_s.obs.columns
    assert np.array_equal(adata_s.obs["is_cell"].to_numpy(), adata_s.obs["p_cell"].to_numpy() >= 0.5)
    assert adata_s.uns["vernier"]["provenance_sha256"] == adata_s.uns["vernier_provenance"]["provenance_sha256"]
    h5_p = tmp_path / "roundtrip.h5ad"
    adata_s.write_h5ad(h5_p)
    reloaded = ad.read_h5ad(h5_p)
    assert "is_cell" in reloaded.obs.columns
    assert reloaded.uns["vernier"]["provenance_sha256"] == adata_s.uns["vernier"]["provenance_sha256"]
    assert np.allclose(adata_s.X.toarray(), adata_b.X.toarray())

    # Validate SAM contract
    sam_lines = sam_p.read_text().splitlines()
    hdr_lines = [l for l in sam_lines if l.startswith("@")]
    aln_lines = [l for l in sam_lines if not l.startswith("@")]
    assert any(l.startswith("@PG\tID:vernier\tPN:vernier\tVN:") for l in hdr_lines), f"Missing @PG header: {hdr_lines}"
    assert len(aln_lines) == 64

    by_qname = {}
    for l in aln_lines:
        cols = l.split("\t")
        assert cols[10] != "*" and len(cols[10]) == len(cols[9]), "QUAL must preserve real Phred scores"
        tags = {t[:2]: t[5:] for t in cols[11:]}
        by_qname[cols[0]] = (cols, tags)

    # Check mutated barcode read: CR:Z == cb_mut, CB:Z == cb_dom!
    mut_cb_cols, mut_cb_tags = by_qname["mutcb_0"]
    assert mut_cb_cols[10] == q_cdna
    assert mut_cb_tags["CR"] == cb_mut and mut_cb_tags["CB"] == cb_dom, f"Expected CB correction: {mut_cb_tags}"
    assert mut_cb_tags["GX"] == "ENSG0001" and mut_cb_tags["GN"] == "ACTB"
    assert mut_cb_tags["NH"] == "1" and mut_cb_tags["RE"] == "E" and mut_cb_tags["XS"] == "+"
    assert int(mut_cb_tags["xf"]) & 1 and int(mut_cb_tags["xf"]) & 8 and int(mut_cb_tags["xf"]) & 16

    # Check mutated UMI read: UR:Z == umi_mut, UB:Z == umi_dom!
    _, mut_umi_tags = by_qname["mutumi_0"]
    assert mut_umi_tags["UR"] == umi_mut and mut_umi_tags["UB"] == umi_dom, f"Expected UMI correction: {mut_umi_tags}"

    # Validate native BGZF .bam contract (strict binary RFC-1952 + BAMv1 decode!)
    bhdr, brefs, brecs = _parse_bgzf_bam(bam_p)
    if shutil.which("samtools"):
        assert subprocess.run(["samtools", "quickcheck", str(bam_p)], check=False).returncode == 0
    try:
        import pysam
        with pysam.AlignmentFile(str(bam_p), "rb", check_sq=False) as af:
            assert sum(1 for _ in af) == len(brecs)
    except ImportError:
        pass
    assert "@PG\tID:vernier\tPN:vernier\tVN:" in bhdr
    assert brefs == [("chr1", len(fa.read_text().splitlines()[1]))]
    assert len(brecs) == 64
    bam_map = {r["qname"]: r for r in brecs}
    assert bam_map["mutcb_0"]["qual"] == q_cdna
    assert bam_map["mutcb_0"]["tags"]["CR"] == cb_mut and bam_map["mutcb_0"]["tags"]["CB"] == cb_dom
    assert bam_map["mutumi_0"]["tags"]["UR"] == umi_mut and bam_map["mutumi_0"]["tags"]["UB"] == umi_dom
    assert bam_map["mutcb_0"]["tags"]["GX"] == "ENSG0001" and bam_map["mutcb_0"]["tags"]["GN"] == "ACTB"
    assert bam_map["mutcb_0"]["tags"]["NH"] == 1 and bam_map["mutcb_0"]["tags"]["RE"] == "E"
    assert bam_map["mutcb_0"]["tags"]["XS"] == "+" and bam_map["mutcb_0"]["tags"]["xf"] == 25


def test_p0_2_long_read_out_sam_and_bam(tmp_path: Path):
    fa, gtf, spliced_tx = _make_spliced_ref(tmp_path)
    v = Vernier.from_reference(str(fa), str(gtf), n_threads=2)
    anchor = "CTACACGACGCTCTTCCGATCT"
    cb_dom = "ACGTACGTACGTACGT"
    cb_mut = "ACGTACGTACGTACGA"
    umi_dom = "GGGGCCCCAAAA"
    lr_fq = tmp_path / "long.fastq.gz"
    q_cdna = "".join(chr(33 + 20 + (i % 10)) for i in range(len(spliced_tx)))
    with gzip.open(lr_fq, "wt") as f:
        for i in range(30):
            seq = anchor + cb_dom + umi_dom + "TTTTTTTTTT" + spliced_tx
            qual = "I" * (len(seq) - len(spliced_tx)) + q_cdna
            f.write(f"@lr_{i}\n{seq}\n+\n{qual}\n")
        seq_m = anchor + cb_mut + umi_dom + "TTTTTTTTTT" + spliced_tx
        qual_m = "I" * (len(seq_m) - len(spliced_tx)) + q_cdna
        f.write(f"@lr_mut\n{seq_m}\n+\n{qual_m}\n")

    chem = ChemistrySpec(
        mode="long", anchor_seq=anchor, cb_len=16, umi_len=12, strand="forward",
    )
    lr_sam = tmp_path / "lr.sam"
    lr_bam = tmp_path / "lr.bam"
    v.map_and_quantify([str(lr_fq)], chemistry=chem, out_sam=str(lr_sam))
    v.map_and_quantify([str(lr_fq)], chemistry=chem, out_sam=str(lr_bam))

    sam_alns = [l for l in lr_sam.read_text().splitlines() if not l.startswith("@")]
    assert len(sam_alns) == 31
    bhdr, _, brecs = _parse_bgzf_bam(lr_bam)
    assert "@PG\tID:vernier" in bhdr
    assert len(brecs) == 31
    lr_mut = {r["qname"]: r for r in brecs}["lr_mut"]
    assert lr_mut["qual"] == q_cdna[len(q_cdna) - len(lr_mut["seq"]) :]
    assert lr_mut["tags"]["CR"] == cb_mut and lr_mut["tags"]["CB"] == cb_dom
    assert lr_mut["tags"]["GX"] == "ENSG0001"


def test_p0_3_thread_budget_and_128_shard_determinism(tmp_path: Path):
    fa, gtf, spliced_tx = _make_spliced_ref(tmp_path)
    rng = random.Random(303)
    cbs = ["".join(rng.choices("ACGT", k=16)) for _ in range(40)]
    r1_p, r2_p = tmp_path / "R1.fastq.gz", tmp_path / "R2.fastq.gz"
    with gzip.open(r1_p, "wt") as f1, gzip.open(r2_p, "wt") as f2:
        for i in range(4000):
            cb = cbs[i % len(cbs)]
            umi = "".join(rng.choices("ACGT", k=12))
            off = (i * 7) % (len(spliced_tx) - 85)
            f1.write(f"@t{i}\n{cb}{umi}\n+\n{'I'*28}\n")
            f2.write(f"@t{i}\n{spliced_tx[off:off+85]}\n+\n{'I'*85}\n")

    chem = ChemistrySpec(mode="paired", cb_stream=0, cb_spans=((0, 16),), umi_span=(16, 28), strand="forward")
    # 1. Exact 1t == 4t == 8t determinism under N_SHARDS = 128 + parallel post-batch accumulation!
    outs = {}
    for nt in (1, 4, 8):
        v = Vernier.from_reference(str(fa), str(gtf), n_threads=nt)
        outs[nt] = v.map_and_quantify([str(r1_p), str(r2_p)], chemistry=chem)
    for nt in (4, 8):
        assert list(outs[1].obs_names) == list(outs[nt].obs_names)
        assert np.allclose(outs[1].X.toarray(), outs[nt].X.toarray(), atol=0.0)

    # 2. Live OS thread count budget check in a fresh subprocess: peak Threads <= nt + 4!
    idx_p = tmp_path / "t.vidx"
    Vernier.from_reference(str(fa), str(gtf), n_threads=2, save_index_path=str(idx_p))
    env = dict(os.environ)
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    env["PYTHONPATH"] = str(Path(__file__).resolve().parents[1] / "src") + (
        os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else ""
    )
    # Multi-piece >=2 MiB gzipped FASTQ so ParallelGzip spawns its full worker pool (catches nt+4 overruns at nt=16!)
    r1_mp, r2_mp = tmp_path / "R1_mp.fastq.gz", tmp_path / "R2_mp.fastq.gz"
    phreds = [chr(33 + 20 + (i % 20)) for i in range(85)]
    with gzip.open(r1_mp, "wt", compresslevel=1) as f1, gzip.open(r2_mp, "wt", compresslevel=1) as f2:
        for i in range(50000):
            cb = cbs[i % len(cbs)]
            umi = "".join(rng.choices("ACGT", k=12))
            off = (i * 7) % (len(spliced_tx) - 85)
            qv = "".join(rng.choices(phreds, k=85))
            f1.write(f"@m{i}\n{cb}{umi}\n+\n{qv[:28]}\n")
            f2.write(f"@m{i}\n{spliced_tx[off:off+85]}\n+\n{qv}\n")
    assert r2_mp.stat().st_size >= 2_000_000, f"Expected multi-piece gzip >=2 MiB, got {r2_mp.stat().st_size}"

    for nt in (4, 8, 16):
        env["OMP_NUM_THREADS"] = str(nt)
        proc = subprocess.Popen(
            [sys.executable, "-m", "vernier.cli", "map", "-x", str(idx_p),
             "-o", str(tmp_path / f"out_{nt}.h5ad"), "-t", str(nt), str(r1_mp), str(r2_mp)],
            env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
        )
        max_th = 0
        status_p = Path(f"/proc/{proc.pid}/status")
        while proc.poll() is None:
            try:
                for line in status_p.read_text().splitlines():
                    if line.startswith("Threads:"):
                        max_th = max(max_th, int(line.split()[1]))
                        break
            except OSError:
                break
            time.sleep(0.001)
        out_s, err_s = proc.communicate()
        assert proc.returncode == 0, err_s
        assert max_th <= nt + 4, f"Thread oversubscription at nt={nt}: observed peak {max_th} > {nt + 4}"


def test_p0_4_chr_mismatch_raises_explicit_error_and_gff3_loads_cleanly(tmp_path: Path):
    # 1. chr1 FASTA vs 1 GTF MUST fail loudly naming both contigs (NEVER build 0-gene .vidx with exit 0!)
    (tmp_path / "mis").mkdir(exist_ok=True)
    fa_mis, gtf_mis, _ = _make_spliced_ref(tmp_path / "mis", chrom_name="chr1", gtf_chrom="1", as_gff3=False)
    with pytest.raises(RuntimeError, match=r"No genes loaded.*chr1.*1|No genes loaded.*1.*chr1"):
        Vernier.from_reference(str(fa_mis), str(gtf_mis), n_threads=2)

    env = dict(os.environ)
    env["PYTHONPATH"] = str(Path(__file__).resolve().parents[1] / "src") + (
        os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else ""
    )
    p_cli = subprocess.run(
        [sys.executable, "-m", "vernier.cli", "index", "-g", str(fa_mis), "-a", str(gtf_mis),
         "-o", str(tmp_path / "bad.vidx"), "-t", "2"],
        env=env, capture_output=True, text=True,
    )
    assert p_cli.returncode != 0
    assert not (tmp_path / "bad.vidx").exists()

    # 2. GFF3 unquoted ID=/Parent=/Name= attributes load genes & exons cleanly and quantify!
    gff_dir = tmp_path / "gff3"
    gff_dir.mkdir(exist_ok=True)
    fa_g, gff_g, tx_g = _make_spliced_ref(gff_dir, chrom_name="chr1", as_gff3=True)
    v = Vernier.from_reference(str(fa_g), str(gff_g), n_threads=2)
    assert v.stats()["n_genes"] == 1
    r1_p, r2_p = gff_dir / "R1.fastq.gz", gff_dir / "R2.fastq.gz"
    with gzip.open(r1_p, "wt") as f1, gzip.open(r2_p, "wt") as f2:
        for i in range(40):
            umi = f"{'A'*8}{i//16:x}"[:10]
            f1.write(f"@g{i}\n{'ACGT'*4}AAACCCGGGT\n+\n{'I'*26}\n")
            f2.write(f"@g{i}\n{tx_g[135:225]}\n+\n{'I'*90}\n")
    chem = ChemistrySpec(mode="paired", cb_stream=0, cb_spans=((0, 16),), umi_span=(16, 26), strand="forward")
    ad_g = v.map_and_quantify([str(r1_p), str(r2_p)], chemistry=chem)
    assert list(ad_g.var["gene_id"]) == ["GENE_GFF1"]
    assert list(ad_g.var["gene_name"]) == ["ACTB_GFF"]
    assert float(ad_g.X.sum()) > 0.0


def test_omp_dynamic_and_thread_limit_no_silent_data_loss(tmp_path: Path) -> None:
    """Under OMP_DYNAMIC=TRUE or OMP_THREAD_LIMIT < n_threads, PacketTeam must execute every slot with zero data loss."""
    import json
    rng = random.Random(9001)
    rseq = lambda n: "".join(rng.choices("ACGT", k=n))
    chrom = rseq(300)
    exons = []
    gtf_lines = []
    for i in range(4):
        s = len(chrom) + 1; ex = rseq(200); chrom += ex; e = len(chrom); chrom += rseq(200)
        exons.append(ex)
        gtf_lines.append(f'chr1\tsrc\texon\t{s}\t{e}\t.\t+\t.\tgene_id "G{i+1}"; transcript_id "T{i+1}"; gene_name "GENE{i+1}";\n')
    fa, gtf, vidx = tmp_path / "r.fa", tmp_path / "r.gtf", tmp_path / "r.vidx"
    fa.write_text(f">chr1\n{chrom}\n")
    gtf.write_text("".join(gtf_lines))
    Vernier.from_reference(str(fa), str(gtf), n_threads=2).index.save(str(vidx))

    cbs = [rseq(16) for _ in range(50)]
    r1, r2 = tmp_path / "R1.fq.gz", tmp_path / "R2.fq.gz"
    with gzip.open(r1, "wt") as f1, gzip.open(r2, "wt") as f2:
        for idx in range(4000):
            cb = cbs[idx % 50]
            umi = rseq(12)
            cdna = exons[idx % 4][40:130]
            f1.write(f"@r{idx}\n{cb}{umi}\n+\n{'I'*28}\n")
            f2.write(f"@r{idx}\n{cdna}\n+\n{'I'*90}\n")

    probe_code = (
        "import json, sys; from vernier import ChemistrySpec, Vernier; "
        "v = Vernier.load_index(sys.argv[1], n_threads=8); "
        "chem = ChemistrySpec(mode='paired', cb_stream=0, cb_spans=((0,16),), umi_span=(16,28), strand='forward'); "
        "ad = v.map_and_quantify([sys.argv[2], sys.argv[3]], chemistry=chem); "
        "print(json.dumps({'n_obs': int(ad.n_obs), 'sum_X': round(float(ad.X.sum()), 2)}))"
    )
    src_root = str(Path(sys.modules["vernier"].__file__).resolve().parent.parent)
    base_env = {**os.environ, "PYTHONPATH": src_root}
    results = {}
    for label, extra_env in (
        ("normal", {"OMP_DYNAMIC": "FALSE"}),
        ("omp_dynamic", {"OMP_DYNAMIC": "TRUE"}),
        ("omp_limit2", {"OMP_THREAD_LIMIT": "2"}),
    ):
        env = {**base_env, **extra_env}
        if label != "omp_limit2":
            env.pop("OMP_THREAD_LIMIT", None)
        p = subprocess.run([sys.executable, "-c", probe_code, str(vidx), str(r1), str(r2)], env=env, capture_output=True, text=True, check=True)
        results[label] = json.loads([l for l in p.stdout.splitlines() if l.strip()][-1])
    assert results["normal"]["n_obs"] == 50 and abs(results["normal"]["sum_X"] - 4000.0) < 2.0
    assert results["omp_dynamic"] == results["normal"], f"OMP_DYNAMIC=TRUE dropped data: {results}"
    assert results["omp_limit2"] == results["normal"], f"OMP_THREAD_LIMIT=2 dropped data: {results}"


def test_unordered_gff3_and_emit_shards_sam_rejection(tmp_path: Path) -> None:
    """Unordered GFF3 (exon before mRNA before gene) resolves to 1 gene, and emit_shards+out_sam raises ValueError."""
    rng = random.Random(9002)
    rseq = lambda n: "".join(rng.choices("ACGT", k=n))
    flank, ex1, intr, ex2 = rseq(200), rseq(180), "GT" + rseq(100) + "AG", rseq(180)
    chrom = flank + ex1 + intr + ex2 + rseq(200)
    fa, gff = tmp_path / "u.fa", tmp_path / "unordered.gff3"
    fa.write_text(f">chr1\n{chrom}\n")
    e1s, e1e = len(flank) + 1, len(flank) + len(ex1)
    e2s, e2e = e1e + len(intr) + 1, e1e + len(intr) + len(ex2)
    gff.write_text(
        "##gff-version 3\n"
        f"chr1\tsrc\texon\t{e1s}\t{e1e}\t.\t+\t.\tID=EX1;Parent=TX_U1;Name=ENSE00001\n"
        f"chr1\tsrc\texon\t{e2s}\t{e2e}\t.\t+\t.\tID=EX2;Parent=TX_U1;Name=ENSE00002\n"
        f"chr1\tsrc\tmRNA\t{e1s}\t{e2e}\t.\t+\t.\tID=TX_U1;Parent=GENE_U1\n"
        f"chr1\tsrc\tgene\t{e1s}\t{e2e}\t.\t+\t.\tID=GENE_U1;Name=UNORD_G1\n"
    )
    v = Vernier.from_reference(str(fa), str(gff), n_threads=2)
    r1, r2 = tmp_path / "R1.fq.gz", tmp_path / "R2.fq.gz"
    cb = rseq(16)
    with gzip.open(r1, "wt") as f1, gzip.open(r2, "wt") as f2:
        for i in range(20):
            f1.write(f"@r{i}\n{cb}{rseq(12)}\n+\n{'I'*28}\n")
            f2.write(f"@r{i}\n{ex1[40:130]}\n+\n{'I'*90}\n")
    chem = ChemistrySpec(mode="paired", cb_stream=0, cb_spans=((0, 16),), umi_span=(16, 28), strand="forward")
    ad = v.map_and_quantify([str(r1), str(r2)], chemistry=chem)
    assert list(ad.var_names) == ["GENE_U1"], f"Unordered GFF3 split gene: {list(ad.var_names)}"
    assert list(ad.var["gene_name"]) == ["UNORD_G1"]
    assert abs(float(ad.X.sum()) - 20.0) < 0.05
    with pytest.raises(ValueError, match="emit_shards and out_sam cannot be combined"):
        v.map_and_quantify([str(r1), str(r2)], chemistry=chem, emit_shards=str(tmp_path / "s.vsh"), out_sam=str(tmp_path / "s.bam"))


def _rand_seq(rng: random.Random, n: int) -> str:
    return "".join(rng.choices("ACGT", k=n))


def test_thread_budget_with_omp_num_threads_unset(tmp_path: Path):
    """CLI -t N and Vernier.load_index(..., n_threads=N) enforce <= N + 4 OS threads even when OMP_NUM_THREADS is unset."""
    rng = random.Random(404)
    seq = _rand_seq(rng, 1000)
    fa, gtf = tmp_path / "g.fa", tmp_path / "g.gtf"
    fa.write_text(f">chr1\n{seq}\n")
    gtf.write_text('chr1\tsrc\texon\t51\t950\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; gene_name "G1";\n')
    vidx = tmp_path / "g.vidx"
    Vernier.from_reference(str(fa), str(gtf), n_threads=2).index.save(str(vidx))

    r1, r2 = tmp_path / "R1.fastq.gz", tmp_path / "R2.fastq.gz"
    cbs = [_rand_seq(rng, 16) for _ in range(40)]
    b1, b2 = [], []
    for i in range(6000):
        cb = cbs[i % 40]; umi = _rand_seq(rng, 12)
        st = rng.randint(50, 820)
        b1.append(f"@r{i}\n{cb}{umi}\n+\n{'I'*28}\n")
        b2.append(f"@r{i}\n{seq[st:st+100]}\n+\n{'I'*100}\n")
    with gzip.open(r1, "wt", compresslevel=1) as o1, gzip.open(r2, "wt", compresslevel=1) as o2:
        o1.write("".join(b1)); o2.write("".join(b2))

    script = r"""
import sys
from vernier import ChemistrySpec, Vernier
vidx, r1, r2, nt = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
v = Vernier.load_index(vidx, n_threads=nt)
sp = ChemistrySpec(mode="paired", cb_spans=[(0, 16)], umi_span=(16, 28))
ad = v.map_and_quantify([r1, r2], chemistry=sp, protocol_strand="forward")
assert ad.n_obs == 40
"""
    for nt in (4, 8):
        env = {k: v for k, v in os.environ.items() if k != "OMP_NUM_THREADS"}
        env["OPENBLAS_NUM_THREADS"] = "1"
        env["MKL_NUM_THREADS"] = "1"
        p = subprocess.Popen([sys.executable, "-c", script, str(vidx), str(r1), str(r2), str(nt)], env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        peak = 0
        while p.poll() is None:
            try:
                for line in Path(f"/proc/{p.pid}/status").read_text().splitlines():
                    if line.startswith("Threads:"):
                        peak = max(peak, int(line.split()[1]))
                        break
            except OSError:
                pass
            time.sleep(0.001)
        out, err = p.communicate()
        assert p.returncode == 0, f"nt={nt} failed:\n{out}\n{err}"
        assert peak <= nt + 4, f"OMP_NUM_THREADS unset nt={nt}: peak={peak} > {nt + 4}"


def test_gff3_multiparent_exons_and_general_feature_types(tmp_path: Path):
    """GFF3 comma-separated Parent=tx1,tx2 attaches exons to ALL listed transcripts, and ncRNA_gene/pseudogene link cleanly."""
    rng = random.Random(505)
    seq_l = list(_rand_seq(rng, 2000))
    seq_l[250:256] = list("GTAAGT")
    seq_l[686:700] = list("TTTTTTTTTTCCAG")
    seq = "".join(seq_l)
    fa, gff = tmp_path / "g.fa", tmp_path / "g.gff3"
    fa.write_text(f">chr1\n{seq}\n")
    gff.write_text(
        "##gff-version 3\n"
        "chr1\tsrc\texon\t101\t250\t.\t+\t.\tID=EX_SHARED;Parent=TX_A,TX_B\n"
        "chr1\tsrc\texon\t401\t550\t.\t+\t.\tID=EX_A2;Parent=TX_A\n"
        "chr1\tsrc\texon\t701\t850\t.\t+\t.\tID=EX_B2;Parent=TX_B\n"
        "chr1\tsrc\tmRNA\t101\t550\t.\t+\t.\tID=TX_A;Parent=GN_MULTI\n"
        "chr1\tsrc\tmRNA\t101\t850\t.\t+\t.\tID=TX_B;Parent=GN_MULTI\n"
        "chr1\tsrc\tgene\t101\t850\t.\t+\t.\tID=GN_MULTI;Name=MULTI_ISO\n"
        "chr1\tsrc\texon\t1101\t1300\t.\t+\t.\tID=EX_NC1;Parent=TX_NC1\n"
        "chr1\tsrc\tsnoRNA\t1101\t1300\t.\t+\t.\tID=TX_NC1;Parent=GN_NC1\n"
        "chr1\tsrc\tncRNA_gene\t1101\t1300\t.\t+\t.\tID=GN_NC1;Name=SNORD_TEST\n"
        "chr1\tsrc\texon\t1501\t1700\t.\t+\t.\tID=EX_PS1;Parent=TX_PS1\n"
        "chr1\tsrc\ttranscript\t1501\t1700\t.\t+\t.\tID=TX_PS1;Parent=GN_PS1\n"
        "chr1\tsrc\tpseudogene\t1501\t1700\t.\t+\t.\tID=GN_PS1;Name=PSEUDO_TEST\n"
    )
    v = Vernier.from_reference(str(fa), str(gff), n_threads=2)
    genes_meta, txs_meta = v.index.load_gene_and_tx_metadata()
    gmap = dict(zip(genes_meta["gene_id"], genes_meta["gene_name"]))
    assert gmap.get("GN_MULTI") == "MULTI_ISO"
    assert gmap.get("GN_NC1") == "SNORD_TEST"
    assert gmap.get("GN_PS1") == "PSEUDO_TEST"
    r1, r2 = tmp_path / "r1.fq.gz", tmp_path / "r2.fq.gz"
    # Read spanning EX_SHARED (101..250) -> EX_B2 (701..850) requires TX_B to have EX_SHARED from Parent=TX_A,TX_B!
    junc_b = seq[200:250] + seq[700:750]
    with gzip.open(r1, "wt") as o1, gzip.open(r2, "wt") as o2:
        for i in range(20):
            o1.write(f"@r{i}\nAAACCCAAGAAACACT{_rand_seq(rng, 12)}\n+\n{'I'*28}\n")
            o2.write(f"@r{i}\n{junc_b}\n+\n{'I'*len(junc_b)}\n")
    sp = ChemistrySpec(mode="paired", cb_spans=[(0, 16)], umi_span=(16, 28))
    ad = v.map_and_quantify([str(r1), str(r2)], chemistry=sp, protocol_strand="forward", compute_isoforms=True)
    tx_names = list(txs_meta)
    assert "TX_A" in tx_names and "TX_B" in tx_names
    tx_b_idx = tx_names.index("TX_B")
    X_iso = ad.uns["vernier_isoform_matrix"]
    assert float(X_iso[:, tx_b_idx].sum()) >= 15.0


def test_sam_bam_failfast_path_missing_qual_and_subclass_detect(tmp_path: Path):
    """Fail-fast on unwritable out_sam, preserve absent QUAL, and honor subclass detect_chemistry override."""
    rng = random.Random(606)
    seq = _rand_seq(rng, 1000)
    fa, gtf = tmp_path / "g.fa", tmp_path / "g.gtf"
    fa.write_text(f">chr1\n{seq}\n")
    gtf.write_text('chr1\tsrc\texon\t51\t950\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; gene_name "G1";\n')
    v = Vernier.from_reference(str(fa), str(gtf), n_threads=2)

    r1, r2 = tmp_path / "r1.fq.gz", tmp_path / "r2.fq.gz"
    with gzip.open(r1, "wt") as o1, gzip.open(r2, "wt") as o2:
        for i in range(10):
            o1.write(f"@r{i}\nAAACCCAAGAAACACT{_rand_seq(rng, 12)}\n+\n{'I'*28}\n")
            o2.write(f"@r{i}\n{seq[100:200]}\n+\n{'I'*100}\n")
    sp = ChemistrySpec(mode="paired", cb_spans=[(0, 16)], umi_span=(16, 28))

    bad_sam = tmp_path / "no_such_dir" / "out.bam"
    with pytest.raises(RuntimeError, match="Cannot open SAM/BAM output path"):
        v.map_and_quantify([str(r1), str(r2)], chemistry=sp, protocol_strand="forward", out_sam=str(bad_sam))

    called = []
    class SubVernier(Vernier):
        def detect_chemistry(self, *args, **kwargs):
            called.append(True)
            return sp
    sv = SubVernier(v.index, n_threads=2)
    ad = sv.map_and_quantify([str(r1), str(r2)], protocol_strand="forward")
    assert called == [True] and ad.n_obs == 1


def test_all_four_entry_points_thread_budget_and_subclass_detect(tmp_path):
    """All 4 documented entry points (load_index auto-detect, from_reference auto-detect,
    vernier probe -t, and vernier map -t) must stay <= nt + 4 OS threads both with
    OMP_NUM_THREADS unset and with OMP_NUM_THREADS=nt, while preserving 1-arg subclass detect_chemistry."""
    import gzip, os, random, subprocess, sys, time
    from vernier import Vernier

    rng = random.Random(202612301)
    exon = "".join(rng.choices("ACGT", k=400))
    chrom = "".join(rng.choices("ACGT", k=1000)) + exon + "".join(rng.choices("ACGT", k=1000))
    fa = tmp_path / "g.fa"; fa.write_text(f">chr1\n{chrom}\n")
    gtf = tmp_path / "g.gtf"
    gtf.write_text(
        'chr1\ttest\tgene\t1001\t1400\t.\t+\t.\tgene_id "G1"; gene_name "G1";\n'
        'chr1\ttest\ttranscript\t1001\t1400\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n'
        'chr1\ttest\texon\t1001\t1400\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n'
    )
    vidx = tmp_path / "g.vidx"
    Vernier.from_reference(str(fa), str(gtf), n_threads=2, save_index_path=str(vidx))

    # Multi-piece >= 3 MiB gzipped FASTQs so ParallelGzip activates cleanly!
    cbs = ["".join(rng.choices("ACGT", k=16)) for _ in range(40)]
    r1_p = tmp_path / "r1.fastq.gz"; r2_p = tmp_path / "r2.fastq.gz"
    with gzip.open(r1_p, "wt", compresslevel=1) as f1, gzip.open(r2_p, "wt", compresslevel=1) as f2:
        for i in range(45000):
            cb = cbs[i % len(cbs)]
            umi = "".join(rng.choices("ACGT", k=12))
            seq = exon[(i % 150) : (i % 150) + 120]
            f1.write(f"@r{i}\n{cb}{umi}\n+\n{'I' * 28}\n")
            f2.write(f"@r{i}\n{seq}\n+\n{'I' * len(seq)}\n")

    def measure_max_threads(cmd, env_extra):
        env = {k: v for k, v in os.environ.items() if k != "OMP_NUM_THREADS"}
        env.update({"OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"})
        env.update(env_extra)
        proc = subprocess.Popen(cmd, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        peak = 1
        st_p = f"/proc/{proc.pid}/status"
        while proc.poll() is None:
            try:
                with open(st_p) as fh:
                    for line in fh:
                        if line.startswith("Threads:"):
                            t = int(line.split()[1])
                            if t > peak:
                                peak = t
                            break
            except OSError:
                pass
            time.sleep(0.001)
        out, err = proc.communicate()
        assert proc.returncode == 0, f"cmd={cmd} rc={proc.returncode}\nSTDOUT:{out[-500:]}\nSTDERR:{err[-500:]}"
        return peak

    # 1 & 2. Python load_index(nt) & from_reference(nt) auto-detect (NO chemistry= arg!) at nt=4, 16 (OMP unset & set)
    for mode in ("load_index", "from_reference"):
        for nt in (4, 16):
            for omp_env in ({}, {"OMP_NUM_THREADS": str(nt)}):
                if mode == "load_index":
                    py = f"from vernier import Vernier; v = Vernier.load_index({str(vidx)!r}, n_threads={nt}); ad = v.map_and_quantify([{str(r1_p)!r}, {str(r2_p)!r}]); assert ad.X.sum() > 0"
                else:
                    py = f"from vernier import Vernier; v = Vernier.from_reference({str(fa)!r}, {str(gtf)!r}, n_threads={nt}); ad = v.map_and_quantify([{str(r1_p)!r}, {str(r2_p)!r}]); assert ad.X.sum() > 0"
                pk = measure_max_threads([sys.executable, "-c", py], omp_env)
                assert pk <= nt + 4, f"{mode} nt={nt} omp={omp_env} spawned {pk} threads (> {nt + 4})"

    # 3. CLI vernier probe -t 1 and -t 4 with OMP_NUM_THREADS unset!
    for nt in (1, 4):
        pk = measure_max_threads([sys.executable, "-m", "vernier.cli", "probe", "-t", str(nt), str(r1_p), str(r2_p)], {})
        assert pk <= nt + 4, f"vernier probe -t {nt} spawned {pk} threads (> {nt + 4})"

    # 4. CLI vernier map -t 4 and -t 16 with OMP_NUM_THREADS unset!
    for nt in (4, 16):
        oh = tmp_path / f"cli_{nt}.h5ad"
        pk = measure_max_threads([sys.executable, "-m", "vernier.cli", "map", "-x", str(vidx), "-o", str(oh), "-t", str(nt), str(r1_p), str(r2_p)], {})
        assert pk <= nt + 4, f"vernier map -t {nt} spawned {pk} threads (> {nt + 4})"

    # 5. Subclass 1-arg detect_chemistry override keeps working!
    class SubOneArg(Vernier):
        called = False
        def detect_chemistry(self, fastq_paths):
            SubOneArg.called = True
            return Vernier.detect_chemistry(fastq_paths, n_threads=self.n_threads)

    vs = SubOneArg.load_index(str(vidx), n_threads=2)
    ad_s = vs.map_and_quantify([str(r1_p), str(r2_p)])
    assert SubOneArg.called and float(ad_s.X.sum()) > 0.0


def test_gff3_v_gene_segment_child_does_not_create_phantom_gene(tmp_path):
    """Child *gene* transcript features with Parent= (V_gene_segment, D_gene_segment, J_gene_segment,
    C_gene_segment) must attach to their root Parent= gene rather than spawning a duplicate phantom gene."""
    import gzip, random
    from vernier import ChemistrySpec, Vernier

    rng = random.Random(202612302)
    ex_v = "".join(rng.choices("ACGT", k=300))
    chrom = "".join(rng.choices("ACGT", k=1000)) + ex_v + "".join(rng.choices("ACGT", k=1000))
    fa = tmp_path / "vseg.fa"; fa.write_text(f">chr14\n{chrom}\n")
    gff = tmp_path / "vseg.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "chr14\tENSEMBL\tgene\t1001\t1300\t.\t+\t.\tID=G_V;Name=IGHV1_2\n"
        "chr14\tENSEMBL\tV_gene_segment\t1001\t1300\t.\t+\t.\tID=TR_V;Parent=G_V;Name=IGHV1_2-201\n"
        "chr14\tENSEMBL\texon\t1001\t1300\t.\t+\t.\tID=EX_V;Parent=TR_V\n"
    )
    r1_p = tmp_path / "r1.fq.gz"; r2_p = tmp_path / "r2.fq.gz"
    with gzip.open(r1_p, "wt") as f1, gzip.open(r2_p, "wt") as f2:
        for k in range(40):
            umi = "".join(rng.choices("ACGT", k=12))
            f1.write(f"@r{k}\nACGTACGTACGTACGT{umi}\n+\n{'I' * 28}\n")
            f2.write(f"@r{k}\n{ex_v[40:140]}\n+\n{'I' * 100}\n")

    v = Vernier.from_reference(str(fa), str(gff), n_threads=2)
    spec = ChemistrySpec(mode="paired", cb_stream=0, cdna_stream=1, cb_spans=[(0, 16)], umi_span=(16, 28), cb_len=16, umi_len=12, strand="forward")
    ad = v.map_and_quantify([str(r1_p), str(r2_p)], chemistry=spec)
    assert list(ad.var_names) == ["G_V"], f"Phantom gene duplicated: {list(ad.var_names)}"
    assert str(ad.var["gene_name"].iloc[0]) == "IGHV1_2"
    assert abs(float(ad[:, "G_V"].X.sum()) - 40.0) < 0.05
