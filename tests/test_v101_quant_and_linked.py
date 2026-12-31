"""Regression tests for VERNIER v1.0.1 scale-matched genic prior, explicit shard flag, and linked-barcode metadata."""
from __future__ import annotations

import gzip
import hashlib
import random
import struct
import warnings
from pathlib import Path

import numpy as np

from vernier import Vernier
from vernier.chemistry import ChemistrySpec
from vernier.quantify import _deconvolve_barcodes_whitelist_free


def test_qdup_empirical_formula_and_sharded_linked_decode_warning(tmp_path: Path) -> None:
    """Verify: (1) empirical q_dup handles zero-duplicate parents cleanly; (2) real __LINKED__
    direct and sharded merge_shards() runs emit UserWarning when linked_decode_rate < 0.70;
    (3) mixed-version [new, old] shard merges intersect SHARD_FLAG_HAS_EXT_STATS cleanly
    (rate == 1.0, zero spurious warnings)."""
    import gzip, random, struct, warnings
    from vernier import Vernier
    from vernier.chemistry import ChemistrySpec
    from vernier.quantify import _deconvolve_barcodes_whitelist_free

    # 1. Empirical q_dup on zero-duplicate parent (50 reads / 50 unique UMIs)
    parent_cb, child_cb = "ACGTACGTACGTACGT", "ACGTACGTACGTACGA"
    cb_reads = {
        parent_cb: [(f"U{i:09d}", (0,), (0,), 0, 1.0) for i in range(50)],
        child_cb: [("U000000000", (0,), (0,), 0, 1.0)],
    }
    res = _deconvolve_barcodes_whitelist_free(cb_reads, allow_indel=False, has_umi=True)
    assert child_cb in res

    # 2. Real staggered 3-part split-pool layout (triggers native __LINKED__ layout in detect_chemistry!)
    rng = random.Random(91503)
    rs = lambda n: "".join(rng.choices("ACGT", k=n))
    seq = rs(3000)
    fa, gtf = tmp_path / "m.fa", tmp_path / "m.gtf"
    fa.write_text(f">chr1\n{seq}\n")
    gtf.write_text(
        'chr1\tv\tgene\t501\t1500\t.\t+\t.\tgene_id "GM"; gene_name "GM";\n'
        'chr1\tv\ttranscript\t501\t1500\t.\t+\t.\tgene_id "GM"; transcript_id "GM.1";\n'
        'chr1\tv\texon\t501\t1500\t.\t+\t.\tgene_id "GM"; transcript_id "GM.1";\n'
    )
    l1_seq, l2_seq = "GTGGCCGATGTTTCGCATCGGCGTACGACT", "ATCCACGTGCTTGAGAGGCCAGAGCATTCG"
    b1_pool = [rs(8) for _ in range(12)]
    b2_pool = [rs(8) for _ in range(12)]
    b3_pool = [rs(8) for _ in range(12)]
    shifts = ["", "A", "GT"]
    p1, p2 = tmp_path / "p1.fq.gz", tmp_path / "p2.fq.gz"
    with gzip.open(p1, "wt") as f1, gzip.open(p2, "wt") as f2:
        for i in range(2500):
            u = rs(10)
            sh = shifts[i % 3]
            q1 = sh + u + b1_pool[i % 12] + l1_seq + b2_pool[(i // 3) % 12] + l2_seq + b3_pool[(i // 7) % 12]
            q2 = seq[520 + (i * 17) % 800 : 610 + (i * 17) % 800]
            f1.write(f"@p{i}\n{q1}\n+\n{'I'*len(q1)}\n"); f2.write(f"@p{i}\n{q2}\n+\n{'I'*len(q2)}\n")
    v = Vernier.from_reference(str(fa), str(gtf), n_threads=2)
    chem_ok = v.detect_chemistry([str(p1), str(p2)])
    assert chem_ok.anchor_spec and chem_ok.anchor_spec.startswith("__LINKED__"), f"Expected __LINKED__, got {chem_ok}"

    # Low-decode file: 30% valid linked reads, 70% scrambled linkers -> linked_decode_rate ~ 0.30 < 0.70
    l1, l2 = tmp_path / "l1.fq.gz", tmp_path / "l2.fq.gz"
    bad1, bad2 = "C" * len(l1_seq), "G" * len(l2_seq)
    with gzip.open(l1, "wt") as f1, gzip.open(l2, "wt") as f2:
        for i in range(100):
            u = rs(10); sh = shifts[i % 3]
            lk1, lk2 = (l1_seq, l2_seq) if i < 30 else (bad1, bad2)
            q1 = sh + u + b1_pool[i % 12] + lk1 + b2_pool[(i // 3) % 12] + lk2 + b3_pool[(i // 7) % 12]
            q2 = seq[520 + (i * 17) % 800 : 610 + (i * 17) % 800]
            f1.write(f"@l{i}\n{q1}\n+\n{'I'*len(q1)}\n"); f2.write(f"@l{i}\n{q2}\n+\n{'I'*len(q2)}\n")

    # (2a) Direct low-decode run MUST warn
    with warnings.catch_warnings(record=True) as w_dir:
        warnings.simplefilter("always")
        a_dir = v.map_and_quantify([str(l1), str(l2)], chemistry=chem_ok)
    assert float(a_dir.uns["vernier_mapping_stats"]["linked_decode_rate"]) < 0.70
    assert any("Linked barcode layout decoded only" in str(w.message) for w in w_dir)

    # (2b) Sharded low-decode merge_shards() MUST propagate linked_decoded and warn
    import shutil as _sh
    l1b, l2b = tmp_path / "l1b.fq.gz", tmp_path / "l2b.fq.gz"
    _sh.copy2(l1, l1b); _sh.copy2(l2, l2b)
    sl0, sl1 = tmp_path / "sl0.vsh", tmp_path / "sl1.vsh"
    v.map_and_quantify([str(l1), str(l2)], chemistry=chem_ok, emit_shards=str(sl0))
    v.map_and_quantify([str(l1b), str(l2b)], chemistry=chem_ok, emit_shards=str(sl1))
    with warnings.catch_warnings(record=True) as w_sh:
        warnings.simplefilter("always")
        a_sh = v.merge_shards([str(sl0), str(sl1)])
    assert float(a_sh.uns["vernier_mapping_stats"]["linked_decode_rate"]) < 0.70
    assert any("Linked barcode layout decoded only" in str(w.message) for w in w_sh)

    # (3) Mixed-version [new_v0915.vsh, old_v0914.vsh] merge MUST intersect SHARD_FLAG_HAS_EXT_STATS -> rate == 1.0 & 0 warnings
    p1b, p2b = tmp_path / "p1b.fq.gz", tmp_path / "p2b.fq.gz"
    _sh.copy2(p1, p1b); _sh.copy2(p2, p2b)
    sn0, sn1 = tmp_path / "sn0.vsh", tmp_path / "sn1.vsh"
    v.map_and_quantify([str(p1), str(p2)], chemistry=chem_ok, emit_shards=str(sn0))
    v.map_and_quantify([str(p1b), str(p2b)], chemistry=chem_ok, emit_shards=str(sn1))
    import hashlib
    raw1 = bytearray(sn1.read_bytes())
    flags1 = struct.unpack_from("<I", raw1, 12)[0]
    assert (flags1 & (1 << 4)) != 0
    struct.pack_into("<I", raw1, 12, flags1 & ~(1 << 4))
    pos = 16
    pos += 4 + struct.unpack_from("<I", raw1, pos)[0]  # index_sha256
    pos += 8  # n_genes, n_txs
    pos += 4 + struct.unpack_from("<I", raw1, pos)[0]  # layout_json
    pos += 4 + struct.unpack_from("<I", raw1, pos)[0]  # source_id
    pos += 10 * 8 + 4  # spot_start..n_internal_reads + inferred_strand
    del raw1[pos : pos + 24]  # strip linked_decoded + intergenic_{umi,internal}_reads
    raw1[-80:-16] = hashlib.sha256(bytes(raw1[:-80])).hexdigest().encode("ascii")
    so1 = tmp_path / "so1_legacy.vsh"
    so1.write_bytes(bytes(raw1))
    for order in ([str(sn0), str(so1)], [str(so1), str(sn0)]):
        with warnings.catch_warnings(record=True) as w_mix:
            warnings.simplefilter("always")
            a_mix = v.merge_shards(order)
        assert float(a_mix.uns["vernier_mapping_stats"]["linked_decode_rate"]) == 1.0
        assert not any("Linked barcode layout decoded only" in str(w.message) for w in w_mix)



def _rseq(rng: random.Random, n: int) -> str:
    return "".join(rng.choices("ACGT", k=n))


def _write_fq(path: Path, recs: list[tuple[str, str]]) -> None:
    with gzip.open(path, "wt") as fh:
        for name, seq in recs:
            fh.write(f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n")


def _convert_shard_to_legacy_linear_gq8(src: Path, dst: Path) -> None:
    raw = bytearray(src.read_bytes())
    flags = struct.unpack_from("<I", raw, 12)[0]
    assert (flags & (1 << 3)) != 0 and (flags & (1 << 5)) != 0
    off = 16
    s_len = struct.unpack_from("<I", raw, off)[0]; off += 4 + s_len  # index_sha256
    off += 8  # n_genes, n_txs
    lj_len = struct.unpack_from("<I", raw, off)[0]; off += 4 + lj_len  # layout_json
    sid_len = struct.unpack_from("<I", raw, off)[0]; off += 4 + sid_len  # source_id
    off += 10 * 8 + 4  # 10 uint64 counters + int32 inferred_strand
    body = bytearray(raw[off + 24 : -80])
    pos = 4 * 8 + 8 + 8 + 8 + 8
    for _ in range(2):
        n_fb = struct.unpack_from("<Q", body, pos)[0]
        pos += 8
        for _j in range(n_fb):
            sl = struct.unpack_from("<I", body, pos)[0]
            pos += 4 + sl
    n_geq = struct.unpack_from("<Q", body, pos)[0]
    pos += 8
    converted = 0
    for _ in range(n_geq):
        gl = struct.unpack_from("<I", body, pos)[0]
        pos += 4 + 4 * gl
        ml = struct.unpack_from("<I", body, pos)[0]
        pos += 4 + ml
        wl = struct.unpack_from("<I", body, pos)[0]
        pos += 4 + wl
        gq_log2 = body[pos]
        if 0 < gq_log2 < 255:
            r_ig = (2.0 ** ((255.0 - gq_log2) / 24.0)) - 1.0
            p_lin = 1.0 / (1.0 + r_ig)
            body[pos] = max(1, min(254, int(round(255.0 * p_lin))))
            converted += 1
        pos += 1
    assert converted > 0, "Fixture must contain at least one partial genic_q8 equivalence class"
    new_flags = flags & ~((1 << 4) | (1 << 5))
    out = bytearray(raw[:12]) + struct.pack("<I", new_flags) + raw[16:off] + body
    out += hashlib.sha256(out).hexdigest().encode("ascii") + raw[-16:]
    dst.write_bytes(bytes(out))

def test_shard_genic_log2_flag_legacy_compat_and_pcr_jackpot_invariance(tmp_path: Path) -> None:
    rng = random.Random(10102)
    shared = _rseq(rng, 90)
    uniq_ex = _rseq(rng, 200)
    pad_a = _rseq(rng, 500)
    pad_mid = _rseq(rng, 4000)
    pad_b = _rseq(rng, 4000)
    chrom = pad_a + shared + uniq_ex + pad_mid + shared + pad_b
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chr1\n{chrom}\n")
    gtf = tmp_path / "ref.gtf"
    gtf.write_text(
        'chr1\tsim\tgene\t501\t790\t.\t+\t.\tgene_id "G1"; gene_name "G1";\n'
        'chr1\tsim\ttranscript\t501\t790\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n'
        'chr1\tsim\texon\t501\t790\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n'
    )
    v = Vernier.from_reference(str(fa), str(gtf), n_threads=2)
    chem = ChemistrySpec(
        mode="paired_cb_umi", cb_stream=0, cdna_stream=1,
        cb_spans=((0, 16),), umi_span=(16, 26), strand="forward",
    )
    cb = "ACGTACGTACGTACGT"

    r1_a, r2_a, r1_b, r2_b = [], [], [], []
    for i in range(25):
        u = _rseq(rng, 10)
        r1_a.append((f"u{i}", cb + u)); r2_a.append((f"u{i}", uniq_ex[20:100]))
    for i in range(10):
        u = _rseq(rng, 10)
        r1_a.append((f"ig{i}", cb + u)); r2_a.append((f"ig{i}", pad_b[100 + i * 20 : 180 + i * 20]))
    for i in range(25):
        u = _rseq(rng, 10)
        r1_b.append((f"sh{i}", cb + u)); r2_b.append((f"sh{i}", shared[:80]))

    f1_all, f2_all = tmp_path / "all1.fq.gz", tmp_path / "all2.fq.gz"
    _write_fq(f1_all, r1_a + r1_b); _write_fq(f2_all, r2_a + r2_b)
    ad_dir = v.map_and_quantify([str(f1_all), str(f2_all)], chemistry=chem)
    x_dir = float(ad_dir.X.sum())

    f1a, f2a, f1b, f2b = tmp_path / "s1a.fq.gz", tmp_path / "s2a.fq.gz", tmp_path / "s1b.fq.gz", tmp_path / "s2b.fq.gz"
    _write_fq(f1a, r1_a); _write_fq(f2a, r2_a)
    _write_fq(f1b, r1_b); _write_fq(f2b, r2_b)
    sha, shb = tmp_path / "sa.vsh", tmp_path / "sb.vsh"
    v.map_and_quantify([str(f1a), str(f2a)], chemistry=chem, emit_shards=str(sha))
    v.map_and_quantify([str(f1b), str(f2b)], chemistry=chem, emit_shards=str(shb))
    ad_mrg = v.merge_shards([str(sha), str(shb)])
    x_mrg = float(ad_mrg.X.sum())
    assert abs(x_dir - x_mrg) == 0.0, f"Direct vs sharded mismatch on g_len==1 genic_q8<255: {x_dir} vs {x_mrg}"

    shb_lin = tmp_path / "sb_legacy_lin.vsh"
    _convert_shard_to_legacy_linear_gq8(shb, shb_lin)
    ad_mix = v.merge_shards([str(sha), str(shb_lin)])
    x_mix = float(ad_mix.X.sum())
    assert abs(x_mix - x_dir) < 0.25, f"Mixed legacy linear + v1.0.1 log2 shard corrupted counts: {x_mix} vs {x_dir}"

    # Uniform 5x PCR duplication: UMI-deduplicated GenicPriorContext is strictly invariant (<1e-4 drift!)
    r1_5x, r2_5x = [], []
    for k in range(5):
        for nm, sq in (r1_a + r1_b): r1_5x.append((f"d{k}_{nm}", sq))
        for nm, sq in (r2_a + r2_b): r2_5x.append((f"d{k}_{nm}", sq))
    f1d, f2d = tmp_path / "d1.fq.gz", tmp_path / "d2.fq.gz"
    _write_fq(f1d, r1_5x); _write_fq(f2d, r2_5x)
    ad_5x = v.map_and_quantify([str(f1d), str(f2d)], chemistry=chem)
    x_5x = float(ad_5x.X.sum())
    assert abs(x_5x - x_dir) < 1e-4, f"Uniform 5x PCR duplication drifted GenicPriorContext: 1x={x_dir}, 5x={x_5x}"
    # Single-molecule 50x PCR jackpot stays tightly bounded (<0.25 UMI across 50 UMIs)
    r1_jack, r2_jack = list(r1_a) + list(r1_b), list(r2_a) + list(r2_b)
    for k in range(49):
        r1_jack.append((f"jp{k}", r1_a[0][1]))
        r2_jack.append((f"jp{k}", r2_a[0][1]))
        r1_jack.append((f"ji{k}", r1_a[25][1]))
        r2_jack.append((f"ji{k}", r2_a[25][1]))
    f1j, f2j = tmp_path / "j1.fq.gz", tmp_path / "j2.fq.gz"
    _write_fq(f1j, r1_jack); _write_fq(f2j, r2_jack)
    ad_jack = v.map_and_quantify([str(f1j), str(f2j)], chemistry=chem)
    x_jack = float(ad_jack.X.sum())
    assert abs(x_jack - x_dir) < 0.25, f"PCR jackpot distorted GenicPriorContext: 1x={x_dir}, jackpot={x_jack}"
