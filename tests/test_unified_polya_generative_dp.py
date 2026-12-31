from __future__ import annotations

import tempfile
from pathlib import Path
import numpy as np
import pytest

from vernier import Vernier, ChemistrySpec


def _rc(s: str) -> str:
    tr = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    return s.translate(tr)[::-1]


def _write_fq(p: Path, recs: list[tuple[str, str]]) -> None:
    with p.open("w") as f:
        for i, (sq, ql) in enumerate(recs):
            f.write(f"@r{i}\n{sq}\n+\n{ql}\n")


def _rand_complex(rng: np.random.Generator, n: int) -> str:
    # Avoid accidental >=4-bp homopolymers inside synthetic complex exon bodies
    out = []
    alpha = list("ACGT")
    while len(out) < n:
        c = str(rng.choice(alpha))
        if len(out) >= 3 and out[-1] == c and out[-2] == c and out[-3] == c:
            continue
        out.append(c)
    return "".join(out)


def test_split_invariant_polya_spliced_parent_vs_retrocopy_and_long_tails(tmp_path: Path) -> None:
    """Spliced parent vs intronless genomic-poly(A) retrocopy across 15..74 bp tails, internal errors, and adapters."""
    rng = np.random.default_rng(20261230)
    flank0 = _rand_complex(rng, 400)
    e0 = _rand_complex(rng, 160)
    intron0 = "GT" + _rand_complex(rng, 280) + "AG"
    e1 = _rand_complex(rng, 220)
    intron = "GT" + _rand_complex(rng, 320) + "AG"
    e2 = _rand_complex(rng, 180)
    # Post-cleavage genomic flank on parent starts with GAAAAA (tests Viterbi cleavage boundary vs greedy mismatch!)
    par_post = "GAAAAACTG" + _rand_complex(rng, 200)
    flank1 = _rand_complex(rng, 400)
    # Intronless 5'-truncated processed retrocopy has e1+e2 followed immediately by 65 genomic A's!
    ret_body = e1 + e2
    ret_genomic_tail = "A" * 65 + _rand_complex(rng, 200)
    flank2 = _rand_complex(rng, 50000)

    parts = []
    cur = 0
    def add(s: str) -> tuple[int, int]:
        nonlocal cur
        a = cur; parts.append(s); cur += len(s); return a, cur

    add(flank0)
    pe0_s, pe0_e = add(e0)
    add(intron0)
    pe1_s, pe1_e = add(e1)
    add(intron)
    pe2_s, pe2_e = add(e2)
    # Annotate parent 12 bp downstream of cleavage (3' cleavage microheterogeneity)
    p_post_s, _ = add(par_post)
    add(flank1)
    rs_s, rs_e = add(ret_body)
    add(ret_genomic_tail)
    add(flank2)

    fa = tmp_path / "ref.fa"
    gtf = tmp_path / "genes.gtf"
    fa.write_text(">chr1\n" + "".join(parts) + "\n")
    gtf.write_text(
        f'chr1\tsim\texon\t{pe0_s+1}\t{pe0_e}\t.\t+\t.\tgene_id "PARENT"; transcript_id "TP"; gene_name "PARENT";\n'
        f'chr1\tsim\texon\t{pe1_s+1}\t{pe1_e}\t.\t+\t.\tgene_id "PARENT"; transcript_id "TP"; gene_name "PARENT";\n'
        f'chr1\tsim\texon\t{pe2_s+1}\t{p_post_s+12}\t.\t+\t.\tgene_id "PARENT"; transcript_id "TP"; gene_name "PARENT";\n'
        f'chr1\tsim\texon\t{rs_s+1}\t{rs_e}\t.\t+\t.\tgene_id "RETRO"; transcript_id "TR"; gene_name "RETRO";\n'
    )
    v = Vernier.from_reference(fa, gtf, n_threads=2)
    chem = ChemistrySpec(mode="standard_droplet", cb_stream=0, cdna_stream=1, cb_spans=[(0, 16)], umi_span=(16, 28), cb_len=16, umi_len=12)

    mature = e0 + e1 + e2
    cb = "ACGTACGTACGTACGT"
    r1, r2, r2_rc = [], [], []
    # 40 unique spliced parent UMIs (spanning e0-e1 junction)
    for _ in range(40):
        u = _rand_complex(rng, 12)
        seq = mature[110:210]
        r1.append((cb + u, "I" * 28))
        r2.append((seq, "I" * len(seq)))
        r2_rc.append((_rc(seq), "I" * len(seq)))

    # 6 tail classes (35 UMIs each = 210 tail UMIs, L = 100), including 40body+60A, 28body+72A, 1-2 errors, and adapter!
    tail_classes = [
        mature[-75:] + "A" * 25,
        mature[-55:] + "A" * 45,
        mature[-40:] + "A" * 60,
        mature[-28:] + "A" * 72,
        mature[-55:] + ("A" * 20 + "C" + "A" * 24),
        mature[-55:] + ("A" * 14 + "C" + "A" * 14 + "G" + "A" * 10 + "CTGAC"),
    ]
    for cls_seq in tail_classes:
        assert len(cls_seq) == 100
        for _ in range(35):
            u = _rand_complex(rng, 12)
            r1.append((cb + u, "I" * 28))
            r2.append((cls_seq, "I" * 100))
            r2_rc.append((_rc(cls_seq), "I" * 100))

    f1, f2, f2r = tmp_path / "R1.fq", tmp_path / "R2.fq", tmp_path / "R2_rc.fq"
    _write_fq(f1, r1); _write_fq(f2, r2); _write_fq(f2r, r2_rc)

    ad_nosam = v.map_and_quantify([f1, f2], chemistry=chem, protocol_strand="auto")
    ad_sam = v.map_and_quantify([f1, f2], chemistry=chem, protocol_strand="auto", out_sam=tmp_path / "out.sam")
    ad_rc = v.map_and_quantify([f1, f2r], chemistry=chem, protocol_strand="auto")

    x_no = np.asarray(ad_nosam.X.todense()).ravel()
    x_sm = np.asarray(ad_sam.X.todense()).ravel()
    x_rc = np.asarray(ad_rc.X.todense()).ravel()
    assert float(np.max(np.abs(x_no - x_sm))) == 0.0
    assert float(np.max(np.abs(x_no - x_rc))) == 0.0

    par_cnt = float(ad_nosam[:, "PARENT"].X.sum())
    ret_cnt = float(ad_nosam[:, "RETRO"].X.sum())
    assert par_cnt + ret_cnt >= 246.0, f"Dropped long-tail poly(A) reads: sum={par_cnt + ret_cnt} < 246/250"
    assert ret_cnt <= 2.0, f"Retrocopy hijacked parent poly(A) UMIs: PARENT={par_cnt}, RETRO={ret_cnt}"


def test_below_pruning_out_sam_and_rc_exact_parity_on_adversarial_error_tips(tmp_path: Path) -> None:
    """Exact max |X_nosam - X_sam| == 0.0 and max |dX_rc| == 0.0 across 7A+C, 6A+CG, 7A+CAC, 9A+CAC, 12A+CCCAC."""
    rng = np.random.default_rng(7711)
    parts = []
    cur = 0
    def add(s: str) -> tuple[int, int]:
        nonlocal cur
        a = cur; parts.append(s); cur += len(s); return a, cur

    add(_rand_complex(rng, 500))
    uniq_par = _rand_complex(rng, 250)
    shared = "G" + _rand_complex(rng, 199)
    ps, pe = add(uniq_par + shared)
    add("CTGGTCAG" + _rand_complex(rng, 300))
    rs, re_ = add(shared)
    add("A" * 30 + _rand_complex(rng, 5000))

    fa, gtf = tmp_path / "adv.fa", tmp_path / "adv.gtf"
    fa.write_text(">chr1\n" + "".join(parts) + "\n")
    gtf.write_text(
        f'chr1\tsim\texon\t{ps+1}\t{pe}\t.\t+\t.\tgene_id "SE_PAR"; transcript_id "T1"; gene_name "SE_PAR";\n'
        f'chr1\tsim\texon\t{rs+1}\t{re_}\t.\t+\t.\tgene_id "SE_RET"; transcript_id "T2"; gene_name "SE_RET";\n'
    )
    v = Vernier.from_reference(fa, gtf, n_threads=2)
    chem = ChemistrySpec(mode="standard_droplet", cb_stream=0, cdna_stream=1, cb_spans=[(0, 16)], umi_span=(16, 28), cb_len=16, umi_len=12)
    cb = "TTGGAACCTTGGAACC"

    tips = ["AAAAAAAC", "AAAAAACG", "AAAAAAACAC", "AAAAAAAAACAC", "AAAAAAACACC", "AAAAAAAAAAAACCCAC"]
    for ti, tip in enumerate(tips):
        r1, r2, r2_rc = [], [], []
        body_len = 90 - len(tip)
        q_seq = shared[-body_len:] + tip
        for _ in range(60):
            u = _rand_complex(rng, 12)
            r1.append((cb + u, "I" * 28))
            s_u = uniq_par[40:130]
            r2.append((s_u, "I" * 90))
            r2_rc.append((_rc(s_u), "I" * 90))
        for _ in range(30):
            u = _rand_complex(rng, 12)
            r1.append((cb + u, "I" * 28))
            r2.append((q_seq, "I" * 90))
            r2_rc.append((_rc(q_seq), "I" * 90))
        f1 = tmp_path / f"t{ti}_R1.fq"; f2 = tmp_path / f"t{ti}_R2.fq"; f2r = tmp_path / f"t{ti}_R2rc.fq"
        _write_fq(f1, r1); _write_fq(f2, r2); _write_fq(f2r, r2_rc)
        a0 = v.map_and_quantify([f1, f2], chemistry=chem, protocol_strand="unstranded")
        a1 = v.map_and_quantify([f1, f2], chemistry=chem, protocol_strand="unstranded", out_sam=tmp_path / f"t{ti}.sam")
        arc = v.map_and_quantify([f1, f2r], chemistry=chem, protocol_strand="unstranded")
        x0 = np.asarray(a0.X.todense()).ravel()
        x1 = np.asarray(a1.X.todense()).ravel()
        xr = np.asarray(arc.X.todense()).ravel()
        assert float(np.max(np.abs(x0 - x1))) == 0.0, f"out_sam drift on tip={tip}: {x0} vs {x1}"
        assert float(np.max(np.abs(x0 - xr))) == 0.0, f"RC drift on tip={tip}: {x0} vs {xr}"


def test_terminal_1bp_2bp_snp_and_post_arun_paralog_discrimination_preserved(tmp_path: Path) -> None:
    """1-2 bp terminal 'A' SNPs and post-A-run 3-bp discriminations (GENE_A ...AAAAAAAAAA+CGT) never bleed."""
    rng = np.random.default_rng(9912)
    parts = []
    cur = 0
    def add(s: str) -> tuple[int, int]:
        nonlocal cur
        a = cur; parts.append(s); cur += len(s); return a, cur

    add(_rand_complex(rng, 400))
    sh1 = _rand_complex(rng, 180)
    # Pair 1: 1-bp terminal 'A' SNP on PAR_A ("A") vs PAR_G ("G") followed by identical non-A sequence
    tail_common = "CTGGTCAG" + _rand_complex(rng, 120)
    pa_s, pa_e = add(sh1 + "A" + tail_common)
    add(_rand_complex(rng, 300))
    pg_s, pg_e = add(sh1 + "G" + tail_common)
    add(_rand_complex(rng, 300))
    # Pair 2: [77bp] + 10 A's + CGT vs [77bp] + 10 A's + GTA
    sh2 = _rand_complex(rng, 180)
    ga_s, ga_e = add(sh2 + ("A" * 10) + "CGT" + _rand_complex(rng, 100))
    add(_rand_complex(rng, 300))
    gb_s, gb_e = add(sh2 + ("A" * 10) + "GTA" + _rand_complex(rng, 100))
    add(_rand_complex(rng, 2000))

    fa, gtf = tmp_path / "snp.fa", tmp_path / "snp.gtf"
    fa.write_text(">chr1\n" + "".join(parts) + "\n")
    gtf.write_text(
        f'chr1\tsim\texon\t{pa_s+1}\t{pa_e}\t.\t+\t.\tgene_id "PAR_A"; transcript_id "TA"; gene_name "PAR_A";\n'
        f'chr1\tsim\texon\t{pg_s+1}\t{pg_e}\t.\t+\t.\tgene_id "PAR_G"; transcript_id "TG"; gene_name "PAR_G";\n'
        f'chr1\tsim\texon\t{ga_s+1}\t{ga_e}\t.\t+\t.\tgene_id "GENE_A"; transcript_id "TGA"; gene_name "GENE_A";\n'
        f'chr1\tsim\texon\t{gb_s+1}\t{gb_e}\t.\t+\t.\tgene_id "GENE_B"; transcript_id "TGB"; gene_name "GENE_B";\n'
    )
    v = Vernier.from_reference(fa, gtf, n_threads=2)
    chem = ChemistrySpec(mode="standard_droplet", cb_stream=0, cdna_stream=1, cb_spans=[(0, 16)], umi_span=(16, 28), cb_len=16, umi_len=12)
    cb = "CCGGTTAACCGGTTAA"
    r1, r2 = [], []
    read_1bp_a = sh1[-89:] + "A"
    read_post_a = sh2[-77:] + ("A" * 10) + "CGT"
    for _ in range(40):
        u = _rand_complex(rng, 12); r1.append((cb + u, "I" * 28)); r2.append((read_1bp_a, "I" * 90))
    for _ in range(40):
        u = _rand_complex(rng, 12); r1.append((cb + u, "I" * 28)); r2.append((read_post_a, "I" * 90))
    f1, f2 = tmp_path / "R1.fq", tmp_path / "R2.fq"
    _write_fq(f1, r1); _write_fq(f2, r2)
    ad = v.map_and_quantify([f1, f2], chemistry=chem, protocol_strand="forward")
    assert float(ad[:, "PAR_A"].X.sum()) > float(ad[:, "PAR_G"].X.sum()) * 3.5
    assert float(ad[:, "GENE_A"].X.sum()) >= 39.5 and float(ad[:, "GENE_B"].X.sum()) < 1e-4


def test_transcript_aligner_intronic_boundary_mem_overhang_rescue(tmp_path: Path) -> None:
    """Genomic MEMs overhanging intronic 'AG'/'GT' consensus at exon boundaries are clipped, never dropped."""
    rng = np.random.default_rng(7711)
    flank0 = _rand_complex(rng, 400)
    e1 = _rand_complex(rng, 180) + "CATAG"
    intron1 = "GTGAGT" + _rand_complex(rng, 300) + "CATAG"
    e2 = "GGAAGAG" + _rand_complex(rng, 35) + "AG"
    intron2 = "GTGAGT" + _rand_complex(rng, 300) + "TTTAG"
    e3 = "GTGACCT" + _rand_complex(rng, 180)
    ret_seq = e1[:-4] + "TTAG" + e2 + e3
    flank2 = _rand_complex(rng, 2000)

    parts = []; cur = 0
    def add(s: str) -> tuple[int, int]:
        nonlocal cur; a = cur; parts.append(s); cur += len(s); return a, cur

    add(flank0)
    p1s, p1e = add(e1); add(intron1)
    p2s, p2e = add(e2); add(intron2)
    p3s, p3e = add(e3); add(_rand_complex(rng, 400))
    rs, re_ = add(ret_seq); add(flank2)

    fa, gtf = tmp_path / "ov.fa", tmp_path / "ov.gtf"
    fa.write_text(">chr1\n" + "".join(parts) + "\n")
    gtf.write_text(
        f'chr1\tsim\texon\t{p1s+1}\t{p1e}\t.\t+\t.\tgene_id "PAR"; transcript_id "TP"; gene_name "PAR";\n'
        f'chr1\tsim\texon\t{p2s+1}\t{p2e}\t.\t+\t.\tgene_id "PAR"; transcript_id "TP"; gene_name "PAR";\n'
        f'chr1\tsim\texon\t{p3s+1}\t{p3e}\t.\t+\t.\tgene_id "PAR"; transcript_id "TP"; gene_name "PAR";\n'
        f'chr1\tsim\texon\t{rs+1}\t{re_}\t.\t+\t.\tgene_id "RET"; transcript_id "TR"; gene_name "RET";\n'
    )
    v = Vernier.from_reference(fa, gtf, n_threads=2)
    chem = ChemistrySpec(mode="standard_droplet", cb_stream=0, cdna_stream=1, cb_spans=[(0, 16)], umi_span=(16, 28), cb_len=16, umi_len=12)
    cb = "GCTAGCTAGCTAGCTA"
    mature_par = e1 + e2 + e3
    idx_e2 = len(e1)
    q_seq = "AAGCAGTGGTATCAA" + mature_par[idx_e2 - 6 : idx_e2 + 44 + 35]
    assert len(q_seq) == 100
    r1, r2 = [], []
    for _ in range(50):
        u = _rand_complex(rng, 12)
        r1.append((cb + u, "I" * 28)); r2.append((q_seq, "I" * 100))
    f1, f2 = tmp_path / "R1.fq", tmp_path / "R2.fq"
    _write_fq(f1, r1); _write_fq(f2, r2)
    ad = v.map_and_quantify([f1, f2], chemistry=chem, protocol_strand="forward")
    assert float(ad[:, "PAR"].X.sum()) >= 49.0 and float(ad[:, "RET"].X.sum()) < 0.5


def test_empirical_bayes_genic_prior_unlisted_retrocopy_intronic_repeat_and_shard_parity(tmp_path: Path) -> None:
    """High-density exonic parent rescues 1:1 unannotated retrocopy ties while intronic/silent 20x repeats stay suppressed, with exact shard parity."""
    rng = np.random.default_rng(424242)
    e0 = _rand_complex(rng, 160)
    intron0 = "GT" + _rand_complex(rng, 200) + "AG"
    e1 = _rand_complex(rng, 220)
    intron_rep = _rand_complex(rng, 120)
    intron = "GT" + _rand_complex(rng, 140) + intron_rep + _rand_complex(rng, 140) + "AG"
    e2 = _rand_complex(rng, 220)
    unlisted_copy = e1 + e2
    rep_seq = _rand_complex(rng, 180)

    parts = []; cur = 0
    def add(s: str) -> tuple[int, int]:
        nonlocal cur; a = cur; parts.append(s); cur += len(s); return a, cur

    add(_rand_complex(rng, 500))
    p0s, p0e = add(e0); add(intron0)
    p1s, p1e = add(e1); add(intron); p2s, p2e = add(e2)
    add(_rand_complex(rng, 600))
    add(unlisted_copy)  # unannotated 5'-truncated intergenic retrocopy (1:1 tie on e1 and e2!)
    add(_rand_complex(rng, 600))
    # 15 unannotated intergenic copies of intron_rep (tests intronic-repeat immunity!)
    for _ in range(15):
        add(intron_rep); add(_rand_complex(rng, 300))
    # Silent pseudogene overlapping 20x intergenic repeat
    s1s, s1e = add(rep_seq); add(_rand_complex(rng, 300))
    for _ in range(20):
        add(rep_seq); add(_rand_complex(rng, 300))
    add(_rand_complex(rng, 200000))

    fa, gtf = tmp_path / "eb.fa", tmp_path / "eb.gtf"
    fa.write_text(">chr1\n" + "".join(parts) + "\n")
    gtf.write_text(
        f'chr1\tsim\texon\t{p0s+1}\t{p0e}\t.\t+\t.\tgene_id "ACT_PAR"; transcript_id "TAP"; gene_name "ACT_PAR";\n'
        f'chr1\tsim\texon\t{p1s+1}\t{p1e}\t.\t+\t.\tgene_id "ACT_PAR"; transcript_id "TAP"; gene_name "ACT_PAR";\n'
        f'chr1\tsim\texon\t{p2s+1}\t{p2e}\t.\t+\t.\tgene_id "ACT_PAR"; transcript_id "TAP"; gene_name "ACT_PAR";\n'
        f'chr1\tsim\texon\t{s1s+1}\t{s1e}\t.\t+\t.\tgene_id "SILENT_REP"; transcript_id "TSR"; gene_name "SILENT_REP";\n'
    )
    v = Vernier.from_reference(fa, gtf, n_threads=2)
    chem = ChemistrySpec(mode="standard_droplet", cb_stream=0, cdna_stream=1, cb_spans=[(0, 16)], umi_span=(16, 28), cb_len=16, umi_len=12)
    cb = "ATCGATCGATCGATCG"
    mature = e0 + e1 + e2
    r1_a, r2_a, r1_b, r2_b = [], [], [], []
    # 60 unique spliced UMIs across e0-e1 junction (establishes high exonic density on ACT_PAR)
    for _ in range(60):
        u = _rand_complex(rng, 12)
        r1_a.append((cb + u, "I" * 28)); r2_a.append((mature[110:200], "I" * 90))
    # 100 exonic UMIs inside e2 (tie 1:1 with unlisted intergenic retrocopy!)
    for _ in range(100):
        u = _rand_complex(rng, 12)
        r1_a.append((cb + u, "I" * 28)); r2_a.append((e2[40:130], "I" * 90))
    # 40 intronic-repeat UMIs inside ACT_PAR's intron (tie 1:15 with intergenic copies -> must NOT get ACT_PAR exonic boost!)
    for _ in range(40):
        u = _rand_complex(rng, 12)
        r1_b.append((cb + u, "I" * 28)); r2_b.append((intron_rep[10:100], "I" * 90))
    # 40 silent-repeat UMIs (tie 1:20 with intergenic copies)
    for _ in range(40):
        u = _rand_complex(rng, 12)
        r1_b.append((cb + u, "I" * 28)); r2_b.append((rep_seq[20:110], "I" * 90))

    f1_a, f2_a = tmp_path / "a_R1.fq", tmp_path / "a_R2.fq"
    f1_b, f2_b = tmp_path / "b_R1.fq", tmp_path / "b_R2.fq"
    f1_all, f2_all = tmp_path / "all_R1.fq", tmp_path / "all_R2.fq"
    _write_fq(f1_a, r1_a); _write_fq(f2_a, r2_a)
    _write_fq(f1_b, r1_b); _write_fq(f2_b, r2_b)
    _write_fq(f1_all, r1_a + r1_b); _write_fq(f2_all, r2_a + r2_b)

    ad_dir = v.map_and_quantify([f1_all, f2_all], chemistry=chem, protocol_strand="forward")
    act_tot = float(ad_dir[:, "ACT_PAR"].X.sum())
    act_uns = float(ad_dir[:, "ACT_PAR"].layers["unspliced"].sum())
    sil_tot = float(ad_dir[:, "SILENT_REP"].X.sum())
    # 60 spliced + ~100 rescued exonic + ~2.5 (40/16) intronic repeat => act_tot in [156, 166], act_uns <= 5.0!
    assert act_tot >= 155.0, f"Unlisted intergenic retrocopy caused parent loss: {act_tot} < 155"
    assert act_uns <= 5.0, f"Intronic repeat inherited exonic density boost: act_uns={act_uns} > 5.0"
    assert sil_tot <= 5.0, f"Silent 20x repeat inflated: {sil_tot} > 5.0"

    sh_a, sh_b = tmp_path / "sh_a", tmp_path / "sh_b"
    v.map_and_quantify([f1_a, f2_a], chemistry=chem, protocol_strand="forward", emit_shards=sh_a, layout_from=[f1_all, f2_all])
    v.map_and_quantify([f1_b, f2_b], chemistry=chem, protocol_strand="forward", emit_shards=sh_b, layout_from=[f1_all, f2_all])
    ad_sh = v.merge_shards([sh_a, sh_b])
    assert np.allclose(np.asarray(ad_dir.X.todense()), np.asarray(ad_sh.X.todense()), atol=1e-4)



def test_conditional_per_locus_renormalization_under_nested_short_gene_overlap(tmp_path: Path) -> None:
    """When multi-read UMI intersection eliminates an overlapping short nested annotation (e.g. snoRNA),
    each locus renormalizes against its surviving gene(s) instead of retaining stale length-ratio penalties."""
    rng = np.random.default_rng(20261231)
    parts = []; cur = 0
    def add(s: str) -> tuple[int, int]:
        nonlocal cur; a = cur; parts.append(s); cur += len(s); return a, cur

    # 30 background genes with 3'-biased reads so PositionModel learns FROM_END!
    bg_seqs = []
    for bi in range(30):
        add(_rand_complex(rng, 200))
        tx = _rand_complex(rng, 600)
        bs, be = add(tx)
        bg_seqs.append((bi, bs, be, tx))

    add(_rand_complex(rng, 400))
    e1 = _rand_complex(rng, 250)
    intr = "GT" + _rand_complex(rng, 300) + "AG"
    e2 = _rand_complex(rng, 320)      # longer 3' exon on PARENT (total 570 bp)
    p1s, p1e = add(e1); add(intr); p2s, p2e = add(e2)
    # Nested 85-bp short annotation inside e2[20..105] on PARENT locus
    sn_par_s, sn_par_e = p2s + 20, p2s + 105
    add(_rand_complex(rng, 600))
    # Truncated intronless retrocopy of e2[:210] (shorter annotated 3' end than PARENT!) + copied 85-bp short annotation!
    ret_seq = e2[:210]
    rs, re_ = add(ret_seq)
    sn_ret_s, sn_ret_e = rs + 20, rs + 105
    add(_rand_complex(rng, 3000))

    fa, gtf = tmp_path / "cond.fa", tmp_path / "cond.gtf"
    fa.write_text(">chr1\n" + "".join(parts) + "\n")
    gtf_lines = [
        f'chr1\tsim\texon\t{bs+1}\t{be}\t.\t+\t.\tgene_id "BG{bi}"; transcript_id "TBG{bi}"; gene_name "BG{bi}";\n'
        for bi, bs, be, _ in bg_seqs
    ] + [
        f'chr1\tsim\texon\t{p1s+1}\t{p1e}\t.\t+\t.\tgene_id "PAR"; transcript_id "TP"; gene_name "PAR";\n',
        f'chr1\tsim\texon\t{p2s+1}\t{p2e}\t.\t+\t.\tgene_id "PAR"; transcript_id "TP"; gene_name "PAR";\n',
        f'chr1\tsim\texon\t{sn_par_s+1}\t{sn_par_e}\t.\t+\t.\tgene_id "SN_PAR"; transcript_id "TSP"; gene_name "SN_PAR";\n',
        f'chr1\tsim\texon\t{rs+1}\t{re_}\t.\t+\t.\tgene_id "RETRO"; transcript_id "TR"; gene_name "RETRO";\n',
        f'chr1\tsim\texon\t{sn_ret_s+1}\t{sn_ret_e}\t.\t+\t.\tgene_id "SN_RET"; transcript_id "TSR"; gene_name "SN_RET";\n',
    ]
    gtf.write_text("".join(gtf_lines))

    v = Vernier.from_reference(fa, gtf, n_threads=2)
    chem = ChemistrySpec(mode="standard_droplet", cb_stream=0, cdna_stream=1, cb_spans=[(0, 16)], umi_span=(16, 28), cb_len=16, umi_len=12)
    cbs = [_rand_complex(rng, 16) for _ in range(140)]
    r1, r2 = [], []
    for ci, cb in enumerate(cbs):
        for bi, _, _, tx in bg_seqs:
            r1.append((cb + _rand_complex(rng, 12), "I" * 28))
            r2.append((tx[500:580], "I" * 80))
        if ci < 100:
            # 100 cells have a unique e1 UMI of PAR (40 cells have nested-gene overlap UMI)
            r1.append((cb + _rand_complex(rng, 12), "I" * 28))
            r2.append((e1[40:120], "I" * 80))
        else:
            # 40 cells have 1 UMI of PAR with 4 PCR reads inside [20..105] (overlapping SN_PAR & SN_RET)
            # and 1 PCR read at [80..160] (stepping outside SN_PAR & SN_RET, intersecting to {PAR, RETRO}!)
            u = _rand_complex(rng, 12)
            for _ in range(4):
                r1.append((cb + u, "I" * 28))
                r2.append((e2[22:102], "I" * 80))
            r1.append((cb + u, "I" * 28))
            r2.append((e2[80:160], "I" * 80))

    f1, f2 = tmp_path / "R1.fq", tmp_path / "R2.fq"
    _write_fq(f1, r1); _write_fq(f2, r2)
    ad = v.map_and_quantify([f1, f2], chemistry=chem, protocol_strand="forward")
    par_u = float(ad[:, "PAR"].X.sum())
    ret_u = float(ad[:, "RETRO"].X.sum())
    ret_pct = 100.0 * ret_u / max(1e-9, par_u + ret_u)
    assert ret_pct < 3.0, f"Stale nested-gene weights leaked UMIs onto RETRO: ret_pct={ret_pct:.2f}% (PAR={par_u:.1f}, RETRO={ret_u:.1f})"
