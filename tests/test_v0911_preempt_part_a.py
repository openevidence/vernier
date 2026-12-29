"""Permanent regression tests for v0.9.11 Preemption Audit Part A cures (P0-2, P1-2, P1-1, P0-4 safety, P2-3)."""
from __future__ import annotations

import random
from pathlib import Path

import numpy as np
import scipy.sparse as sp

from vernier.chemistry import ChemistrySpec
from vernier.pipeline import Vernier
from vernier._native_bridge import call_cells_dm_gtest_native


def test_p02_shallow_unidentifiable_cell_respects_lib_uniq_cells_over_usual(tmp_path: Path) -> None:
    """P0-2 b: In shallow cells with 0 unique reads on SE_REAL/ME_SILENT, lib_uniq_cells must NOT be overridden by iterated usual[g]."""
    rng = random.Random(91142)
    def rs(n: int) -> str:
        return "".join(rng.choice("ACGT") for _ in range(n))
    shared = rs(120); u_se = rs(120); ex2 = rs(120)
    parts = [rs(400), u_se + shared, rs(400), shared, rs(500), ex2, rs(400)]
    se_s = 401; se_e = se_s + 239
    me1_s = se_e + 401; me1_e = me1_s + 119
    me2_s = me1_e + 501; me2_e = me2_s + 119
    fa = tmp_path / "sh.fa"; gtf = tmp_path / "sh.gtf"
    fa.write_text(">chr1\n" + "".join(parts) + "\n")
    gtf.write_text(
        f'chr1\tref\texon\t{se_s}\t{se_e}\t.\t+\t.\tgene_id "SE_REAL"; transcript_id "T_SE"; gene_name "SE_REAL";\n'
        f'chr1\tref\texon\t{me1_s}\t{me1_e}\t.\t+\t.\tgene_id "ME_SILENT"; transcript_id "T_ME"; gene_name "ME_SILENT";\n'
        f'chr1\tref\texon\t{me2_s}\t{me2_e}\t.\t+\t.\tgene_id "ME_SILENT"; transcript_id "T_ME"; gene_name "ME_SILENT";\n'
    )
    with fa.open("a") as fo, gtf.open("a") as go:
        bg_seqs = []
        for gi in range(20):
            e1, e2 = rs(140), rs(140)
            fo.write(f">bg{gi}\n{rs(200)}{e1}{rs(300)}{e2}{rs(200)}\n")
            go.write(f'bg{gi}\tref\texon\t201\t340\t.\t+\t.\tgene_id "BG{gi}"; transcript_id "TBG{gi}"; gene_name "BG{gi}";\n')
            go.write(f'bg{gi}\tref\texon\t641\t780\t.\t+\t.\tgene_id "BG{gi}"; transcript_id "TBG{gi}"; gene_name "BG{gi}";\n')
            bg_seqs.append(e1[:80])
    v = Vernier.from_reference(str(fa), str(gtf), n_threads=4)
    f1, f2 = tmp_path / "r1.fq", tmp_path / "r2.fq"
    deep_cbs = [rs(16) for _ in range(30)]
    shallow_cb = "TTTTTTTTTTTTTTTT"
    with f1.open("w") as o1, f2.open("w") as o2:
        rid = 0
        for ci, cb in enumerate(deep_cbs):
            for _ in range(15):
                s = u_se[10:90]
                o1.write(f"@r{rid}\n{cb}{rs(12)}\n+\n{'I'*28}\n"); o2.write(f"@r{rid}\n{s}\n+\n{'I'*80}\n"); rid += 1
            for gi in range(10):
                s = bg_seqs[(ci + gi) % 20]
                o1.write(f"@r{rid}\n{cb}{rs(12)}\n+\n{'I'*28}\n"); o2.write(f"@r{rid}\n{s}\n+\n{'I'*80}\n"); rid += 1
        for _ in range(10):
            s = shared[10:90]
            o1.write(f"@r{rid}\n{shallow_cb}{rs(12)}\n+\n{'I'*28}\n"); o2.write(f"@r{rid}\n{s}\n+\n{'I'*80}\n"); rid += 1
    chem = ChemistrySpec(mode="standard_droplet", cb_stream=0, cdna_stream=1, cb_spans=[(0, 16)], umi_span=(16, 28), cb_len=16, umi_len=12)
    ad = v.map_and_quantify([f1, f2], chemistry=chem, protocol_strand="forward")
    ri = list(ad.obs_names).index(shallow_cb)
    se_v = float(ad.X[ri, list(ad.var_names).index("SE_REAL")])
    me_v = float(ad.X[ri, list(ad.var_names).index("ME_SILENT")])
    assert se_v >= 7.5 and me_v <= 2.5, f"Shallow cell SE_REAL={se_v:.2f} ME_SILENT={me_v:.2f} (expected SE_REAL >= 7.5)"


def test_p12_per_gene_barcode_lbf_union_prob_and_2000gene_survival(tmp_path: Path) -> None:
    """P1-2 + Exact union probability q1 = q_dup + (1-q_dup)*pr handles (1) 2000-gene distinct Hamming-1 survival,
    (2) B1 100%-overlapping true error child merge when pr > q_dup, and (3) B2 saturated non-match distinct cell survival."""
    rng = random.Random(91112)
    def rs(n: int) -> str:
        return "".join(rng.choice("ACGT") for _ in range(n))
    n_genes = 2000
    g_seqs = [rs(90) for _ in range(n_genes)]
    fa = tmp_path / "g.fa"; gtf = tmp_path / "g.gtf"
    with fa.open("w") as fo, gtf.open("w") as go:
        pos = 1
        fo.write(">chr1\n")
        for gi, s in enumerate(g_seqs):
            fo.write(s + "A" * 40)
            go.write(f'chr1\tref\texon\t{pos}\t{pos+89}\t.\t+\t.\tgene_id "G{gi}"; transcript_id "T{gi}"; gene_name "G{gi}";\n')
            pos += 130
        fo.write("\n")
    v = Vernier.from_reference(str(fa), str(gtf), n_threads=4)
    chem = ChemistrySpec(mode="standard_droplet", cb_stream=0, cdna_stream=1, cb_spans=[(0, 16)], umi_span=(16, 22), cb_len=16, umi_len=6)
    all_u6 = ["".join("ACGT"[(x >> (2 * k)) & 3] for k in range(6)) for x in range(4096)]

    # Case 1 (2000-gene verbatim P1-2): CB_A has 1500 UMIs on G0 + 1850 genes; Hamming-1 CB_B has 50 UMIs on G0 + 150 exclusive markers!
    f1, f2 = tmp_path / "c1_r1.fq", tmp_path / "c1_r2.fq"
    cb_a = "ACGTACGTACGTACGT"; cb_b = "ACGTACGTACGTACGA"
    u_a = rng.sample(all_u6, 2400); u_b = rng.sample(all_u6, 150)
    with f1.open("w") as o1, f2.open("w") as o2:
        rid = 0
        for u in u_a:
            for _ in range(2):
                o1.write(f"@r{rid}\n{cb_a}{u}\n+\n{'I'*22}\n"); o2.write(f"@r{rid}\n{g_seqs[0][:80]}\n+\n{'I'*80}\n"); rid += 1
        for gi in range(1, 1850):
            o1.write(f"@r{rid}\n{cb_a}{all_u6[gi]}\n+\n{'I'*22}\n"); o2.write(f"@r{rid}\n{g_seqs[gi][:80]}\n+\n{'I'*80}\n"); rid += 1
        for u in u_b:
            o1.write(f"@r{rid}\n{cb_b}{u}\n+\n{'I'*22}\n"); o2.write(f"@r{rid}\n{g_seqs[0][:80]}\n+\n{'I'*80}\n"); rid += 1
        for gi in range(1850, 2000):
            o1.write(f"@r{rid}\n{cb_b}{all_u6[gi]}\n+\n{'I'*22}\n"); o2.write(f"@r{rid}\n{g_seqs[gi][:80]}\n+\n{'I'*80}\n"); rid += 1
    ad1 = v.map_and_quantify([f1, f2], chemistry=chem, protocol_strand="forward")
    assert cb_b in set(ad1.obs_names), "Case 1: distinct Hamming-1 CB_B was falsely merged!"
    ia = list(ad1.obs_names).index(cb_a)
    leak1 = float(ad1.X[ia, [list(ad1.var_names).index(f"G{g}") for g in range(1850, 2000)]].sum())
    assert leak1 == 0.0, f"Case 1: chimeric marker leak={leak1}"

    # Case B1 (): True 100%-overlapping error child (80/80 exact matches on G0 where pr ~ 0.52 > q_dup ~ 0.18) MUST merge!
    fb1, fb2 = tmp_path / "b1_r1.fq", tmp_path / "b1_r2.fq"
    u_parent = all_u6[:3000]
    with fb1.open("w") as o1, fb2.open("w") as o2:
        rid = 0
        for idx, u in enumerate(u_parent):
            reps = 2 if idx < 500 else 1
            for _ in range(reps):
                o1.write(f"@r{rid}\n{cb_a}{u}\n+\n{'I'*22}\n"); o2.write(f"@r{rid}\n{g_seqs[0][:80]}\n+\n{'I'*80}\n"); rid += 1
        for gi in range(1, 200):
            o1.write(f"@r{rid}\n{cb_a}{all_u6[gi]}\n+\n{'I'*22}\n"); o2.write(f"@r{rid}\n{g_seqs[gi][:80]}\n+\n{'I'*80}\n"); rid += 1
        for u in u_parent[:80]:
            o1.write(f"@r{rid}\n{cb_b}{u}\n+\n{'I'*22}\n"); o2.write(f"@r{rid}\n{g_seqs[0][:80]}\n+\n{'I'*80}\n"); rid += 1
    ad_b1 = v.map_and_quantify([fb1, fb2], chemistry=chem, protocol_strand="forward")
    assert cb_b not in set(ad_b1.obs_names), "Case B1: 80/80 true Hamming-1 error child failed to merge when pr > q_dup!"

    # Case B2 (): Distinct Hamming-1 cell with 1 match + 100 NON-matches on saturated G0 + 30 exclusive markers MUST survive!
    fc1, fc2 = tmp_path / "b2_r1.fq", tmp_path / "b2_r2.fq"
    with fc1.open("w") as o1, fc2.open("w") as o2:
        rid = 0
        for idx, u in enumerate(u_parent):
            reps = 2 if idx < 500 else 1
            for _ in range(reps):
                o1.write(f"@r{rid}\n{cb_a}{u}\n+\n{'I'*22}\n"); o2.write(f"@r{rid}\n{g_seqs[0][:80]}\n+\n{'I'*80}\n"); rid += 1
        for gi in range(1, 100):
            o1.write(f"@r{rid}\n{cb_a}{all_u6[gi]}\n+\n{'I'*22}\n"); o2.write(f"@r{rid}\n{g_seqs[gi][:80]}\n+\n{'I'*80}\n"); rid += 1
        o1.write(f"@r{rid}\n{cb_b}{u_parent[0]}\n+\n{'I'*22}\n"); o2.write(f"@r{rid}\n{g_seqs[0][:80]}\n+\n{'I'*80}\n"); rid += 1
        for u in all_u6[3000:3100]:
            o1.write(f"@r{rid}\n{cb_b}{u}\n+\n{'I'*22}\n"); o2.write(f"@r{rid}\n{g_seqs[0][:80]}\n+\n{'I'*80}\n"); rid += 1
        for gi in range(100, 130):
            o1.write(f"@r{rid}\n{cb_b}{all_u6[gi]}\n+\n{'I'*22}\n"); o2.write(f"@r{rid}\n{g_seqs[gi][:80]}\n+\n{'I'*80}\n"); rid += 1
    ad_b2 = v.map_and_quantify([fc1, fc2], chemistry=chem, protocol_strand="forward")
    assert cb_b in set(ad_b2.obs_names), "Case B2: distinct Hamming-1 cell with 100 non-matches on saturated gene falsely merged!"


def test_p04_int64_overflow_asim_truncation_and_large_float_no_zero_or_hang() -> None:
    """P0-4 + Huge counts (2.2e9 uniform & exact Multinomial depth=1e8 crossing INT32_MAX in A_sim) must never wrap or hang."""
    import time
    import scipy.sparse as sp
    from vernier._native_bridge import call_cells_dm_gtest_native

    rng = np.random.default_rng(1)
    X_big = rng.integers(1, 5, size=(50, 200)).astype(np.float64)
    X_big = (X_big / X_big.sum(axis=1, keepdims=True) * 2.2e9).astype(np.float32)
    t0 = time.time()
    is_cell = call_cells_dm_gtest_native(sp.csr_matrix(X_big), n_threads=4, n_mc=64, obs_names=[f"C{i}" for i in range(50)]) >= 0.5
    assert time.time() - t0 < 15.0, "P0-4 hang detected on 2.2e9 matrix!"
    assert int(is_cell.sum()) == 0, f"P0-4 2.2e9 rescaled uniform null must call 0/50 without wrap or hang: called={int(is_cell.sum())}/50"

    X_a4 = np.zeros((180, 20), dtype=np.float64)
    p_bg2 = np.array([0.35, 0.25] + [0.40 / 18.0] * 18)
    p_c2 = np.array([0.02, 0.02, 0.50, 0.30] + [0.16 / 16.0] * 16)
    for i in range(150):
        X_a4[i] = rng.multinomial(int(1e8), p_bg2)
    for i in range(150, 180):
        X_a4[i] = rng.multinomial(int(5e8), p_c2)
    p_cell2 = call_cells_dm_gtest_native(sp.csr_matrix(X_a4), n_threads=4, n_mc=200, obs_names=[f'B{i}' for i in range(180)])
    is_cell2 = p_cell2 >= 0.5
    assert np.all(np.isfinite(p_cell2)) and np.all((p_cell2 >= 0.0) & (p_cell2 <= 1.0))
    # X_a4 has two disjoint 1e8-vs-5e8 UMI compositions with zero empty-droplet background (distributionally a 2-cell-type filtered plate),
    # so both populations call as deep cells without overflow or non-finite values; X_hi below verifies 0/1500 empty FP above 2^24!
    assert int(is_cell2[150:].sum()) == 30, (
        f"int64 high-depth wrap: cell_TP={int(is_cell2[150:].sum())}/30"
    )
    # Library-wide uniform MOST/max_row_sum scaling preserves 25x-50x cell-vs-empty depth separation above 2^24!
    X_hi = np.zeros((1900, 20), dtype=np.float64)
    p_soup_hi = 0.5 * p_bg2 + 0.5 * p_c2
    for i in range(1500):
        X_hi[i] = rng.multinomial(int(4e7), p_soup_hi)
    for i in range(1500, 1700):
        X_hi[i] = rng.multinomial(int(rng.integers(int(1e9), int(2e9))), p_bg2)
    for i in range(1700, 1900):
        X_hi[i] = rng.multinomial(int(rng.integers(int(1e9), int(2e9))), p_c2)
    p_hi = call_cells_dm_gtest_native(sp.csr_matrix(X_hi), n_threads=4, obs_names=[f'H{i}' for i in range(1900)])
    assert np.all(np.isfinite(p_hi)) and int((p_hi[:1500] >= 0.5).sum()) == 0 and int((p_hi[1500:] >= 0.5).sum()) == 400, (
        f"Library-wide high-depth scaling failed: empty_FP={int((p_hi[:1500] >= 0.5).sum())}/1500 cell_TP={int((p_hi[1500:] >= 0.5).sum())}/400"
    )


def test_p23_circular_origin_wrap_exon_feature(tmp_path: Path) -> None:
    """P2-3: Circular-origin exon spanning beyond clen must wrap onto [0, raw_e - clen) instead of being dropped."""
    rng = random.Random(91123)
    seq = "".join(rng.choice("ACGT") for _ in range(1200))
    fa = tmp_path / "circ.fa"; gtf = tmp_path / "circ.gtf"
    fa.write_text(f">chrM\n{seq}\n")
    gtf.write_text(
        'chrM\tref\texon\t1121\t1280\t.\t+\t.\tgene_id "G_WRAP"; transcript_id "T_WRAP"; gene_name "G_WRAP";\n'
        'chrM\tref\texon\t301\t600\t.\t+\t.\tgene_id "G_MID"; transcript_id "T_MID"; gene_name "G_MID";\n'
    )
    v = Vernier.from_reference(str(fa), str(gtf), n_threads=4)
    f1, f2 = tmp_path / "r1.fq", tmp_path / "r2.fq"
    cb = "ACGTACGTACGTACGT"
    with f1.open("w") as o1, f2.open("w") as o2:
        for i in range(60):
            u = "".join(rng.choice("ACGT") for _ in range(12))
            s = seq[1120:1195] if i < 30 else seq[5:75]
            o1.write(f"@r{i}\n{cb}{u}\n+\n{'I'*28}\n")
            o2.write(f"@r{i}\n{s}\n+\n{'I'*len(s)}\n")
    chem = ChemistrySpec(mode="standard_droplet", cb_stream=0, cdna_stream=1, cb_spans=[(0, 16)], umi_span=(16, 28), cb_len=16, umi_len=12)
    ad = v.map_and_quantify([f1, f2], chemistry=chem, protocol_strand="forward")
    gw = float(ad.X[:, list(ad.var_names).index("G_WRAP")].sum())
    assert gw >= 55.0, f"Expected >= 55 wrapped UMIs on G_WRAP, got {gw}"


def test_p02_zero_em_leakage_from_single_exon_to_silent_multi_exon(tmp_path: Path) -> None:
    """P0-2: an expressed single-exon gene sharing sequence with a silent multi-exon gene must suffer 0.0% leakage."""
    rng = np.random.default_rng(202602)
    acgt = np.array(list("ACGT"))
    rd = lambda n: "".join(rng.choice(acgt, size=n))
    cp, gtf, cur = [], [], 0
    # 20 expressed multi-exon genes + 200 silent single-exon genes (driving usual[SE] ~ 0.01) + 1 pair (SE_REAL, ME_SILENT)
    me_seqs = []
    for i in range(20):
        cp.append(rd(100)); cur += 100
        e1, intr, e2 = rd(200), "GT" + rd(96) + "AG", rd(200)
        s1 = cur; cp.append(e1); cur += 200; e1e = cur
        cp.append(intr); cur += 100
        s2 = cur; cp.append(e2); cur += 200; e2e = cur
        gtf.append(f'chr1\ts\texon\t{s1+1}\t{e1e}\t.\t+\t.\tgene_id "ME{i}"; transcript_id "TME{i}";\n')
        gtf.append(f'chr1\ts\texon\t{s2+1}\t{e2e}\t.\t+\t.\tgene_id "ME{i}"; transcript_id "TME{i}";\n')
        me_seqs.append(e1 + e2)
    for i in range(200):
        cp.append(rd(40)); cur += 40
        ex = rd(160); s1 = cur; cp.append(ex); cur += 160
        gtf.append(f'chr1\ts\texon\t{s1+1}\t{cur}\t.\t+\t.\tgene_id "PS{i}"; transcript_id "TPS{i}";\n')
    shared = rd(250); uniq_se = rd(250); uniq_me = rd(250)
    cp.append(rd(100)); cur += 100
    s_se = cur; cp.append(uniq_se + shared); cur += 500
    gtf.append(f'chr1\ts\texon\t{s_se+1}\t{cur}\t.\t+\t.\tgene_id "SE_REAL"; transcript_id "TSE";\n')
    cp.append(rd(100)); cur += 100
    s_m1 = cur; cp.append(uniq_me); cur += 250; e_m1 = cur
    cp.append("GT" + rd(96) + "AG"); cur += 100
    s_m2 = cur; cp.append(shared); cur += 250; e_m2 = cur
    gtf.append(f'chr1\ts\texon\t{s_m1+1}\t{e_m1}\t.\t+\t.\tgene_id "ME_SILENT"; transcript_id "TMS";\n')
    gtf.append(f'chr1\ts\texon\t{s_m2+1}\t{e_m2}\t.\t+\t.\tgene_id "ME_SILENT"; transcript_id "TMS";\n')
    fa, gp = tmp_path / "p02.fa", tmp_path / "p02.gtf"
    fa.write_text(">chr1\n" + "".join(cp) + "\n"); gp.write_text("".join(gtf))
    v = Vernier.from_reference(fa, gp, n_threads=2)
    r1, r2 = [], []
    for ci in range(5):
        cb = rd(16)
        for i in range(20):
            for _ in range(3):
                r1.append(cb + rd(12)); r2.append(me_seqs[i][10:110])
        for _ in range(50):
            r1.append(cb + rd(12)); r2.append(uniq_se[20:120])
        for _ in range(50):
            r1.append(cb + rd(12)); r2.append(shared[20:120])
    f1, f2 = tmp_path / "1.fq", tmp_path / "2.fq"
    f1.write_text("".join(f"@r{i}\n{s}\n+\n{'I'*28}\n" for i, s in enumerate(r1)))
    f2.write_text("".join(f"@r{i}\n{s}\n+\n{'I'*100}\n" for i, s in enumerate(r2)))
    chem = ChemistrySpec(mode="standard_droplet", cb_stream=0, cdna_stream=1, cb_spans=[(0, 16)], umi_span=(16, 28), cb_len=16, umi_len=12)
    ad = v.map_and_quantify([f1, f2], chemistry=chem, protocol_strand="forward")
    se_mean = float(ad[:, "SE_REAL"].X.toarray().mean())
    me_mean = float(ad[:, "ME_SILENT"].X.toarray().mean())
    assert me_mean <= 0.1 and se_mean >= 99.0, f"P0-2 phantom leakage! SE_REAL={se_mean:.2f}, ME_SILENT={me_mean:.2f}"


def test_p11_four_gene_shm_and_conspecific_strain_retained(tmp_path: Path) -> None:
    """P1-1: 4 somatically hypermutated genes (8% div) and 4%-divergent conspecific strain reads must be retained."""
    rng = np.random.default_rng(202611)
    acgt = np.array(list("ACGT"))
    rd = lambda n: "".join(rng.choice(acgt, size=n))
    def mut(s: str, rate: float) -> str:
        a = list(s)
        for i in range(len(a)):
            if rng.random() < rate:
                a[i] = [b for b in "ACGT" if b != a[i]][int(rng.integers(0, 3))]
        return "".join(a)
    q_ill = lambda n: "".join("F" if rng.random() < 0.9 else "5" for _ in range(n))
    cp, gtf, txs, cur = [], [], [], 0
    for gi in range(30):
        cp.append(rd(120)); cur += 120
        ex = rd(500); s1 = cur; cp.append(ex); cur += 500
        gtf.append(f'chr1\ts\texon\t{s1+1}\t{cur}\t.\t+\t.\tgene_id "G{gi:02d}"; transcript_id "T{gi:02d}";\n')
        txs.append(ex)
    fa, gp = tmp_path / "p11.fa", tmp_path / "p11.gtf"
    fa.write_text(">chr1\n" + "".join(cp) + "\n"); gp.write_text("".join(gtf))
    v = Vernier.from_reference(fa, gp, n_threads=2)
    chem = ChemistrySpec(mode="standard_droplet", cb_stream=0, cdna_stream=1, cb_spans=[(0, 16)], umi_span=(16, 28), cb_len=16, umi_len=12)

    # 4-gene SHM (8% div) + 20 normal genes:
    mut_tx = [mut(txs[i], 0.08) if i < 4 else txs[i] for i in range(30)]
    r1, r2, q1, q2 = [], [], [], []
    cbs_h = [rd(16) for _ in range(3)]
    for cb in [rd(16) for _ in range(10)] + cbs_h:
        for gi in range(4, 24):
            for _ in range(2):
                p0 = int(rng.integers(0, 350))
                r1.append(cb + rd(12)); q1.append(q_ill(28)); r2.append(txs[gi][p0:p0+150]); q2.append(q_ill(150))
    for cb in cbs_h:
        for gi in range(4):
            for _ in range(20):
                p0 = int(rng.integers(0, 350))
                r1.append(cb + rd(12)); q1.append(q_ill(28)); r2.append(mut_tx[gi][p0:p0+150]); q2.append(q_ill(150))
    f1, f2 = tmp_path / "s1.fq", tmp_path / "s2.fq"
    f1.write_text("".join(f"@r{i}\n{s}\n+\n{q}\n" for i, (s, q) in enumerate(zip(r1, q1))))
    f2.write_text("".join(f"@r{i}\n{s}\n+\n{q}\n" for i, (s, q) in enumerate(zip(r2, q2))))
    ad = v.map_and_quantify([f1, f2], chemistry=chem, protocol_strand="forward")
    ret = float(ad[cbs_h, [f"G{i:02d}" for i in range(4)]].X.sum()) / (3 * 4 * 20.0)
    assert ret >= 0.95, f"4-gene SHM wiped out: retained={ret:.3f}"

    # 4% conspecific bacterial/non-model strain (150 bp):
    st_tx = [mut(t, 0.04) for t in txs]
    r1b, r2b, q1b, q2b = [], [], [], []
    cbs_s = [rd(16) for _ in range(8)]
    for cb in cbs_s:
        for _ in range(40):
            gi = int(rng.integers(0, 30)); p0 = int(rng.integers(0, 350))
            r1b.append(cb + rd(12)); q1b.append(q_ill(28)); r2b.append(st_tx[gi][p0:p0+150]); q2b.append(q_ill(150))
    f1b, f2b = tmp_path / "b1.fq", tmp_path / "b2.fq"
    f1b.write_text("".join(f"@r{i}\n{s}\n+\n{q}\n" for i, (s, q) in enumerate(zip(r1b, q1b))))
    f2b.write_text("".join(f"@r{i}\n{s}\n+\n{q}\n" for i, (s, q) in enumerate(zip(r2b, q2b))))
    ad_b = v.map_and_quantify([f1b, f2b], chemistry=chem, protocol_strand="forward")
    assert float(ad_b.X.sum()) / (8 * 40.0) >= 0.95, f"4% conspecific strain wiped out: {float(ad_b.X.sum())}"


def test_p02_zero_em_leakage_same_locus_position_model(tmp_path: Path) -> None:
    """P0-2 same-locus PositionModel: expressed LONG_REAL with unique 5' reads must not leak 3' shared reads onto silent SHORT_SILENT."""
    rng = np.random.default_rng(202609)
    acgt = np.array(list("ACGT"))
    rd = lambda n: "".join(rng.choice(acgt, size=n))
    cp, gtf, cur = [], [], 0
    bg_seqs = []
    for i in range(40):
        cp.append(rd(120)); cur += 120
        tx = rd(600); s1 = cur; cp.append(tx); cur += 600
        gtf.append(f'chr1\ts\texon\t{s1+1}\t{cur}\t.\t+\t.\tgene_id "BG{i}"; transcript_id "TBG{i}"; gene_name "BG{i}";\n')
        bg_seqs.append(tx)
    cp.append(rd(200)); cur += 200
    # LONG_REAL (2000 bp) and SHORT_SILENT (200 bp, overlapping 3' end of LONG_REAL at same locus)
    long_tx = rd(2000); l_s = cur; cp.append(long_tx); cur += 2000; l_e = cur
    s_s = l_e - 200
    gtf.append(f'chr1\ts\texon\t{l_s+1}\t{l_e}\t.\t+\t.\tgene_id "LONG_REAL"; transcript_id "TL"; gene_name "LONG_REAL";\n')
    gtf.append(f'chr1\ts\texon\t{s_s+1}\t{l_e}\t.\t+\t.\tgene_id "SHORT_SILENT"; transcript_id "TS"; gene_name "SHORT_SILENT";\n')
    cp.append(rd(200))
    fa, gp = tmp_path / "pm.fa", tmp_path / "pm.gtf"
    fa.write_text(">chr1\n" + "".join(cp) + "\n"); gp.write_text("".join(gtf))
    v = Vernier.from_reference(fa, gp, n_threads=4)
    cbs = [rd(16) for _ in range(25)]
    f1, f2 = tmp_path / "1.fq", tmp_path / "2.fq"
    with f1.open("w") as o1, f2.open("w") as o2:
        rid = 0
        for ci, cb in enumerate(cbs):
            # Strong 3'-biased background so PositionModel strongly favors near-3' positions on short transcripts
            for bi in range(40):
                s = bg_seqs[bi][500:580]
                o1.write(f"@r{rid}\n{cb}{rd(12)}\n+\n{'I'*28}\n"); o2.write(f"@r{rid}\n{s}\n+\n{'I'*80}\n"); rid += 1
            # 30 unique 5'/body reads on LONG_REAL
            for k in range(30):
                pos = 100 + (k * 40) % 1400
                s = long_tx[pos : pos + 80]
                o1.write(f"@r{rid}\n{cb}{rd(12)}\n+\n{'I'*28}\n"); o2.write(f"@r{rid}\n{s}\n+\n{'I'*80}\n"); rid += 1
            # 40 shared 3' reads inside [1800..2000) overlapping both LONG_REAL and SHORT_SILENT
            for k in range(40):
                pos = 1820 + (k * 3) % 90
                s = long_tx[pos : pos + 80]
                o1.write(f"@r{rid}\n{cb}{rd(12)}\n+\n{'I'*28}\n"); o2.write(f"@r{rid}\n{s}\n+\n{'I'*80}\n"); rid += 1
    chem = ChemistrySpec(mode="standard_droplet", cb_stream=0, cdna_stream=1, cb_spans=[(0, 16)], umi_span=(16, 28), cb_len=16, umi_len=12)
    ad = v.map_and_quantify([f1, f2], chemistry=chem, protocol_strand="forward")
    l_sum = float(ad[:, "LONG_REAL"].X.sum())
    s_sum = float(ad[:, "SHORT_SILENT"].X.sum())
    leak = s_sum / max(1.0, l_sum + s_sum)
    assert leak < 0.02, f"Same-locus PositionModel leaked {leak*100:.1f}% onto SHORT_SILENT (LONG={l_sum:.1f}, SHORT={s_sum:.1f})"
