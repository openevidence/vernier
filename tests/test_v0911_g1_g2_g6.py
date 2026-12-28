"""Regression tests for v0.9.11 first-principles G6 strand, G1 repeat/intergenic, and G2 3' poly(A) laws."""
from __future__ import annotations

import random
from pathlib import Path

import numpy as np

from vernier.chemistry import ChemistrySpec
from vernier.pipeline import Vernier

RC_TBL = str.maketrans("ACGTacgt", "TGCAtgca")
def _rc(s: str) -> str:
    return s[::-1].translate(RC_TBL)


def test_v0911_g6_barcoded_low_amplitude_strand_and_rc_symmetry(tmp_path: Path) -> None:
    """Barcoded nuclear library with 68% forward / 32% reverse exon reads (|share - 0.5| = 0.18 < 0.25, |z| >> 3.29)
    must infer strand=+1 (and -1 on exact RC), whereas v0.9.10 left inferred_strand=0!
    """
    rng = random.Random(20260911)
    rs = lambda n: "".join(rng.choices("ACGT", k=n))
    gseq = rs(120000)
    fa, gtf = tmp_path / "g.fa", tmp_path / "g.gtf"
    fa.write_text(f">c1\n{gseq}\n")
    lines = []
    for i in range(60):
        a = 1000 + i * 1800
        lines.append(f'c1\ts\texon\t{a}\t{a+800}\t.\t+\t.\tgene_id "G{i}"; gene_name "G{i}"; transcript_id "T{i}";')
    gtf.write_text("\n".join(lines) + "\n")
    v = Vernier.from_reference(fa, gtf, n_threads=4)

    cbs = [rs(16) for _ in range(30)]
    f1, f2, f2_rc = tmp_path / "1.fq", tmp_path / "2.fq", tmp_path / "2_rc.fq"
    with f1.open("w") as o1, f2.open("w") as o2, f2_rc.open("w") as o2r:
        for i in range(6000):
            gi = i % 60
            a = 1000 + gi * 1800 - 1
            pos = a + rng.randrange(0, 650)
            s = gseq[pos : pos + 80]
            if (i // 60) % 100 >= 68:
                s = _rc(s)
            tech = cbs[i % 30] + rs(12)
            o1.write(f"@r{i}\n{tech}\n+\n{'I'*28}\n")
            o2.write(f"@r{i}\n{s}\n+\n{'I'*80}\n")
            o2r.write(f"@r{i}\n{_rc(s)}\n+\n{'I'*80}\n")

    chem = ChemistrySpec(mode="standard_droplet", cb_stream=0, cdna_stream=1, cb_spans=[(0, 16)], umi_span=(16, 28), cb_len=16, umi_len=12)
    ad_f = v.map_and_quantify([f1, f2], chemistry=chem, protocol_strand="auto")
    ad_r = v.map_and_quantify([f1, f2_rc], chemistry=chem, protocol_strand="auto")
    assert ad_f.uns["vernier_mapping_stats"]["inferred_strand"] == 1
    assert ad_r.uns["vernier_mapping_stats"]["inferred_strand"] == -1
    assert float(np.max(np.abs(ad_f.X.toarray() - ad_r.X.toarray()))) == 0.0


def test_v0911_g1_continuous_intergenic_posterior_and_shard_parity(tmp_path: Path) -> None:
    """A read matching 1 genic locus + 9 identical intergenic loci must receive continuous posterior weight
    ~0.10 (1/10, NOT 1.0 as in v0.9.10!), while a purely genic gene keeps exact 1.0 and Direct == merge_shards!
    """
    rng = random.Random(20260912)
    rs = lambda n: "".join(rng.choices("ACGT", k=n))
    rep = rs(90)
    uniq = rs(90)
    chunks = [rs(500), uniq, rs(500), rep, rs(500)]
    for _ in range(9):
        chunks.extend([rep, rs(500)])
    gseq = "".join(chunks)
    u0 = gseq.index(uniq) + 1
    r0 = gseq.index(rep) + 1
    fa, gtf = tmp_path / "g.fa", tmp_path / "g.gtf"
    fa.write_text(f">c1\n{gseq}\n")
    gtf.write_text(
        f'c1\ts\texon\t{u0}\t{u0+89}\t.\t+\t.\tgene_id "UNIQ_G"; gene_name "UNIQ_G"; transcript_id "TU";\n'
        f'c1\ts\texon\t{r0}\t{r0+89}\t.\t+\t.\tgene_id "REP_SINK"; gene_name "REP_SINK"; transcript_id "TR";\n'
    )
    v = Vernier.from_reference(fa, gtf, n_threads=4)
    cbs = [rs(16) for _ in range(10)]
    f1, f2 = tmp_path / "1.fq", tmp_path / "2.fq"
    with f1.open("w") as o1, f2.open("w") as o2:
        for i in range(400):
            cb = cbs[i % 10]
            umi = rs(12)
            seq = uniq if i < 200 else rep
            for dup in range(2):
                o1.write(f"@r{i}_{dup}\n{cb}{umi}\n+\n{'I'*28}\n")
                o2.write(f"@r{i}_{dup}\n{seq}\n+\n{'I'*90}\n")
    chem = ChemistrySpec(mode="standard_droplet", cb_stream=0, cdna_stream=1, cb_spans=[(0, 16)], umi_span=(16, 28), cb_len=16, umi_len=12)
    ad = v.map_and_quantify([f1, f2], chemistry=chem, protocol_strand="forward")
    u_sum = float(ad[:, "UNIQ_G"].X.sum())
    r_sum = float(ad[:, "REP_SINK"].X.sum())
    assert abs(u_sum - 200.0) <= 1.0, f"Purely genic count drifted: {u_sum}"
    assert 15.0 <= r_sum <= 25.0, f"Expected continuous ~20.0 (200 * 1/10) for 1:9 genic:intergenic repeat, got {r_sum}"

    sh1, sh2 = tmp_path / "s1.vsh", tmp_path / "s2.vsh"
    f1a, f2a, f1b, f2b = tmp_path / "1a.fq", tmp_path / "2a.fq", tmp_path / "1b.fq", tmp_path / "2b.fq"
    l1 = f1.read_text().splitlines(True); l2 = f2.read_text().splitlines(True)
    mid = (len(l1) // 8) * 4
    f1a.write_text("".join(l1[:mid])); f2a.write_text("".join(l2[:mid]))
    f1b.write_text("".join(l1[mid:])); f2b.write_text("".join(l2[mid:]))
    v.map_and_quantify([f1a, f2a], chemistry=chem, protocol_strand="forward", emit_shards=sh1)
    v.map_and_quantify([f1b, f2b], chemistry=chem, protocol_strand="forward", emit_shards=sh2)
    ad_m = v.merge_shards([sh1, sh2])
    ad_m = ad_m[ad.obs_names, ad.var_names]
    assert float(np.max(np.abs(ad.X.toarray() - ad_m.X.toarray()))) == 0.0


def test_v0911_g2_polya_retrocopy_neutralization_and_rc_symmetry(tmp_path: Path) -> None:
    """A 3' polyadenylated read (65 bp exon + 15 bp untemplated poly(A)) competing against a processed retrocopy
    that has genomic A*15 at its 3' end must NOT be stolen by the retrocopy (fails on v0.9.10, passes on v0.9.11!),
    with exact RC symmetry!
    """
    rng = random.Random(20260913)
    rs = lambda n: "".join(rng.choices("ACGT", k=n))
    ex = rs(75)
    flank_parent = "CGCGTGCGTACGTAG" + rs(40)
    flank_retro = "A" * 12 + rs(40)
    gseq = rs(800) + ex + flank_parent + rs(1200) + ex + flank_retro + rs(800)
    p0 = gseq.index(ex + flank_parent) + 1
    r0 = gseq.index(ex + flank_retro) + 1
    fa, gtf = tmp_path / "g.fa", tmp_path / "g.gtf"
    fa.write_text(f">c1\n{gseq}\n")
    gtf.write_text(
        f'c1\ts\texon\t{p0}\t{p0+74}\t.\t+\t.\tgene_id "PARENT"; gene_name "PARENT"; transcript_id "TP";\n'
        f'c1\ts\texon\t{r0}\t{r0+86}\t.\t+\t.\tgene_id "RETRO"; gene_name "RETRO"; transcript_id "TR";\n'
    )
    v = Vernier.from_reference(fa, gtf, n_threads=4)
    cbs = [rs(16) for _ in range(10)]
    f1, f2, f2r = tmp_path / "1.fq", tmp_path / "2.fq", tmp_path / "2r.fq"
    read_pa = ex + "A" * 12
    with f1.open("w") as o1, f2.open("w") as o2, f2r.open("w") as o2r:
        for i in range(200):
            tech = cbs[i % 10] + rs(12)
            o1.write(f"@r{i}\n{tech}\n+\n{'I'*28}\n")
            o2.write(f"@r{i}\n{read_pa}\n+\n{'I'*len(read_pa)}\n")
            o2r.write(f"@r{i}\n{_rc(read_pa)}\n+\n{'I'*len(read_pa)}\n")
    chem = ChemistrySpec(mode="standard_droplet", cb_stream=0, cdna_stream=1, cb_spans=[(0, 16)], umi_span=(16, 28), cb_len=16, umi_len=12)
    ad_f = v.map_and_quantify([f1, f2], chemistry=chem, protocol_strand="forward")
    ad_r = v.map_and_quantify([f1, f2r], chemistry=chem, protocol_strand="reverse")
    p_cnt = float(ad_f[:, "PARENT"].X.sum())
    r_cnt = float(ad_f[:, "RETRO"].X.sum())
    assert p_cnt >= 95.0, f"Retrocopy stole poly(A) reads from parent gene! PARENT={p_cnt}, RETRO={r_cnt}"
    assert float(np.max(np.abs(ad_f.X.toarray() - ad_r.X.toarray()))) == 0.0


def test_g1_umi_mode_isoform_matrix_uses_mol_w(tmp_path: Path) -> None:
    """G1 Blocker 3: UMI-mode compute_isoforms=True must weight eq_tx by mol_w just like X_tot."""
    rng = random.Random(91133)
    def rs(n: int) -> str:
        return "".join(rng.choice("ACGT") for _ in range(n))
    uniq_ex = rs(240)
    rep_ex = rs(240)
    parts = [rs(500), uniq_ex, rs(500), rep_ex, rs(500)]
    u_start = 501; u_end = u_start + 239
    r_start = u_end + 501; r_end = r_start + 239
    for _ in range(9):
        parts.append(rep_ex); parts.append(rs(500))
    fa = tmp_path / "iso.fa"; gtf = tmp_path / "iso.gtf"
    fa.write_text(">chr1\n" + "".join(parts) + "\n")
    gtf.write_text(
        f'chr1\tref\texon\t{u_start}\t{u_end}\t.\t+\t.\tgene_id "G_UNIQ"; transcript_id "T_UNIQ"; gene_name "G_UNIQ";\n'
        f'chr1\tref\texon\t{r_start}\t{r_end}\t.\t+\t.\tgene_id "G_REP"; transcript_id "T_REP"; gene_name "G_REP";\n'
    )
    v = Vernier.from_reference(str(fa), str(gtf), n_threads=4)
    f1, f2 = tmp_path / "r1.fq", tmp_path / "r2.fq"
    cb = "ACGTACGTACGTACGT"
    with f1.open("w") as o1, f2.open("w") as o2:
        idx = 0
        for _ in range(50):
            u = rs(12); s = uniq_ex[20:100]
            o1.write(f"@u{idx}\n{cb}{u}\n+\n{'I'*28}\n"); o2.write(f"@u{idx}\n{s}\n+\n{'I'*80}\n"); idx += 1
        for _ in range(50):
            u = rs(12); s = rep_ex[20:100]
            o1.write(f"@r{idx}\n{cb}{u}\n+\n{'I'*28}\n"); o2.write(f"@r{idx}\n{s}\n+\n{'I'*80}\n"); idx += 1
    chem = ChemistrySpec(mode="standard_droplet", cb_stream=0, cdna_stream=1, cb_spans=[(0, 16)], umi_span=(16, 28), cb_len=16, umi_len=12)
    ad = v.map_and_quantify([f1, f2], chemistry=chem, protocol_strand="forward", compute_isoforms=True)
    x_sum = float(ad.X.sum())
    iso_mat = ad.uns["vernier_isoform_matrix"]
    iso_sum = float(iso_mat.sum())
    assert 52.0 <= x_sum <= 58.0, f"Expected 1:9 repeat X_tot ~55.1, got {x_sum}"
    assert abs(iso_sum - x_sum) < 0.25, f"Expected UMI isoform sum {iso_sum} to match X_tot {x_sum}"
