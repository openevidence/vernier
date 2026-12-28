"""Regression tests for multi-version split-pool linkers, variable fillers, and middle UMIs (v0.9.10)."""
from __future__ import annotations

import random
import pytest
from vernier.chemistry import infer_chemistry_from_streams
from vernier.pipeline import Vernier

L1 = "GTGGCCGATGTTTCGCATCGGCGTACGACT"
L2 = "ATCCACGTGCTTGAGACTGTGG"
L3 = "CGACTCACTACAGGG"
L1B = "TGCAATGCTAGCTAGTCGATCGTAGCTACG"
L2B = "CGTTAGCATGCTAGCTGATCGA"


def _mutate(rng: random.Random, s: str, sub_p: float = 0.004, indel_p: float = 0.0005) -> str:
    out = []
    for ch in s:
        u = rng.random()
        if u < indel_p * 0.5:
            continue
        if u < indel_p:
            out.append(rng.choice("ACGT"))
        out.append(rng.choice([b for b in "ACGT" if b != ch]) if rng.random() < sub_p else ch)
    return "".join(out)


def _sim_splitpool(kit: str, n_reads: int = 10000, seed: int = 500) -> tuple[list[str], list[str]]:
    rng = random.Random(seed)
    rs = lambda n: "".join(rng.choices("ACGT", k=n))
    W = [[rs(8) for _ in range(48)] for _ in range(3)]
    cells = list({tuple(rng.randrange(48) for _ in range(3)) for _ in range(220)})
    r1, r2 = [], []
    for _ in range(n_reads):
        c = rng.choice(cells)
        u = rs(10)
        if kit == "two_linkers":
            v2 = rng.random() < 0.45
            t = u + W[0][c[0]] + (L1B if v2 else L1) + W[1][c[1]] + (L2B if v2 else L2) + W[2][c[2]]
        elif kit == "filler":
            fil = "ACGT" if rng.random() < 0.5 else ""
            t = u + W[0][c[0]] + L1[:14] + fil + L1[14:] + W[1][c[1]] + L2 + W[2][c[2]]
        elif kit == "middle_umi":
            t = W[0][c[0]] + L1[:16] + u + L2[:16] + W[1][c[1]] + L3 + W[2][c[2]]
        else:
            raise ValueError(kit)
        r1.append(_mutate(rng, t))
        r2.append(rs(91))
    return r1, r2


@pytest.mark.parametrize(
    "kit,exp_parts,exp_umi,expect_v2",
    [
        ("two_linkers", [(10, 18), (48, 56), (78, 86)], (0, 10), True),
        ("filler", [(10, 18), (52, 60)], (0, 10), True),
        ("middle_umi", [(0, 8), (50, 58), (73, 81)], (24, 34), False),
    ],
)
def test_v0910_splitpool_two_linkers_filler_and_middle_umi_and_swap_symmetry(kit, exp_parts, exp_umi, expect_v2):
    r1, r2 = _sim_splitpool(kit, n_reads=10000, seed=500)
    c_fwd = infer_chemistry_from_streams([r1, r2])
    c_swp = infer_chemistry_from_streams([r2, r1])
    assert c_fwd.mode == "combinatorial" and c_swp.mode == "combinatorial"
    assert c_fwd.cb_stream == 0 and c_swp.cb_stream == 1
    assert c_fwd.umi_span == exp_umi and c_swp.umi_span == exp_umi
    assert len(c_fwd.cb_spans) == 3 and c_fwd.cb_spans == c_swp.cb_spans
    for p in exp_parts:
        assert p in c_fwd.cb_spans, (kit, c_fwd.cb_spans)
    if expect_v2:
        assert c_fwd.anchor_spec.startswith("__LINKED__ V2 ")
    else:
        assert c_fwd.anchor_spec.startswith("__LINKED__ M1 ")


def test_v0910_two_linkers_and_middle_umi_end_to_end_cell_recovery(tmp_path):
    """End-to-end mapping of two_linkers and middle_umi must recover ~220 cells (zero cell doubling, zero exit 3)."""
    rng = random.Random(77)
    gseq = "".join(rng.choices("ACGT", k=12000))
    fa, gtf = tmp_path / "g.fa", tmp_path / "g.gtf"
    fa.write_text(f">chr1\n{gseq}\n")
    genes = [(500 + 800 * i, 1100 + 800 * i) for i in range(12)]
    with gtf.open("w") as f:
        for i, (a, b) in enumerate(genes):
            f.write(f'chr1\tsim\texon\t{a+1}\t{b}\t.\t+\t.\tgene_id "G{i}"; gene_name "G{i}"; transcript_id "T{i}";\n')
    v = Vernier.from_reference(fa, gtf, n_threads=4)
    for kit in ("two_linkers", "middle_umi"):
        r1s, _ = _sim_splitpool(kit, n_reads=12000, seed=501)
        f1, f2 = tmp_path / f"{kit}_1.fq", tmp_path / f"{kit}_2.fq"
        with f1.open("w") as o1, f2.open("w") as o2:
            for i, s1 in enumerate(r1s):
                a, b = genes[i % len(genes)]
                s2 = gseq[a + 20 : a + 111]
                o1.write(f"@r{i}\n{s1}\n+\n{'F'*len(s1)}\n")
                o2.write(f"@r{i}\n{s2}\n+\n{'F'*len(s2)}\n")
        ad = v.map_and_quantify([f1, f2], protocol_strand="forward")
        totals = ad.X.sum(axis=1).A1
        big = int((totals >= 10).sum())
        assert 200 <= big <= 230, (kit, big, int(ad.n_obs))
