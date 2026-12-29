"""Regression tests for VERNIER v0.9.12 (P0-3 layout equal-cluster-weight + settle_name rescue + strict bounds, P2-2 quantify.py seam)."""
from __future__ import annotations

import itertools
from pathlib import Path
import numpy as np
import pytest

from vernier import probe
from vernier.chemistry import TSO_CORE_SEQ, UnresolvedChemistryError, infer_chemistry
from vernier.quantify import _deconvolve_barcodes_whitelist_free, quantify_molecules

_ACGT = np.array(list("ACGT"))


def _rdna(rng: np.random.Generator, n: int) -> str:
    return "".join(rng.choice(_ACGT, size=n))


def _mk_wells(rng: np.random.Generator, nw: int, length: int = 8, min_hd: int = 3) -> list[str]:
    ws: list[str] = []
    while len(ws) < nw:
        w = _rdna(rng, length)
        if all(sum(a != b for a, b in zip(w, x)) >= min_hd for x in ws):
            ws.append(w)
    return sorted(ws)


def _mut(rng: np.random.Generator, s: str, err: float) -> str:
    if err <= 0.0:
        return s
    out = list(s)
    for i, c in enumerate(out):
        if rng.random() < err:
            out[i] = str(rng.choice([b for b in "ACGT" if b != c]))
    return "".join(out)


def test_p03_dominant_clone_smooth_range_and_4dom_zero_oob(tmp_path: Path) -> None:
    """P0-3 Equal-Cluster-Weight law recovers exact [[0,16]]/[16,28] across 55%..75% dominant clones & 4dom_20x4 with 0 OOB."""
    rng_g = np.random.default_rng(123)
    genes = [_rdna(rng_g, 200) for _ in range(50)]
    for dom in (0.55, 0.70, 0.75):
        rng = np.random.default_rng(int(dom * 10000) + 7)
        cbs = [_rdna(rng, 16) for _ in range(100)]
        probs = [dom] + [(1.0 - dom) / 99.0] * 99
        f1, f2 = tmp_path / f"dom_{int(dom*100)}_1.fq", tmp_path / f"dom_{int(dom*100)}_2.fq"
        with f1.open("w") as o1, f2.open("w") as o2:
            rid = 0
            for _ in range(2500):
                cb = cbs[int(rng.choice(100, p=probs))]
                u = _rdna(rng, 12)
                g = genes[int(rng.integers(0, 50))]
                pos = int(rng.integers(0, 100))
                for _ in range(2):
                    rid += 1
                    o1.write(f"@r{rid}\n{cb+u}\n+\n{'I'*28}\n")
                    o2.write(f"@r{rid}\n{g[pos:pos+91]}\n+\n{'I'*91}\n")
        pr = probe([f1, f2])
        lay = pr["inferred_layout"]
        assert pr["status"] == "droplet_ok", f"dom={dom}: {pr}"
        assert lay["cb_spans"] == [[0, 16]] and lay["umi_span"] == [16, 28], f"dom={dom}: {lay}"

    # 4dom_20x4 seed=1 (physical bounds strictly <= 28, placed > 0)
    rng = np.random.default_rng(501)
    cbs = [_rdna(rng, 16) for _ in range(84)]
    probs = [0.20] * 4 + [0.20 / 80.0] * 80
    f1, f2 = tmp_path / "4d_1.fq", tmp_path / "4d_2.fq"
    with f1.open("w") as o1, f2.open("w") as o2:
        rid = 0
        for _ in range(3000):
            cb = cbs[int(rng.choice(84, p=probs))]
            u = _rdna(rng, 12)
            g = genes[int(rng.integers(0, 50))]
            pos = int(rng.integers(0, 100))
            for _ in range(2):
                rid += 1
                o1.write(f"@r{rid}\n{cb+u}\n+\n{'I'*28}\n")
                o2.write(f"@r{rid}\n{g[pos:pos+91]}\n+\n{'I'*91}\n")
    pr4 = probe([f1, f2])
    lay4 = pr4["inferred_layout"]
    assert pr4["status"] == "droplet_ok"
    assert lay4["cb_spans"] == [[0, 16]] and lay4["umi_span"] == [16, 28]
    assert all(0 <= a < b <= 28 for a, b in lay4["cb_spans"])
    assert 0 <= lay4["umi_span"][0] < lay4["umi_span"][1] <= 28


def test_p03_splitpool_lowcard_sharedcol_error_middle_and_right(tmp_path: Path) -> None:
    """P0-3 settle_name() rescues W2 shared-column under 3% error, middle_W2, right_W2, and bal_W5 cleanly."""
    rng = np.random.default_rng(91201)
    genes = [_rdna(rng, 200) for _ in range(50)]
    L1, L2 = _rdna(rng, 18), _rdna(rng, 18)
    w12a, w12b = _mk_wells(rng, 12), _mk_wells(rng, 12)
    cases = [
        ("W2_shared_err3", ["ACGTACGT", "TGCTAGCA"], w12a, w12b, 0.03, 24),
        ("middle_W2", w12a, _mk_wells(rng, 2), w12b, 0.0, 22),
        ("right_W2", w12a, w12b, _mk_wells(rng, 2), 0.0, 22),
        ("bal_W5", _mk_wells(rng, 5), w12a, w12b, 0.0, 24),
    ]
    for name, W1, W2, W3, err, min_cbl in cases:
        rng_s = np.random.default_rng(91200 + len(name) * 17 + int(err * 1000))
        cells = list({(int(rng_s.integers(len(W1))), int(rng_s.integers(len(W2))), int(rng_s.integers(len(W3)))) for _ in range(300)})
        f1, f2 = tmp_path / f"{name}_1.fq", tmp_path / f"{name}_2.fq"
        with f1.open("w") as o1, f2.open("w") as o2:
            rid = 0
            for _ in range(4500):
                c = cells[int(rng_s.integers(len(cells)))]
                u = _rdna(rng_s, 10)
                t = _mut(rng_s, u + W1[c[0]] + L1 + W2[c[1]] + L2 + W3[c[2]], err)
                g = genes[int(rng_s.integers(0, 50))]
                pos = int(rng_s.integers(0, 100))
                for _ in range(2):
                    rid += 1
                    o1.write(f"@r{rid}\n{t}\n+\n{'I'*len(t)}\n")
                    o2.write(f"@r{rid}\n{g[pos:pos+91]}\n+\n{'I'*91}\n")
        pr = probe([f1, f2])
        lay = pr["inferred_layout"]
        cbl = sum(b - a for a, b in lay["cb_spans"])
        assert pr["status"] == "droplet_ok" and len(lay["cb_spans"]) == 3, f"{name}: {lay}"
        assert cbl >= min_cbl and lay["umi_span"] == [0, 10], f"{name}: cb={lay['cb_spans']} umi={lay['umi_span']}"


def test_p03_guards_tso_concatemer_55_to_76_and_outer_2ver_adapter(tmp_path: Path) -> None:
    """Negative-control guards: 55%..76% TSO concatemers rejected cleanly AND 2-ver 5' adapter stays excluded from CB."""
    rng = np.random.default_rng(91202)
    genes = [_rdna(rng, 200) for _ in range(50)]
    tso_seq = (TSO_CORE_SEQ + "GGG") * 4
    for frac in (0.55, 0.65, 0.70, 0.76):
        f1, f2 = tmp_path / f"tso_{int(frac*100)}_1.fq", tmp_path / f"tso_{int(frac*100)}_2.fq"
        with f1.open("w") as o1, f2.open("w") as o2:
            for rid in range(3000):
                r1 = _rdna(rng, 28)
                if rng.random() < frac:
                    r2 = tso_seq[:91]
                else:
                    g = genes[int(rng.integers(0, 50))]
                    pos = int(rng.integers(0, 100))
                    r2 = g[pos:pos + 91]
                o1.write(f"@r{rid}\n{r1}\n+\n{'I'*28}\n")
                o2.write(f"@r{rid}\n{r2}\n+\n{'I'*91}\n")
        assert probe([f1, f2])["status"] == "tso_concatemer_artifact"
        with pytest.raises(UnresolvedChemistryError) as exc:
            infer_chemistry([f1, f2])
        assert exc.value.status == "tso_concatemer_artifact"

    # Outer 2-version 6-bp 5' adapter must NOT be absorbed into the 16-bp cell barcode
    ad1, ad2 = "ACGTAC", "TGCATG"
    cbs = [_rdna(rng, 16) for _ in range(120)]
    f1, f2 = tmp_path / "o2v_1.fq", tmp_path / "o2v_2.fq"
    with f1.open("w") as o1, f2.open("w") as o2:
        rid = 0
        for _ in range(3000):
            ci = int(rng.integers(0, 120))
            adp = ad1 if (ci % 2 == 0) else ad2
            u = _rdna(rng, 12)
            g = genes[int(rng.integers(0, 50))]
            pos = int(rng.integers(0, 100))
            for _ in range(2):
                rid += 1
                o1.write(f"@r{rid}\n{adp + cbs[ci] + u}\n+\n{'I'*34}\n")
                o2.write(f"@r{rid}\n{g[pos:pos+91]}\n+\n{'I'*91}\n")
    pr_o = probe([f1, f2])
    assert pr_o["status"] == "droplet_ok"
    assert pr_o["inferred_layout"]["cb_spans"] == [[6, 22]]
    assert pr_o["inferred_layout"]["umi_span"] == [22, 34]


def test_p22_python_quantify_presat_depth_gradient_null_zero_fp(tmp_path: Path) -> None:
    """P2-2: quantify_molecules passes pre-saturation counts into call_cells_dm_gtest_native (0 FP on saturated depth gradient)."""
    rng = np.random.default_rng(20260912)
    n_genes = 20
    p_bg = np.array([0.55, 0.20] + [0.25 / (n_genes - 2)] * (n_genes - 2), dtype=np.float64)
    cbs: list[str] = []
    while len(cbs) < 300:
        c = _rdna(rng, 16)
        if all(sum(a != b for a, b in zip(c, x)) >= 4 for x in cbs):
            cbs.append(c)
    u_pool = ["".join(t) for t in itertools.product("ACGT", repeat=6)]
    mol_tsv = tmp_path / "mols.tsv"
    depths = np.concatenate([rng.poisson(25, 200).clip(5, 60), np.linspace(80, 4200, 100).astype(int)])
    with mol_tsv.open("w") as f:
        for cb, dep in zip(cbs, depths):
            cnts = rng.multinomial(int(dep), p_bg)
            for g, c_g in enumerate(cnts):
                if c_g <= 0:
                    continue
                for idx_u in rng.choice(4096, size=int(c_g), replace=False):
                    f.write(f"{cb}\t{u_pool[int(idx_u)]}\t{g}\t*\t0\t1.0\n")
    genes_meta = [(f"G{g}", f"G{g}", "chr1", "+") for g in range(n_genes)]
    ad = quantify_molecules(mol_tsv, genes_meta=genes_meta, txs_meta=[], apply_renyi2_saturation=True)
    n_fp = int((ad.obs["p_cell"].to_numpy() >= 0.5).sum())
    assert n_fp == 0, f"Expected 0 FP on pre-saturation depth-gradient null, got {n_fp}/300"


def test_p22_python_deconvolve_5bp_umi_multigene_tuple_and_union_prob() -> None:
    """P2-2: Python deconvolver uses empirical Renyi-2 m_eff (5-bp UMI probe 4b), full multi-gene tuple, and exact q1 union prob."""
    rng = np.random.default_rng(42)
    # 1. Probe 4b: distinct Hamming-1 cell with 5-bp UMIs (parent 700 UMIs on g0; child 100 random 5-bp UMIs on g0 + 40 exclusive markers)
    u_par = [_rdna(rng, 5) for _ in range(700)]
    u_ch0 = [_rdna(rng, 5) for _ in range(100)]
    u_chm = [_rdna(rng, 5) for _ in range(40)]
    cb_reads_5bp = {
        "AAAAAAAAAAAAAAAA": [(u, (0,), 0, 1.0, 0) for u in u_par],
        "AAAAAAAAAAAAAAAC": [(u, (0,), 0, 1.0, 0) for u in u_ch0]
        + [(u, (1 + i,), 0, 1.0, 0) for i, u in enumerate(u_chm)],
    }
    cm5 = _deconvolve_barcodes_whitelist_free(cb_reads_5bp, has_umi=True)
    assert cm5["AAAAAAAAAAAAAAAC"] == "AAAAAAAAAAAAAAAC", "5-bp UMI distinct cell was falsely merged!"

    # 2. Full multi-gene equivalence tuple (0, 1) vs (0, 2) must NOT collide as g[0]==0
    u_shared = [_rdna(rng, 10) for _ in range(25)]
    cb_reads_mg = {
        "CCCCCCCCCCCCCCCC": [(u, (0, 1), 0, 1.0, 0) for u in u_shared] + [(_rdna(rng, 10), (10 + i,), 0, 1.0, 0) for i in range(400)],
        "CCCCCCCCCCCCCCCA": [(u, (0, 2), 0, 1.0, 0) for u in u_shared] + [(_rdna(rng, 10), (500 + i,), 0, 1.0, 0) for i in range(20)],
    }
    cm_mg = _deconvolve_barcodes_whitelist_free(cb_reads_mg, has_umi=True)
    assert cm_mg["CCCCCCCCCCCCCCCA"] == "CCCCCCCCCCCCCCCA", "Distinct multi-gene tuples (0,1) vs (0,2) falsely collided!"

    # 3. Case B1 (true 1-edit error child on saturated gene where pr > q_dup -> MUST merge via q1 = q_dup + (1-q_dup)*pr!)
    u_sat = [_rdna(rng, 6) for _ in range(2800)]
    cb_reads_b1 = {
        "GGGGGGGGGGGGGGGG": [(u, (0,), 0, 1.0, 0) for u in u_sat] + [(u, (0,), 0, 1.0, 0) for u in u_sat[:200]],
        "GGGGGGGGGGGGGGGA": [(u, (0,), 0, 1.0, 0) for u in u_sat[:80]],
    }
    cm_b1 = _deconvolve_barcodes_whitelist_free(cb_reads_b1, has_umi=True)
    assert cm_b1["GGGGGGGGGGGGGGGA"] == "GGGGGGGGGGGGGGGG", "True 100%-overlapping 1-edit child failed to merge!"
