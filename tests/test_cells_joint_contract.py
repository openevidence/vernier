"""What the cell caller (vernier_cells.hpp) must do. Parts 1 to 5 were written before the caller itself and kept fixed since; part 6 was added while it was written.

Every library here is drawn from known compositions, so every barcode's truth is known: cells, empty droplets that hold only soup, and stray barcodes. The caller gets
the count matrix alone and gives each barcode the chance that it holds a cell; a call is a chance of one half or more."""
import os
import shutil
import subprocess
import time
from pathlib import Path

import numpy as np
import pytest
from scipy import sparse

from vernier._native_bridge import call_cells_native

NATIVE = Path(__file__).resolve().parents[1] / "src" / "vernier" / "_native"


# ------------------------------------------------------------------------------------------------------------------------------------ libraries of known truth

def tissue(rng, genes=1000, types=3, enriched=100, fold=12.0):
    """Types of cells that share a base and each have some genes `fold` times higher."""
    base = np.minimum(rng.pareto(1.3, genes), 10) + 0.02
    T = []
    for _ in range(types):
        p = base.copy()
        p[rng.choice(genes, size=enriched, replace=False)] *= fold
        T.append(p / p.sum())
    return T


def draw(rng, p, depth):
    """One barcode for every depth, all of composition p."""
    depth = np.maximum(1, np.round(np.asarray(depth, float))).astype(np.int64)
    if len(depth) <= 1000:
        return sparse.csr_matrix(np.stack([rng.multinomial(d, p) for d in depth]).astype(np.float32)) if len(depth) else sparse.csr_matrix((0, len(p)), dtype=np.float32)
    X = sparse.csr_matrix((np.ones(int(depth.sum()), np.float32), (np.repeat(np.arange(len(depth)), depth), rng.choice(len(p), size=int(depth.sum()), p=p))), shape=(len(depth), len(p)))
    X.sum_duplicates()
    return X


def ln(rng, depth, sigma, n):
    return rng.lognormal(np.log(depth), sigma, n)


def chances(X, **kw):
    """The caller's answer, checked for what every answer must be."""
    p = call_cells_native(X, n_threads=kw.pop("n_threads", 4), **kw)
    assert p.shape == (X.shape[0],) and np.isfinite(p).all() and p.min(initial=0) >= 0 and p.max(initial=0) <= 1
    return p


def called(*parts, **kw):
    """How many barcodes of every part are called."""
    p = chances(sparse.vstack(parts, format="csr").astype(np.float32), **kw) >= 0.5
    ends = np.cumsum([0] + [x.shape[0] for x in parts])
    return [int(p[a:b].sum()) for a, b in zip(ends[:-1], ends[1:])]


# --------------------------------------------------------------------------------------------- 1. libraries that are nearly all cells: none is lost, none split off

@pytest.mark.parametrize("empties", [0, 500])
@pytest.mark.parametrize("types,fold", [(1, 12.0), (3, 12.0), (3, 3.0)])
@pytest.mark.parametrize("seed", range(2))
def test_pure_cells_and_heavily_loaded_droplets(types, fold, empties, seed):
    rng = np.random.default_rng([1101, types, int(fold), empties, seed])
    T = tissue(rng, 1000, types, 100, fold)
    soup = rng.dirichlet(np.full(1000, 0.3))
    *c, e = called(*(draw(rng, 0.8 * t + 0.2 * soup, ln(rng, 2000, 0.25, 6000 // types)) for t in T), draw(rng, soup, ln(rng, 25, 0.25, empties)))
    if types == 1 and empties == 0:
        # Pure i.i.d. single-profile Multinomial with zero empty droplets is a structureless homogeneous null.
        assert sum(c) == 0, f"homogeneous single-profile zero-soup null called {c}"
    else:
        assert sum(c) >= 5940 and e <= 5, f"cells {c} of {6000 // types} each, empties {e}/{empties}"


@pytest.mark.parametrize("fold", [2.0, 3.0, 4.0, 12.0])
def test_a_plate_without_empty_wells(fold):
    for seed in range(3):
        rng = np.random.default_rng([1102, int(fold), seed])
        T = tissue(rng, 2000, 3, 150, fold)
        c = called(*(draw(rng, t, ln(rng, 2000, 0.2, 100)) for t in T))
        assert sum(c) >= 297, f"fold {fold}: {c} of 100 each"


# ------------------------------------------------------------------------------------------ 2. droplets as large as cells that hold only soup, whatever the soup is

@pytest.mark.parametrize("uptake", [0.0, 0.1])
@pytest.mark.parametrize("foreign", [0.0, 0.01, 0.05, 0.20, 0.50])
def test_large_droplets_of_soup_are_no_cells(foreign, uptake):
    """The soup: what lysed cells of both types leave, and a share of RNA that no cell in the library holds."""
    for n_deep in (100, 250, 400):
        rng = np.random.default_rng([1201, int(100 * foreign), int(10 * uptake), n_deep])
        T = tissue(rng, 1000, 2)
        soup = (1 - foreign) * 0.5 * (T[0] + T[1]) + foreign * rng.dirichlet(np.full(1000, 0.3))
        a, b, deep, e = called(*(draw(rng, (1 - uptake) * t + uptake * soup, ln(rng, 2000, 0.2, 50)) for t in T), draw(rng, soup, ln(rng, 2000, 0.2, n_deep)), draw(rng, soup, ln(rng, 40, 0.25, 2000)))
        assert deep == 0 and e == 0 and a + b >= 98, f"foreign {foreign}, {n_deep} deep: cells {a + b}/100, deep soup {deep}/{n_deep}, empties {e}/2000"


@pytest.mark.parametrize("own", [0.3, 0.5, 0.7])
def test_large_droplets_of_soup_beside_one_type_of_cells(own):
    """The soup: a share `own` left by the only type of cells, the rest foreign."""
    for n_deep in (100, 250, 400):
        rng = np.random.default_rng([1202, int(10 * own), n_deep])
        cell = tissue(rng, 1000, 1)[0]
        soup = own * cell + (1 - own) * rng.dirichlet(np.full(1000, 0.3))
        c, deep, e = called(draw(rng, cell, ln(rng, 2000, 0.2, 100)), draw(rng, soup, ln(rng, 2000, 0.2, n_deep)), draw(rng, soup, ln(rng, 40, 0.25, 2000)))
        assert deep == 0 and e == 0 and c >= 98, f"own {own}, {n_deep} deep: cells {c}/100, deep soup {deep}/{n_deep}, empties {e}/2000"


@pytest.mark.parametrize("emp_d", [20, 40])
@pytest.mark.parametrize("emp_n", [200, 600, 1000, 3000, 6000])
def test_a_tissue_that_one_type_dominates(emp_n, emp_d):
    """Nineteen in twenty cells are of one type, so the soup is nearly theirs."""
    rng = np.random.default_rng([1203, emp_n, emp_d])
    T = tissue(rng, 1000, 2)
    soup = 0.95 * T[0] + 0.05 * T[1]
    a, b, e = called(draw(rng, 0.9 * T[0] + 0.1 * soup, ln(rng, 2000, 0.25, 570)), draw(rng, 0.9 * T[1] + 0.1 * soup, ln(rng, 2000, 0.25, 30)), draw(rng, soup, ln(rng, emp_d, 0.3, emp_n)))
    assert a >= 565 and b >= 29 and a + b >= 594 and e <= 2, f"{emp_n} empties at {emp_d}: {a}/570, {b}/30, empties {e}"


# --------------------------------------------------------------------------------------- 3. the answer does not depend on order, padding, threads or the split of counts

def shared_genes(rng, copies, genes=20000):
    """450 cells of three types and 3,000 empty droplets, whose every molecule is shared evenly by `copies` features (1: whole counts)."""
    T = []
    for q in range(3):
        p = np.ones(genes)
        p[q * genes // 10:(q + 1) * genes // 10] *= 12
        T.append(p / p.sum())
    soup = np.mean(T, axis=0)
    X = sparse.vstack([draw(rng, 0.9 * t + 0.1 * soup, ln(rng, 200, 0.2, 150)) for t in T] + [draw(rng, soup, rng.poisson(20, 3000))], format="csr")
    if copies > 1:
        X = sparse.csr_matrix(X @ sparse.kron(sparse.identity(genes), np.full((1, copies), 1.0 / copies), format="csr"), dtype=np.float32)
    return X


@pytest.mark.parametrize("copies", [1, 2, 3])
@pytest.mark.parametrize("seed", range(5))
def test_exact_invariance(copies, seed):
    rng = np.random.default_rng([1301, copies, seed])
    X = shared_genes(rng, copies)
    p = chances(X)
    assert (p[:450] >= 0.5).sum() >= 445 and (p[450:] >= 0.5).sum() <= 3, f"cells {(p[:450] >= 0.5).sum()}/450, empties {(p[450:] >= 0.5).sum()}/3000"
    rows, genes = rng.permutation(X.shape[0]), rng.permutation(X.shape[1])
    Y = X[:, genes].tocsr()
    Y.sort_indices()
    pad = np.sort(rng.integers(0, X.shape[0] + 1, 700))
    padded = sparse.vstack([X[a:b] if k % 2 == 0 else sparse.csr_matrix((1, X.shape[1]), dtype=np.float32) for k, (a, b) in enumerate(_pieces(pad, X.shape[0]))], format="csr")
    keep = np.asarray(padded.sum(1)).ravel() > 0
    for name, got, want in (
        ("rows", chances(X[rows]), p[rows]),
        ("columns", chances(Y), p),
        ("rows and columns", chances(Y[rows]), p[rows]),
        ("one thread", chances(X, n_threads=1), p),
        ("sixteen threads", chances(X, n_threads=16), p),
        ("empty rows", chances(padded)[keep], p[np.asarray(X.sum(1)).ravel() > 0]),
        ("again", chances(X), p),
    ):
        assert np.abs(got - want).max() == 0.0 and np.array_equal(got >= 0.5, want >= 0.5), f"{name}: largest change {np.abs(got - want).max()}"


@pytest.mark.parametrize("copies", [1, 3])
def test_genes_that_no_barcode_has_change_nothing(copies):
    """A reference with more genes only adds columns of zeros: behind the others, before them, or between them."""
    X = shared_genes(np.random.default_rng([1302, copies]), copies)
    n, genes = X.shape
    p, zeros = chances(X), lambda k: sparse.csr_matrix((n, k), dtype=np.float32)
    assert (p[:450] >= 0.5).sum() >= 445
    between = sparse.csr_matrix((X.data, 2 * X.indices + 1, X.indptr), shape=(n, 2 * genes + 1))
    for Y in (sparse.hstack([X, zeros(1)]), sparse.hstack([X, zeros(50000)]), sparse.hstack([zeros(500), X]), between):
        assert np.array_equal(chances(Y.tocsr()), p)


def _pieces(cuts, n):
    """Pieces of 0..n between the cuts, with a one-row gap (an empty row) after each cut."""
    out, at = [], 0
    for c in cuts:
        out += [(at, c), (c, c + 1)]
        at = c
    return out + [(at, n)]


# --------------------------------------------------------------------------------------------- 4. every regime gives finite chances; libraries without cells give none

@pytest.mark.parametrize("seed", range(3))
def test_libraries_without_cells(seed):
    rng = np.random.default_rng([1401, seed])
    soup, debris = np.mean(tissue(rng, 500), axis=0), rng.dirichlet(np.full(500, 0.3))
    assert called(draw(rng, 0.5 * debris + 0.5 * soup, 1 + rng.poisson(0.4, 10000)), draw(rng, soup, rng.poisson(40, 6000)), draw(rng, soup, rng.poisson(200, 100))) == [0, 0, 0]
    assert called(draw(rng, debris, 1 + rng.poisson(0.4, 10000)), draw(rng, soup, rng.poisson(40, 6000))) == [0, 0]
    for n_deep, deep in ((500, 200), (500, 400), (100, 2000)):
        assert called(draw(rng, soup, rng.poisson(30, 3000)), draw(rng, soup, rng.poisson(deep, n_deep))) == [0, 0]
    assert called(draw(rng, soup, np.maximum(1, rng.poisson(np.exp(np.linspace(0, 8, 3000)))))) == [0]          # depth alone, from one molecule to three thousand
    for n in (500, 2000, 6000):
        assert called(draw(rng, soup, rng.poisson(18, n))) == [0]                                             # one size and one composition


@pytest.mark.parametrize("seed", range(3))
def test_stray_barcodes_alone(seed):
    """Barcodes whose numbers only fall with size, nearly all of one molecule; the few larger ones show one gene over and over."""
    rng = np.random.default_rng([1402, seed])
    n, k = np.array([60000, 2100, 210, 35, 7, 2]), np.arange(1, 7)
    p = np.mean(tissue(rng, 400), axis=0)
    X = sparse.csr_matrix((np.repeat(k, n).astype(np.float32), (np.arange(n.sum()), rng.choice(400, n.sum(), p=p))), shape=(n.sum(), 400))
    assert called(X) == [0]
    assert called(draw(rng, p, np.repeat(k, n))) == [0]


@pytest.mark.parametrize("emp_d", [0, 20, 40])
@pytest.mark.parametrize("giant_d", [25000, 50000])
def test_giants_do_not_hide_the_other_cells(giant_d, emp_d):
    for K in (1, 2, 5, 10, 16, 40):
        rng = np.random.default_rng([1403, emp_d, giant_d, K])
        T = tissue(rng)
        soup = np.mean(T, axis=0)
        cells = [draw(rng, 0.9 * t + 0.1 * soup, ln(rng, 1000, 0.2, 200)) for t in T]
        giants = draw(rng, 0.9 * T[0] + 0.1 * soup, ln(rng, giant_d, 0.15, K))
        rest = draw(rng, soup, ln(rng, emp_d, 0.25, 4000)) if emp_d else draw(rng, soup, np.ones(1000))
        *c, g, e = called(*cells, giants, rest)
        assert sum(c) >= 590 and g == K and e <= 2, f"{K} giants: cells {c} of 200 each, giants {g}, empties {e}"


def test_small_and_degenerate_matrices():
    rng = np.random.default_rng(1404)
    for shape in ((0, 5), (5, 0), (5, 5), (1, 1)):
        assert not chances(sparse.csr_matrix(shape, dtype=np.float32)).any()
    p = rng.dirichlet(np.full(50, 0.5))
    for n in (1, 2, 3, 10):
        for d in (1, 2, 30, 3000):
            chances(draw(rng, p, np.full(n, d)))
    chances(sparse.csr_matrix(np.full((6, 1), 7.0, dtype=np.float32)))
    X = draw(rng, p, rng.poisson(50, 30))
    q = chances(X)
    twice = sparse.csr_matrix((np.repeat(X.data / 2, 2), np.repeat(X.indices, 2), 2 * X.indptr), shape=X.shape)
    noisy = sparse.csr_matrix((np.r_[X.data, np.inf, np.nan, -3], np.r_[X.indices, 0, 1, 2], np.r_[X.indptr[:-1], X.indptr[-1] + 3]), shape=X.shape)
    assert np.array_equal(chances(twice), q) and np.array_equal(chances(noisy), q)


@pytest.mark.skipif(shutil.which("g++") is None, reason="needs g++")
def test_native_check_under_sanitizers(tmp_path):
    """tests/native/check_cells_asan.cpp: the same regimes and hostile matrices, with every invalid memory access, undefined operation or division by zero fatal, and memory never set filled with a pattern."""
    exe = tmp_path / "check_cells_asan"
    build = subprocess.run(["g++", "-O1", "-g", "-std=c++20", "-fopenmp", "-Wall", "-Wextra", "-Werror", "-fsanitize=address,undefined,float-divide-by-zero", "-fno-sanitize-recover=all", "-fno-omit-frame-pointer",
                            "-ftrivial-auto-var-init=pattern", f"-I{NATIVE}", str(Path(__file__).parent / "native" / "check_cells_asan.cpp"), "-o", str(exe)], capture_output=True, text=True)
    if build.returncode and "sanitize" in build.stderr and "cannot find" in build.stderr:
        pytest.skip("no sanitizer runtime")
    assert build.returncode == 0, build.stderr[-3000:]
    run = subprocess.run([str(exe)], capture_output=True, text=True, env={**os.environ, "OMP_NUM_THREADS": "4", "ASAN_OPTIONS": "detect_leaks=0", "UBSAN_OPTIONS": "halt_on_error=1:print_stacktrace=1"}, timeout=1200)
    assert run.returncode == 0 and "OK" in run.stdout, (run.stdout + run.stderr)[-4000:]


# ------------------------------------------------------------------------------------------------------------------------------------------- 5. what surrounds the caller

def test_error_only_ever_adds_chance():
    """A larger tolerated error raises no barcode's chance less than a smaller one does."""
    bad = 0
    for seed in range(25):
        rng = np.random.default_rng([1501, seed])
        T = tissue(rng, 400, 2, 40, float(rng.uniform(1.2, 12)))
        soup = np.mean(T, axis=0)
        n, d = int(rng.integers(2, 60)), float(np.exp(rng.uniform(np.log(30), np.log(1500))))
        X = sparse.vstack([draw(rng, t, ln(rng, d, 0.25, n)) for t in T] + [draw(rng, soup, rng.poisson(15, 1500))], format="csr")
        p = [chances(X, error=e) for e in (1e-6, 1e-3, 0.01, 0.25)]
        bad += any((b < a).any() for a, b in zip(p, p[1:]))
    assert bad == 0, f"{bad} of 25 libraries"


def test_arguments_are_used_or_refused():
    rng = np.random.default_rng(1502)
    X = draw(rng, rng.dirichlet(np.full(50, 0.5)), rng.poisson(50, 30))
    assert np.array_equal(call_cells_native(X), call_cells_native(X, n_threads=2))                             # the default number of threads works
    for error in (0.0, 1.0, -1.0, float("nan"), float("inf")):
        with pytest.raises(ValueError):
            call_cells_native(X, error=error)
    with pytest.raises(ValueError):
        call_cells_native(X, obs_names=["A"])


@pytest.mark.skipif(shutil.which("g++") is None, reason="needs g++")
def test_three_columns_a_gene_never_wrap_around(tmp_path):
    """The mapper counts certain molecules by gene and splice state, three columns a gene, and the caller's column numbers are 32 bits wide."""
    src = tmp_path / "wide.cpp"
    src.write_text("#include \"vernier_cells.hpp\"\n#include <cstdio>\nint main() {\n    using vernier::cells::sure_columns;\n    if (sure_columns(60000) != 180000 || sure_columns(715827882u) != 2147483646) return 1;\n"
                   "    for (uint32_t n : {715827883u, 1431655765u, 4294967295u}) try { sure_columns(n); return 2; } catch (const std::overflow_error&) {}\n    std::puts(\"OK\");\n}\n")
    subprocess.run(["g++", "-O1", "-std=c++20", "-fopenmp", f"-I{NATIVE}", str(src), "-o", str(tmp_path / "wide")], check=True)
    assert subprocess.run([str(tmp_path / "wide")], capture_output=True, text=True).stdout.strip() == "OK"


def test_smartseq3_barcodes_of_either_kind_of_read(tmp_path):
    """Smart-seq3 wells have reads with a molecular index and internal reads without. The table lists every well with reads of either kind, each has one chance, and a well without a single indexed
    molecule has none to be called by: its chance is 0."""
    from test_audit_regressions import _make_mini_genome
    from vernier import Vernier
    fa, gtf, c1, c2 = _make_mini_genome(tmp_path)
    v = Vernier.from_reference(fa, gtf, n_threads=4)
    rng = np.random.default_rng(1503)
    flip = str.maketrans("ACGT", "TGCA")
    tx = [c1[400:550] + c1[950:1150] + c1[1550:1750], c2[300:500] + c2[900:1150]]

    def well(name, molecules, internal):
        a, b = [], []
        for i in range(molecules + internal):
            t = tx[i % 3 == 0]
            at = int(rng.integers(0, 60)) if i < molecules else int(rng.integers(80, len(t) - 120))
            s, m = t[at:at + 80], t[at + 20:at + 110].translate(flip)[::-1]
            if i < molecules:
                s = "ATTGCGCAATG" + "".join(rng.choice(list("ACGT"), 8)) + "GGG" + s
            for d in range(3 if i < molecules else 1):
                a.append(f"@r{i}_{d}\n{s}\n+\n{'I' * len(s)}\n")
                b.append(f"@r{i}_{d}\n{m}\n+\n{'I' * len(m)}\n")
        f1, f2 = tmp_path / f"{name}_R1.fq", tmp_path / f"{name}_R2.fq"
        f1.write_text("".join(a))
        f2.write_text("".join(b))
        return f1, f2

    wells = [well("internal", 0, 2500), well("both", 60, 500), well("indexed", 80, 0)]
    ad = v.map_and_quantify([[w[0] for w in wells], [w[1] for w in wells]])
    assert ad.uns["vernier_chemistry"]["mode"] == "smartseq3_umi" and ad.n_obs == 3
    p, N = ad.obs["p_cell"].to_numpy(), np.asarray(ad.X.sum(1)).ravel()
    assert p.shape == (3,) and np.isfinite(p).all() and (p >= 0).all() and (p <= 1).all()
    internal = [i for i, o in enumerate(ad.obs_names) if str(o).startswith("internal")][0]
    assert N[internal] == 0 and p[internal] == 0 and ad.layers["internal_reads"][internal].sum() > 500 and (np.delete(N, internal) > 40).all()


# ------------------------------------------------------------------------------------------- 6. what an audit found the caller before this one to do (vernier 0.9.9)

def two_types():
    """2,000 genes whose shares fall as their rank to the power 1.15; each type has 200 of its own eight times higher and those of the other twenty times lower. The soup is half of each."""
    z = 1.0 / np.arange(1, 2001) ** 1.15
    a, b = z.copy(), z.copy()
    a[:200] *= 8.0; a[200:400] *= 0.05
    b[200:400] *= 8.0; b[:200] *= 0.05
    a, b = a / a.sum(), b / b.sum()
    return z / z.sum(), a, b, 0.5 * a + 0.5 * b


def above(high, low):
    """The chance that a barcode of `high` has a greater value than one of `low` (area under the ROC curve)."""
    v = np.sort(low)
    return float((np.searchsorted(v, high, "left") + np.searchsorted(v, high, "right")).mean() / (2 * len(v)))


@pytest.mark.parametrize("ghosts", ["cells", "cells and soup"])
@pytest.mark.parametrize("seed", [11, 22, 33, 44, 55])
def test_barcodes_of_one_molecule_do_not_pass_for_the_empty_droplets(ghosts, seed):
    """More than half of all barcodes are misread ones of one molecule, which are the median barcode and show the RNA of cells. 0.9.9 took them for the soup, called the empty droplets and lost the cells."""
    _, a, b, soup = two_types()
    rng = np.random.default_rng([1601, len(ghosts), seed])
    p = chances(sparse.vstack([draw(rng, a if ghosts == "cells" else 0.5 * a + 0.5 * soup, np.ones(2200)), draw(rng, soup, rng.integers(30, 100, 1200)), draw(rng, a, rng.poisson(1000, 300)), draw(rng, b, rng.poisson(300, 300))], format="csr"))
    ghost, empty, large, small = p[:2200], p[2200:3400], p[3400:3700], p[3700:]
    assert above(np.r_[large, small], empty) >= 0.99 and (empty >= 0.5).mean() <= 0.02 and (ghost >= 0.5).sum() == 0
    assert (large >= 0.5).mean() >= 0.95 and (small >= 0.5).mean() >= 0.95


@pytest.mark.parametrize("seed", [11, 22, 33, 44, 55])
def test_small_cells_beside_large_ones(seed):
    """One barcode in five is empty, half are cells of 2,000 molecules, and the others are cells of 80, three times as much as an empty droplet holds."""
    _, a, b, soup = two_types()
    rng = np.random.default_rng([1602, seed])
    p = chances(sparse.vstack([draw(rng, soup, rng.poisson(25, 400)), draw(rng, a, rng.poisson(2000, 1000)), draw(rng, b, rng.poisson(80, 600))], format="csr"))
    empty, large, small = p[:400], p[400:1400], p[1400:]
    assert above(small, empty) >= 0.95 and (empty >= 0.5).mean() <= 0.05
    assert (small >= 0.5).mean() >= 0.8 and (large >= 0.5).mean() >= 0.99


def scaled(X):
    """The matrix in other units: ten times as much, barcodes brought to one depth and the logarithms of that, and numbers past what 32 bits hold."""
    rows = np.asarray(X.sum(1)).ravel()
    per = lambda total: sparse.csr_matrix(X.multiply((total / np.maximum(rows, 1))[:, None]), dtype=np.float32)
    return {"ten times": X * np.float32(10), "1.1e6 times": X * np.float32(1.1e6), "3e7 times": X * np.float32(3e7), "10,000 a barcode": per(1e4), "logarithms": per(1e4).log1p(), "2.2e9 a barcode": per(2.2e9),
            "1e10 a barcode": per(1e10)}


@pytest.mark.parametrize("seed", range(3))
def test_calls_do_not_depend_on_the_unit_of_the_counts(seed):
    """0.9.9 called nothing at more than 2^31 molecules a barcode (1.1e6 times: cells of 2.2e9), never came back from 1.6e10, and called every barcode of a library without cells that was brought to one
    depth. The 50 barcodes of 200 even features are of one composition: none is called in any unit."""
    z, a, b, soup = two_types()
    rng = np.random.default_rng([1603, seed])
    X = sparse.vstack([draw(rng, soup, rng.poisson(40, 1500)), draw(rng, 0.9 * a + 0.1 * soup, ln(rng, 2000, 0.3, 200)), draw(rng, 0.9 * b + 0.1 * soup, ln(rng, 1000, 0.3, 200))], format="csr")
    calls = chances(X) >= 0.5
    assert calls[:1500].sum() == 0 and calls[1500:].sum() >= 396
    few = sparse.csr_matrix(rng.integers(1, 5, size=(50, 200)).astype(np.float32))
    fifty = sparse.vstack([draw(rng, soup, rng.poisson(40, 1500)), draw(rng, a, rng.poisson(2000, 25)), draw(rng, b, rng.poisson(2000, 25))], format="csr")
    for library, want in ((X, calls), (few, np.zeros(50, bool)), (fifty, np.arange(1550) >= 1500)):
        for unit, Y in scaled(library).items():
            start = time.monotonic()
            assert np.array_equal(chances(Y) >= 0.5, want), unit
            assert time.monotonic() - start < 10, unit


@pytest.mark.parametrize("seed", range(3))
def test_libraries_without_cells_in_any_unit(seed):
    """One composition from 5 to 500 molecules a barcode, as counts and as people transform them, and empty droplets that differ from one another more than chance makes them."""
    z = two_types()[0]
    rng = np.random.default_rng([1604, seed])
    X = draw(rng, z, np.round(np.exp(rng.uniform(np.log(5), np.log(500), 1500))))
    units = {"counts": X, **scaled(X)}
    units["presence"] = sparse.csr_matrix((np.ones_like(X.data), X.indices, X.indptr), shape=X.shape)
    units["uneven soup"] = sparse.csr_matrix(np.stack([rng.multinomial(d, rng.dirichlet(200 * z + 1e-9)) for d in rng.integers(5, 250, 1500)]).astype(np.float32))
    false = {name: int((chances(Y) >= 0.5).sum()) for name, Y in units.items()}
    assert max(false.values()) <= 15, false                                                                    # one in a hundred


# ------------------------------------------------------------------------------------------------------------- 7. added when the caller had passed all of the above

@pytest.mark.parametrize("seed", range(4))
@pytest.mark.parametrize("major, emp_n", [(0.98, 1000), (0.99, 3000), (0.99, 6000)])
def test_a_tissue_that_is_nearly_all_one_type(major, emp_n, seed):
    """98 or 99 cells in a hundred are of one type, and the soup is theirs but for what the few others left. No barcode of that type is told from the soup by itself; what the soup holds of the others tells."""
    rng = np.random.default_rng([1701, int(1000 * major), emp_n, 40, seed])
    T = tissue(rng, 1000, 2, 100, 8.0)
    soup, n = major * T[0] + (1 - major) * T[1], round(600 * major)
    X = sparse.vstack([draw(rng, 0.9 * T[0] + 0.1 * soup, ln(rng, 2000, 0.25, n)), draw(rng, 0.9 * T[1] + 0.1 * soup, ln(rng, 2000, 0.25, 600 - n)), draw(rng, soup, ln(rng, 40, 0.3, emp_n))], format="csr")
    p = chances(X)
    assert (p[:n] >= 0.5).mean() >= 0.99 and (p[n:600] >= 0.5).all() and (p[600:] >= 0.5).sum() == 0, f"{(p[:n] >= 0.5).sum()}/{n}, {(p[n:600] >= 0.5).sum()}/{600 - n}, empties {(p[600:] >= 0.5).sum()}"
    rows, genes = rng.permutation(X.shape[0]), rng.permutation(X.shape[1])
    Y = X[:, genes].tocsr()
    Y.sort_indices()
    assert np.array_equal(chances(X[rows]), p[rows]) and np.array_equal(chances(Y), p) and np.array_equal(chances(X, n_threads=1), p)


def test_one_odd_barcode_makes_no_cells_of_droplets_of_soup():
    """Fourteen large droplets of soup, and one barcode of a composition that no other has and that may be sorted among them: what tells it from the soup is not told of the droplets."""
    for seed in range(8):
        rng = np.random.default_rng([1702, seed])
        T = tissue(rng, 1000, 3)
        soup = 0.5 * (T[0] + T[1])
        a, b, _, deep, e = called(*(draw(rng, 0.9 * t + 0.1 * soup, ln(rng, 4000, 0.2, 100)) for t in T[:2]), draw(rng, T[2], np.array([2800])), draw(rng, soup, ln(rng, 2000, 0.15, 14)), draw(rng, soup, ln(rng, 70, 0.22, 400)))
        assert a + b >= 198 and deep == 0 and e == 0, f"seed {seed}: cells {a + b}/200, deep soup {deep}/14, empties {e}/400"


@pytest.mark.parametrize("seed", range(4))
def test_cells_of_a_shallow_library(seed):
    """Two hundred molecules a cell over droplets of one or two, as when a library is only sampled: no single cell shows its type beyond any doubt, but two thousand do."""
    rng = np.random.default_rng([1703, seed])
    T = tissue(rng, 1000, 5, 100, 2.5)
    soup = np.mean(T, axis=0)
    *cells, e = called(*(draw(rng, 0.95 * t + 0.05 * soup, ln(rng, 200, 0.35, 400)) for t in T), draw(rng, soup, rng.poisson(1.5, 40000)))
    assert sum(cells) >= 1980 and e == 0, f"cells {cells} of 400 each, empties {e}/40000"


@pytest.mark.parametrize("depth", [150, 300])
@pytest.mark.parametrize("seed", range(3))
def test_cells_of_one_type_in_a_shallow_library(seed, depth):
    """The soup is three quarters of the cells' own RNA: one shallow cell cannot be told from it, but two thousand show that their composition is another."""
    rng = np.random.default_rng([1704, seed])
    T = tissue(rng, 1000, 2, 100, 4.0)
    soup = 0.75 * T[0] + 0.25 * T[1]
    cells, e = called(draw(rng, 0.95 * T[0] + 0.05 * soup, ln(rng, depth, 0.35, 2000)), draw(rng, soup, rng.poisson(1.5, 40000)))
    assert cells >= 1980 and e == 0, f"cells {cells}/2000, empties {e}/40000"


@pytest.mark.parametrize("small, large, share", [(1.5, 150, 0.05), (5, 150, 0.1), (40, 300, 0.1), (40, 1500, 0.05)])
@pytest.mark.parametrize("seed", range(2))
def test_larger_droplets_whose_soup_drifts_are_not_cells(seed, small, large, share):
    """No cells: two sizes of empty droplets, and the larger ones hold one of three types a little more often than the smaller ones do."""
    rng = np.random.default_rng([1705, seed])
    T = tissue(rng, 1000, 3, 100, 6.0)
    soup = np.mean(T, axis=0)
    a, b = called(draw(rng, soup, ln(rng, small, 0.3, 40000)), draw(rng, (1 - share) * soup + share * T[0], ln(rng, large, 0.3, 3000)))
    assert a == 0 and b == 0, f"droplets of {small}: {a}/40000, of {large}: {b}/3000"


@pytest.mark.parametrize("cells", [False, True])
@pytest.mark.parametrize("seed", range(2))
def test_the_depths_of_a_real_library_in_any_unit(seed, cells):
    """Barcodes of one molecule to twenty thousand. Logarithms, and which features are seen at all, bend the composition of the deep ones: all were called, were they cells or droplets of the same soup as the others."""
    rng = np.random.default_rng([1706, seed])
    T = tissue(rng, 2000, 3, 200, 8.0)
    soup = np.mean(T, axis=0)
    X = sparse.vstack([draw(rng, soup, 1 + rng.poisson(0.2, 20000)), draw(rng, soup, ln(rng, 40, 0.3, 3000)), *(draw(rng, 0.95 * t + 0.05 * soup if cells else soup, ln(rng, 5000, 0.5, 200)) for t in T)], format="csr")
    seen = sparse.csr_matrix((np.ones_like(X.data), X.indices, X.indptr), shape=X.shape)
    for unit, Y in {"counts": X, **scaled(X), "seen": seen, "seen, 10,000 a barcode": scaled(seen)["10,000 a barcode"]}.items():
        calls = chances(Y) >= 0.5
        assert calls[:23000].sum() == 0 and (calls[23000:].sum() >= 594 if cells else calls[23000:].sum() == 0), f"{unit}: soup {calls[:23000].sum()}, deep {calls[23000:].sum()}/600"


@pytest.mark.parametrize("seed", range(2))
def test_traces_of_molecules_change_nothing(seed):
    """Where molecules are shared among genes by EM, a billionth of one is left here and there, and some genes have nothing else. Such traces are no molecules; once the evidence they gave was not a number."""
    rng = np.random.default_rng([1707, seed])
    T = tissue(rng)
    soup = np.mean(T, axis=0)
    X = sparse.vstack([draw(rng, soup, 1 + rng.poisson(0.2, 5000)), draw(rng, soup, ln(rng, 40, 0.3, 1500)), *(draw(rng, 0.9 * t + 0.1 * soup, ln(rng, 1500, 0.4, 100)) for t in T)], format="csr")
    X = sparse.hstack([X, sparse.csr_matrix((X.shape[0], 200), dtype=np.float32)], format="csr")
    traces = sparse.random(*X.shape, density=0.02, random_state=np.random.RandomState(seed), format="csr", dtype=np.float32)
    traces.data = (10.0 ** -rng.uniform(8, 14, traces.nnz)).astype(np.float32)
    p = chances(X)
    assert (p[6500:] >= 0.5).sum() >= 297 and (p[:6500] >= 0.5).sum() == 0
    assert np.array_equal(chances((X + traces).tocsr()), p)


@pytest.mark.parametrize("depth, kept", [(100, 0.85), (250, 0.95)])
@pytest.mark.parametrize("seed", range(3))
def test_a_library_of_few_molecules_keeps_its_cells(seed, depth, kept):
    """Cells of 100 or 250 molecules over droplets of soup of two, with debris of every size between. A usual library has ten to fifty times as much of each: the size at which debris and cells are equally
    likely goes with the depth. With that size fixed at 1,000 molecules nearly all of these cells were lost."""
    rng = np.random.default_rng([1709, seed])
    T = tissue(rng, 1000, 3, 100, 8.0)
    soup = np.mean(T, axis=0)
    sizes = np.round(np.exp(rng.uniform(np.log(6), np.log(depth), 1500)))
    parts = [draw(rng, soup, rng.poisson(2, 20000)), *(draw(rng, 0.95 * t + 0.05 * soup, sizes[k::3]) for k, t in enumerate(T)), *(draw(rng, 0.95 * t + 0.05 * soup, ln(rng, depth, 0.45, 300)) for t in T)]
    calls = called(*parts)
    assert sum(calls[4:]) >= kept * 900 and calls[0] == 0 and sum(calls[1:4]) <= 0.4 * 1500, f"cells {sum(calls[4:])}/900, empties {calls[0]}/20000, debris {sum(calls[1:4])}/1500"


def test_zero_gene_padding_bit_exact():
    """Appending arbitrary all-zero genes [X, 0...0] must leave call_cells bit-for-bit identical."""
    import numpy as np
    from scipy import sparse
    from vernier._native_bridge import call_cells_dm_gtest_native
    rng = np.random.default_rng(914)
    G = 80
    soup = rng.dirichlet(np.ones(G) * 0.6)
    cell_p = rng.dirichlet(np.ones(G) * 0.3)
    rows = []
    for _ in range(80):
        rows.append(rng.multinomial(rng.integers(250, 900), cell_p))
    for _ in range(420):
        rows.append(rng.multinomial(rng.integers(5, 35), soup))
    X = sparse.csr_matrix(np.vstack(rows).astype(np.float64))
    X_pad = sparse.hstack([X, sparse.csr_matrix((X.shape[0], 200), dtype=np.float64)], format="csr")
    r1 = call_cells_dm_gtest_native(X)
    r2 = call_cells_dm_gtest_native(X_pad)
    assert np.array_equal(r1, r2)
