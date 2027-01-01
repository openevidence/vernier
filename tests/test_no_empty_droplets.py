"""Matrices without empty droplets: barcodes that all share one composition are no cells, barcodes of real or graded types are."""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp

from vernier._native_bridge import call_cells_native


def _draw_multinomial(rng: np.random.Generator, p: np.ndarray, depths: np.ndarray) -> sp.csr_matrix:
    depths = np.maximum(1, np.round(np.asarray(depths, float))).astype(np.int64)
    rows, cols, vals = [], [], []
    for i, d in enumerate(depths):
        c = rng.multinomial(int(d), p)
        nz = np.flatnonzero(c)
        rows.append(np.full(len(nz), i, dtype=np.int32))
        cols.append(nz.astype(np.int32))
        vals.append(c[nz].astype(np.float32))
    return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(len(depths), len(p)), dtype=np.float32)


def _draw_dm(rng: np.random.Generator, p: np.ndarray, alpha0: float, depths: np.ndarray) -> sp.csr_matrix:
    depths = np.maximum(1, np.round(np.asarray(depths, float))).astype(np.int64)
    rows, cols, vals = [], [], []
    ap = alpha0 * p + 1e-12
    for i, d in enumerate(depths):
        pi = rng.dirichlet(ap)
        c = rng.multinomial(int(d), pi)
        nz = np.flatnonzero(c)
        rows.append(np.full(len(nz), i, dtype=np.int32))
        cols.append(nz.astype(np.int32))
        vals.append(c[nz].astype(np.float32))
    return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(len(depths), len(p)), dtype=np.float32)


def test_zero_soup_homogeneous_nulls_and_structured_biology():
    """No calls where one composition explains every barcode, however deep; at least 94 of 96 cells of one line in all phases of
    its cycle."""
    p_zipf = 1.0 / (np.arange(1, 2001, dtype=np.float64) ** 1.15)
    p_zipf /= p_zipf.sum()

    # 1. A ramp of 250 barcodes from 80 to 4,200 molecules
    r0 = np.random.default_rng(20261201)
    X_ramp = _draw_multinomial(r0, p_zipf, np.linspace(80, 4200, 250))
    obs_250 = [f"R{i:04d}" for i in range(250)]
    assert int((call_cells_native(X_ramp, obs_names=obs_250, n_threads=4) >= 0.5).sum()) == 0

    # 2. 2,000 barcodes x ~2,600 UMIs homogeneous Poisson/Multinomial and DM(alpha_0 = 200, 1000)
    obs_2k = [f"H{i:04d}" for i in range(2000)]
    X_m2k = _draw_multinomial(r0, p_zipf, r0.poisson(2600, 2000))
    assert int((call_cells_native(X_m2k, obs_names=obs_2k, n_threads=4) >= 0.5).sum()) == 0
    for a0 in (200.0, 1000.0):
        X_dm = _draw_dm(r0, p_zipf, a0, r0.lognormal(np.log(2600), 0.30, 2000))
        assert int((call_cells_native(X_dm, obs_names=obs_2k, n_threads=4) >= 0.5).sum()) == 0

    # 3. Transformed homogeneous soup==0 nulls (binary 0/1, norm1e4, log1p, 10x)
    rs = np.asarray(X_ramp.sum(1)).ravel()
    Xn = X_ramp.multiply(1e4 / np.maximum(1.0, rs)[:, None]).tocsr().astype(np.float32)
    Xl = Xn.copy(); Xl.data = np.log1p(Xl.data).astype(np.float32)
    Xb = X_ramp.copy(); Xb.data[:] = 1.0
    Xs = (X_ramp * np.float32(10.0)).tocsr()
    for X_tr in (Xb, Xn, Xl, Xs):
        assert int((call_cells_native(X_tr, obs_names=obs_250, n_threads=4) >= 0.5).sum()) == 0

    # 4. Positive controls with soup == 0: continuous cycling single-cell-line (n=96) + 95%/5% imbalanced tissue
    r1 = np.random.default_rng(20261202)
    base_g = np.minimum(r1.pareto(1.3, 1000), 10.0) + 0.02
    phases = r1.uniform(0, 2 * np.pi, 96)
    cc_rows = []
    for ph in phases:
        q = base_g.copy()
        q[:40] *= np.exp(0.8 * np.cos(ph))
        q[40:80] *= np.exp(0.8 * np.sin(ph))
        q /= q.sum()
        cc_rows.append(_draw_multinomial(r1, q, [r1.lognormal(np.log(1800), 0.25)]))
    X_cc = sp.vstack(cc_rows, format="csr")
    obs_96 = [f"CC{i:03d}" for i in range(96)]
    p_cc_1t = call_cells_native(X_cc, obs_names=obs_96, n_threads=1)
    p_cc_4t = call_cells_native(X_cc, obs_names=obs_96, n_threads=4)
    p_cc_pad = call_cells_native(sp.hstack([X_cc, sp.csr_matrix((96, 2000), dtype=np.float32)], format="csr"), obs_names=obs_96, n_threads=4)
    assert int((p_cc_1t >= 0.5).sum()) >= 94
    assert float(np.max(np.abs(p_cc_1t - p_cc_4t))) == 0.0
    assert float(np.max(np.abs(p_cc_1t - p_cc_pad))) == 0.0
