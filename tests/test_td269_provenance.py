import json
import random
import shutil
import time
from pathlib import Path
import anndata as ad
import numpy as np
import scipy.sparse as sp
from vernier.chemistry import ChemistrySpec
from vernier.pipeline import Vernier
from vernier.provenance import hash_anndata_counts


def _make_toy_ref_and_reads(tmp_path: Path):
    rng = random.Random(26901)
    seqs = ["".join(rng.choice("ACGT") for _ in range(400)) for _ in range(10)]
    fa, gtf = tmp_path / "toy.fa", tmp_path / "toy.gtf"
    with open(fa, "w") as f, open(gtf, "w") as g:
        for i, s in enumerate(seqs):
            f.write(f">chr{i+1}\n{s}\n")
            g.write(f'chr{i+1}\tsim\texon\t1\t400\t.\t+\t.\tgene_id "G{i}"; gene_name "G{i}"; transcript_id "T{i}";\n')
    cbs = ["".join(rng.choice("ACGT") for _ in range(16)) for _ in range(25)]
    r1, r2 = tmp_path / "r1.fq", tmp_path / "r2.fq"
    with open(r1, "w") as o1, open(r2, "w") as o2:
        for k in range(2000):
            cb = cbs[k % len(cbs)]
            umi = "".join(rng.choice("ACGT") for _ in range(10))
            cdna = seqs[k % len(seqs)][40:120]
            o1.write(f"@r{k}\n{cb}{umi}\n+\n{'I'*26}\n")
            o2.write(f"@r{k}\n{cdna}\n+\n{'I'*80}\n")
    return fa, gtf, r1, r2


def test_td269_provenance_deterministic_thread_and_path_invariant_and_hdf5_roundtrip(tmp_path):
    fa, gtf, r1, r2 = _make_toy_ref_and_reads(tmp_path)
    spec = ChemistrySpec(mode="standard_droplet", cb_stream=0, cdna_stream=1, cb_spans=[(0, 16)], umi_span=(16, 26))

    v1 = Vernier.from_reference(fa, gtf, n_threads=1)
    v4 = Vernier.from_reference(fa, gtf, n_threads=4)
    a1 = v1.map_and_quantify([r1, r2], chemistry=spec, protocol_strand="forward")
    a4 = v4.map_and_quantify([r1, r2], chemistry=spec, protocol_strand="forward")

    p1 = a1.uns["vernier_provenance"]
    p4 = a4.uns["vernier_provenance"]
    required = {
        "schema_version", "vernier_version", "index_sha256",
        "chemistry_spec_sha256", "input_fastqs_fingerprint",
        "counts_sha256", "provenance_sha256",
    }
    assert set(p1.keys()) == required
    assert p1 == p4, (p1, p4)
    assert len(json.loads(p1["input_fastqs_fingerprint"])) == 2

    # Path-rename invariance: copying FASTQs to a different folder/name produces IDENTICAL provenance!
    alt = tmp_path / "moved_dir"; alt.mkdir()
    r1m, r2m = alt / "renamed_R1.fastq", alt / "renamed_R2.fastq"
    shutil.copy2(r1, r1m); shutil.copy2(r2, r2m)
    am = v4.map_and_quantify([r1m, r2m], chemistry=spec, protocol_strand="forward")
    assert am.uns["vernier_provenance"] == p1

    # HDF5 write_h5ad / read_h5ad round-trip preserves exact provenance dict!
    h5 = tmp_path / "out.h5ad"
    a1.write_h5ad(h5)
    ar = ad.read_h5ad(h5)
    assert dict(ar.uns["vernier_provenance"]) == p1

    # Sensitivity: changing 1 count changes counts_sha256; permuting obs/var order keeps counts_sha256 IDENTICAL!
    a_perm = a1[a1.obs_names[::-1], a1.var_names[::-1]].copy()
    assert hash_anndata_counts(a_perm) == p1["counts_sha256"]
    a_mut = a1.copy()
    X_mut = a_mut.X.tocsr().copy()
    X_mut.data[0] += np.float32(1.0)
    a_mut.X = X_mut
    assert hash_anndata_counts(a_mut) != p1["counts_sha256"]

    # Zero-overhead verification (< 50 ms on 25x10 matrix)!
    t0 = time.monotonic()
    _ = hash_anndata_counts(a1)
    assert (time.monotonic() - t0) < 0.05


def test_td269_provenance_single_end_no_unbound_local(tmp_path):
    """Single-end FASTQ inputs must populate vernier_provenance without UnboundLocalError."""
    fa, gtf, _, r2 = _make_toy_ref_and_reads(tmp_path)
    v = Vernier.from_reference(fa, gtf, n_threads=2)
    a = v.map_and_quantify([r2], allow_unbarcoded=True, protocol_strand="forward")
    p = a.uns["vernier_provenance"]
    assert len(p["provenance_sha256"]) == 64 and len(json.loads(p["input_fastqs_fingerprint"])) == 1


def test_td269_r2_merge_shards_order_invariant_and_chem_parity_with_direct(tmp_path):
    """Blocker 1: merge_shards([sh1, sh2]) == merge_shards([sh2, sh1]) and matches direct chemistry_spec_sha256."""
    fa, gtf, r1, r2 = _make_toy_ref_and_reads(tmp_path)
    # Split FASTQs into 2 lanes cleanly
    r1_lines = r1.read_text().splitlines(keepends=True)
    r2_lines = r2.read_text().splitlines(keepends=True)
    mid = (len(r1_lines) // 8) * 4
    r1a, r1b = tmp_path / "l1_r1.fq", tmp_path / "l2_r1.fq"
    r2a, r2b = tmp_path / "l1_r2.fq", tmp_path / "l2_r2.fq"
    r1a.write_text("".join(r1_lines[:mid])); r1b.write_text("".join(r1_lines[mid:]))
    r2a.write_text("".join(r2_lines[:mid])); r2b.write_text("".join(r2_lines[mid:]))

    spec = ChemistrySpec(mode="standard_droplet", cb_stream=0, cdna_stream=1, cb_spans=[(0, 16)], umi_span=(16, 26))
    v = Vernier.from_reference(fa, gtf, n_threads=2)
    a_dir = v.map_and_quantify(([r1a, r1b], [r2a, r2b]), chemistry=spec, protocol_strand="forward")
    sh1, sh2 = tmp_path / "lane1.vsh", tmp_path / "lane2.vsh"
    v.map_and_quantify([r1a, r2a], chemistry=spec, protocol_strand="forward", emit_shards=sh1)
    v.map_and_quantify([r1b, r2b], chemistry=spec, protocol_strand="forward", emit_shards=sh2)
    a_m12 = v.merge_shards([sh1, sh2])
    a_m21 = v.merge_shards([sh2, sh1])

    p_dir = a_dir.uns["vernier_provenance"]
    p_12 = a_m12.uns["vernier_provenance"]
    p_21 = a_m21.uns["vernier_provenance"]
    assert p_12["input_fastqs_fingerprint"] == p_21["input_fastqs_fingerprint"]
    assert p_12["provenance_sha256"] == p_21["provenance_sha256"]
    assert p_12["chemistry_spec_sha256"] == p_dir["chemistry_spec_sha256"]
    assert p_12["counts_sha256"] == p_dir["counts_sha256"]
    assert p_12["index_sha256"] == p_dir["index_sha256"]

    # Explicit protocol_strand override must change chemistry_spec_sha256 cleanly
    a_rev = v.map_and_quantify(([r1a, r1b], [r2a, r2b]), chemistry=spec, protocol_strand="reverse")
    assert a_rev.uns["vernier_provenance"]["chemistry_spec_sha256"] != p_dir["chemistry_spec_sha256"]


def test_td269_r2_hash_chemistry_spec_after_h5ad_roundtrip_numpy_types(tmp_path):
    """Blocker 2: hash_chemistry_spec(anndata.read_h5ad(h5).uns['vernier_chemistry']) handles NumPy arrays/scalars."""
    from vernier.provenance import hash_chemistry_spec
    fa, gtf, r1, r2 = _make_toy_ref_and_reads(tmp_path)
    spec = ChemistrySpec(mode="standard_droplet", cb_stream=0, cdna_stream=1, cb_spans=[(0, 16)], umi_span=(16, 26))
    v = Vernier.from_reference(fa, gtf, n_threads=2)
    a = v.map_and_quantify([r1, r2], chemistry=spec, protocol_strand="forward")
    h5 = tmp_path / "rt_chem.h5ad"
    a.write_h5ad(h5)
    ar = ad.read_h5ad(h5)
    assert hash_chemistry_spec(ar.uns["vernier_chemistry"]) == a.uns["vernier_provenance"]["chemistry_spec_sha256"]


def test_td269_r2_duplicate_csr_indices_and_float64_subnormal_underflow_without_mutation():
    """Blocker 3: duplicate CSR entries & float64 subnormal underflow must match canonical float32 CSR without mutating adata.X."""
    from vernier.provenance import hash_anndata_counts
    # Canonical float32 CSR: row 0 -> col 1 = 3.0; row 1 -> col 0 = 2.0
    X_can = sp.csr_matrix(([3.0, 2.0], [1, 0], [0, 1, 2]), shape=(2, 3), dtype=np.float32)
    a_can = ad.AnnData(X=X_can, obs={"_i": ["c0", "c1"]}, var={"_i": ["g0", "g1", "g2"]})
    a_can.obs_names = ["c0", "c1"]; a_can.var_names = ["g0", "g1", "g2"]
    h_can = hash_anndata_counts(a_can)

    # Duplicate CSR indices ([1.5, 1.5] at col 1 summing to 3.0) on BOTH sorted & unsorted names
    X_dup = sp.csr_matrix((np.array([1.5, 1.5, 2.0], dtype=np.float32), np.array([1, 1, 0], dtype=np.int32), np.array([0, 2, 3], dtype=np.int32)), shape=(2, 3))
    assert not X_dup.has_canonical_format
    nnz_before = int(X_dup.nnz)
    a_dup_s = ad.AnnData(X=X_dup)
    a_dup_s.obs_names = ["c0", "c1"]; a_dup_s.var_names = ["g0", "g1", "g2"]
    assert hash_anndata_counts(a_dup_s) == h_can
    assert int(a_dup_s.X.nnz) == nnz_before  # zero in-place mutation!

    a_dup_u = ad.AnnData(X=X_dup[:, [2, 1, 0]].tocsr())
    X_dup_u = sp.csr_matrix((np.array([2.0, 1.5, 1.5], dtype=np.float32), np.array([2, 1, 1], dtype=np.int32), np.array([0, 1, 3], dtype=np.int32)), shape=(2, 3))
    a_dup_u = ad.AnnData(X=X_dup_u)
    a_dup_u.obs_names = ["c1", "c0"]; a_dup_u.var_names = ["g2", "g1", "g0"]
    assert hash_anndata_counts(a_dup_u) == h_can

    # float64 subnormal (-1e-46 underflows to -0.0 in float32) must match canonical zero-free float32 CSR!
    X_sub = sp.csr_matrix((np.array([-1e-46, 3.0, 2.0], dtype=np.float64), np.array([0, 1, 0], dtype=np.int32), np.array([0, 2, 3], dtype=np.int32)), shape=(2, 3))
    a_sub = ad.AnnData(X=X_sub)
    a_sub.obs_names = ["c0", "c1"]; a_sub.var_names = ["g0", "g1", "g2"]
    assert hash_anndata_counts(a_sub) == h_can
    assert int(a_sub.X.nnz) == 3  # zero in-place mutation!

    # Dense, CSC, COO, and empty (0, 3) / (3, 0) canonical consistency
    from types import SimpleNamespace
    for X_alt in (X_can.toarray(), X_can.tocsc()):
        a_alt = ad.AnnData(X=X_alt)
        a_alt.obs_names = ["c0", "c1"]; a_alt.var_names = ["g0", "g1", "g2"]
        assert hash_anndata_counts(a_alt) == h_can
    assert hash_anndata_counts(SimpleNamespace(X=X_can.tocoo(), obs_names=["c0", "c1"], var_names=["g0", "g1", "g2"])) == h_can
    a_e1 = ad.AnnData(X=sp.csr_matrix((0, 2), dtype=np.float32)); a_e1.var_names = ["g1", "g0"]
    a_e2 = ad.AnnData(X=sp.csr_matrix((0, 2), dtype=np.float32)); a_e2.var_names = ["g0", "g1"]
    assert hash_anndata_counts(a_e1) == hash_anndata_counts(a_e2)


def test_td269_r3_protocol_strand_zero_and_empty_umi_span() -> None:
    """Blocker 2 R3: protocol_strand=0 must map to 'unstranded' (distinct from 'auto'/99/None) and umi_span=[] must not crash."""
    from vernier.provenance import hash_chemistry_spec
    base = {"mode": "standard_droplet", "cb_stream": 0, "cdna_stream": 1, "cb_spans": [[0, 16]], "umi_span": [16, 28]}
    h_auto_str = hash_chemistry_spec({**base, "protocol_strand": "auto"})
    h_auto_99 = hash_chemistry_spec({**base, "protocol_strand": 99})
    h_auto_none = hash_chemistry_spec({**base, "protocol_strand": None})
    h_unstr_str = hash_chemistry_spec({**base, "protocol_strand": "unstranded"})
    h_unstr_0 = hash_chemistry_spec({**base, "protocol_strand": 0})
    h_fwd_str = hash_chemistry_spec({**base, "protocol_strand": "forward"})
    h_fwd_1 = hash_chemistry_spec({**base, "protocol_strand": 1})
    h_rev_str = hash_chemistry_spec({**base, "protocol_strand": "reverse"})
    h_rev_m1 = hash_chemistry_spec({**base, "protocol_strand": -1})
    assert h_auto_str == h_auto_99 == h_auto_none
    assert h_unstr_str == h_unstr_0
    assert h_unstr_0 != h_auto_str
    assert h_fwd_str == h_fwd_1 and h_rev_str == h_rev_m1
    assert len({h_auto_str, h_unstr_str, h_fwd_str, h_rev_str}) == 4
    assert hash_chemistry_spec({**base, "umi_span": []}) == hash_chemistry_spec({**base, "umi_span": None})
