"""Deterministic content-hashed provenance for reactive downstream chaining (TD-269)."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any, Sequence

import numpy as np
import scipy.sparse as sp

PROVENANCE_SCHEMA_VERSION = "1"
_FINGERPRINT_CHUNK_BYTES = 65536


def _normalize_json(obj: Any) -> Any:
    """Recursively convert NumPy arrays/scalars and tuples into plain JSON-serializable Python types."""
    if isinstance(obj, np.ndarray):
        return [_normalize_json(x) for x in obj.tolist()]
    if isinstance(obj, np.generic):
        return obj.item()
    if isinstance(obj, (list, tuple)):
        return [_normalize_json(x) for x in obj]
    if isinstance(obj, dict):
        return {str(k): _normalize_json(v) for k, v in obj.items()}
    return obj


def fingerprint_file(path: str | Path) -> dict[str, Any]:
    """Path-invariant fast content fingerprint: exact byte size + head/tail 64 KiB SHA-256."""
    p = Path(path)
    st = p.stat()
    sz = int(st.st_size)
    with p.open("rb") as f:
        head = f.read(_FINGERPRINT_CHUNK_BYTES)
        if sz > _FINGERPRINT_CHUNK_BYTES:
            f.seek(max(0, sz - _FINGERPRINT_CHUNK_BYTES))
            tail = f.read(_FINGERPRINT_CHUNK_BYTES)
        else:
            tail = head
    return {
        "size_bytes": sz,
        "head_sha256": hashlib.sha256(head).hexdigest(),
        "tail_sha256": hashlib.sha256(tail).hexdigest(),
    }


def fingerprint_files(paths: Sequence[str | Path], *, sort: bool = False) -> list[dict[str, Any]]:
    """Return path-invariant content fingerprints for a sequence of existing input files."""
    out: list[dict[str, Any]] = []
    for p in paths:
        pp = Path(p)
        if pp.is_file():
            out.append(fingerprint_file(pp))
    if sort:
        out.sort(key=lambda d: (d["size_bytes"], d["head_sha256"], d["tail_sha256"]))
    return out


def hash_index_sources(index_path: str | Path | None = None, fasta_path: str | Path | None = None, gtf_path: str | Path | None = None) -> str:
    """Fast deterministic SHA-256 fingerprint of a VERNIER index or reference FASTA+GTF pair."""
    payload: dict[str, Any] = {}
    if index_path is not None and Path(index_path).is_file():
        payload["index"] = fingerprint_file(index_path)
    else:
        if fasta_path is not None and Path(fasta_path).is_file():
            payload["fasta"] = fingerprint_file(fasta_path)
        if gtf_path is not None and Path(gtf_path).is_file():
            payload["gtf"] = fingerprint_file(gtf_path)
    raw = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(raw).hexdigest()


def hash_chemistry_spec(chem_dict: dict[str, Any] | None) -> str:
    """Canonical SHA-256 over normalized structural chemistry/layout fields (HDF5- and shard-invariant)."""
    if not isinstance(chem_dict, dict):
        return hashlib.sha256(b"{}").hexdigest()
    norm = _normalize_json(chem_dict)
    raw_cb_spans = norm.get("cb_spans") or []
    cb_spans = [[int(s[0]), int(s[1])] for s in raw_cb_spans]
    raw_umi = norm.get("umi_span")
    umi_span = [int(raw_umi[0]), int(raw_umi[1])] if isinstance(raw_umi, (list, tuple)) and len(raw_umi) == 2 else None
    cb_len = sum(b - a for a, b in cb_spans) if cb_spans else int(norm.get("cb_len") or 0)
    umi_len = (umi_span[1] - umi_span[0]) if umi_span is not None else int(norm.get("umi_len") or 0)
    _strand_canon = {
        None: "auto", "": "auto", "auto": "auto", 99: "auto", "99": "auto",
        "forward": "forward", 1: "forward", "1": "forward",
        "reverse": "reverse", -1: "reverse", "-1": "reverse",
        "unstranded": "unstranded", 0: "unstranded", "0": "unstranded",
    }
    raw_st = norm.get("strand")
    raw_ps = norm.get("protocol_strand")
    canon = {
        "mode": norm.get("mode"),
        "cb_stream": norm.get("cb_stream"),
        "cdna_stream": norm.get("cdna_stream"),
        "cb_spans": cb_spans,
        "umi_span": umi_span,
        "cb_len": cb_len,
        "umi_len": umi_len,
        "anchor_seq": str(norm.get("anchor_seq") or ""),
        "anchor_spec": str(norm.get("anchor_spec") or ""),
        "anchor_relative": bool(norm.get("anchor_relative", False)),
        "concatemer": int(norm.get("concatemer", 1)),
        "strand": _strand_canon.get(raw_st, str(raw_st)),
        "protocol_strand": _strand_canon.get(raw_ps, str(raw_ps)),
        "segments": str(norm.get("segments") or ""),
    }
    raw = json.dumps(canon, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(raw).hexdigest()


def hash_anndata_counts(adata: Any) -> str:
    """Order- and representation-invariant canonical SHA-256 over sorted names and float32 CSR."""
    obs = np.asarray(adata.obs_names, dtype=str)
    var = np.asarray(adata.var_names, dtype=str)
    row_ord = np.argsort(obs, kind="mergesort")
    col_ord = np.argsort(var, kind="mergesort")
    X = adata.X
    X_csr = X.tocsr() if sp.issparse(X) else sp.csr_matrix(X)
    need_perm = not (np.array_equal(row_ord, np.arange(len(obs))) and np.array_equal(col_ord, np.arange(len(var))))
    if need_perm:
        X_csr = X_csr[row_ord][:, col_ord].tocsr()
    if need_perm or not X_csr.has_canonical_format or X_csr.dtype != np.float32 or (X_csr.nnz and np.any(X_csr.data == 0)):
        if X_csr is X:
            X_csr = X_csr.copy()
        if not X_csr.has_canonical_format:
            X_csr.sum_duplicates()
        if X_csr.dtype != np.float32:
            X_csr = X_csr.astype(np.float32, copy=True)
        if X_csr.nnz and np.any(X_csr.data == 0):
            X_csr.eliminate_zeros()

    h = hashlib.sha256()
    h.update(f"shape:{X_csr.shape[0]}x{X_csr.shape[1]}\n".encode("utf-8"))
    if len(obs):
        h.update(("\x00".join(obs[row_ord].tolist()) + "\x00").encode("utf-8"))
    h.update(b"\x01")
    if len(var):
        h.update(("\x00".join(var[col_ord].tolist()) + "\x00").encode("utf-8"))
    h.update(b"\x02")
    h.update(np.ascontiguousarray(X_csr.indptr, dtype="<i8").tobytes())
    h.update(np.ascontiguousarray(X_csr.indices, dtype="<i4").tobytes())
    h.update(np.ascontiguousarray(X_csr.data, dtype="<f4").tobytes())
    return h.hexdigest()


def build_provenance(
    adata: Any,
    *,
    vernier_version: str,
    index_sha256: str,
    chem_dict: dict[str, Any] | None,
    input_paths: Sequence[str | Path] = (),
    sort_inputs: bool = False,
) -> dict[str, str]:
    """Assemble an HDF5-safe deterministic provenance dictionary for AnnData.uns['vernier_provenance']."""
    chem_sha = hash_chemistry_spec(chem_dict)
    fastqs_fp = fingerprint_files(input_paths, sort=sort_inputs)
    fastqs_json = json.dumps(fastqs_fp, sort_keys=True, separators=(",", ":"))
    counts_sha = hash_anndata_counts(adata)
    prov = {
        "schema_version": PROVENANCE_SCHEMA_VERSION,
        "vernier_version": str(vernier_version),
        "index_sha256": str(index_sha256),
        "chemistry_spec_sha256": chem_sha,
        "input_fastqs_fingerprint": fastqs_json,
        "counts_sha256": counts_sha,
    }
    merkle_raw = json.dumps(prov, sort_keys=True, separators=(",", ":")).encode("utf-8")
    prov["provenance_sha256"] = hashlib.sha256(merkle_raw).hexdigest()
    return prov
