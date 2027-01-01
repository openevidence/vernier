"""Thin ABI-independent ctypes bridge to VERNIER's native C++20/OpenMP library."""
from __future__ import annotations

import ctypes
import hashlib
import json
import os
import platform
import shutil
import subprocess
import tempfile
import threading
from pathlib import Path
from typing import Sequence
import numpy as np


def _find_or_compile_lib() -> Path:
    pkg_dir = Path(__file__).resolve().parent
    ext = ".dylib" if platform.system() == "Darwin" else ".so"
    for candidate in (pkg_dir / "_native" / f"libvernier{ext}", pkg_dir / f"libvernier{ext}"):
        if candidate.exists():
            return candidate
    if os.environ.get("VERNIER_REQUIRE_NATIVE") == "1":
        raise RuntimeError(
            f"VERNIER_REQUIRE_NATIVE=1 set, but precompiled native library was not found in {pkg_dir / '_native'}"
        )
    bundled = pkg_dir / "_native" / f"libvernier{ext}"
    src_cpp = pkg_dir / "_native" / "vernier_capi.cpp"
    if not src_cpp.exists():
        raise RuntimeError(f"VERNIER native library missing at {bundled} and source missing at {src_cpp}")
    sources = [src_cpp, *sorted((pkg_dir / "_native").glob("*.hpp"))]
    h = hashlib.sha256(b"".join(p.read_bytes() for p in sources)).hexdigest()[:16]

    cache_base = Path(os.environ.get("VERNIER_CACHE_DIR", Path.home() / ".cache" / "vernier"))
    try:
        cache_base.mkdir(parents=True, exist_ok=True)
    except OSError:
        cache_base = Path(tempfile.gettempdir()) / "vernier_cache"
        cache_base.mkdir(parents=True, exist_ok=True)
    arch = platform.machine() or "unknown"
    target = cache_base / f"libvernier_{h}_{arch}{ext}"
    if target.exists():
        return target
    cxx = os.environ.get("CXX") or ("clang++" if platform.system() == "Darwin" and not shutil.which("g++") else "g++")
    tmp_out = target.with_suffix(f".{os.getpid()}.tmp{ext}")
    flags = ["-O3", "-std=c++20", "-ffp-contract=off", "-shared", "-fPIC"]
    if platform.machine() in ("x86_64", "AMD64"):
        flags.append("-march=native")
    if platform.system() != "Darwin":
        flags.append("-fopenmp")
    else:
        flags.append("-Wno-unknown-pragmas")
    extra_inc, extra_lib = [], []
    cxx_full = shutil.which(cxx)
    prefixes = []
    if cxx_full:
        prefixes.append(Path(cxx_full).resolve().parent.parent)
    if os.environ.get("CONDA_PREFIX"):
        prefixes.append(Path(os.environ["CONDA_PREFIX"]))
    for pref in prefixes:
        if (pref / "include" / "zlib.h").exists():
            extra_inc.append(f"-I{pref / 'include'}")
            if (pref / "lib").exists():
                extra_lib.extend([f"-L{pref / 'lib'}", f"-Wl,-rpath,{pref / 'lib'}"])
            break
    cmd = [cxx, *flags, *extra_inc, str(src_cpp), *extra_lib, "-lz", *(["-ldl"] if platform.system() == "Linux" else []), "-o", str(tmp_out)]
    subprocess.run(cmd, check=True)
    os.replace(tmp_out, target)
    return target


_LIB: ctypes.CDLL | None = None


def get_lib() -> ctypes.CDLL:
    global _LIB
    if _LIB is not None:
        return _LIB
    so_path = _find_or_compile_lib()
    lib = ctypes.CDLL(str(so_path))
    lib.vernier_create.restype = ctypes.c_void_p
    lib.vernier_destroy.argtypes = [ctypes.c_void_p]
    lib.vernier_last_error.argtypes = [ctypes.c_void_p]
    lib.vernier_last_error.restype = ctypes.c_char_p
    lib.vernier_build.argtypes = [ctypes.c_void_p, ctypes.c_char_p, ctypes.c_char_p, ctypes.c_int]
    lib.vernier_build.restype = ctypes.c_int
    lib.vernier_save.argtypes = [ctypes.c_void_p, ctypes.c_char_p]
    lib.vernier_save.restype = ctypes.c_int
    lib.vernier_load.argtypes = [ctypes.c_void_p, ctypes.c_char_p]
    lib.vernier_load.restype = ctypes.c_int
    lib.vernier_load_ex.argtypes = [ctypes.c_void_p, ctypes.c_char_p, ctypes.c_int]
    lib.vernier_load_ex.restype = ctypes.c_int
    lib.vernier_set_version.argtypes = [ctypes.c_char_p]
    lib.vernier_set_version.restype = None
    from . import __version__ as _pkg_ver
    lib.vernier_set_version(_pkg_ver.encode())
    lib.vernier_stats_json.argtypes = [ctypes.c_void_p]
    lib.vernier_stats_json.restype = ctypes.c_char_p
    lib.vernier_export_gene_meta.argtypes = [ctypes.c_void_p, ctypes.c_char_p, ctypes.c_char_p]
    lib.vernier_export_gene_meta.restype = ctypes.c_int
    lib.vernier_get_genes_blob.argtypes = [ctypes.c_void_p]
    lib.vernier_get_genes_blob.restype = ctypes.c_char_p
    lib.vernier_get_txs_blob.argtypes = [ctypes.c_void_p]
    lib.vernier_get_txs_blob.restype = ctypes.c_char_p
    lib.vernier_probe_fastq_mappability.argtypes = [ctypes.c_void_p, ctypes.c_char_p, ctypes.c_int]
    lib.vernier_probe_fastq_mappability.restype = ctypes.c_double
    lib.vernier_align_fastq.argtypes = [
        ctypes.c_void_p, ctypes.c_char_p, ctypes.c_char_p,
        ctypes.c_int, ctypes.c_uint64, ctypes.c_int,
    ]
    lib.vernier_align_fastq.restype = ctypes.c_char_p
    lib.vernier_map_and_quantify_paired.argtypes = [
        ctypes.c_void_p, ctypes.c_char_p, ctypes.c_char_p,
        ctypes.c_int, ctypes.c_char_p, ctypes.c_char_p, ctypes.c_char_p,
        ctypes.c_char_p, ctypes.c_int, ctypes.c_uint64, ctypes.c_int, ctypes.c_char_p, ctypes.c_int,
    ]
    lib.vernier_map_and_quantify_paired.restype = ctypes.c_char_p
    lib.vernier_map_and_quantify_long.argtypes = [
        ctypes.c_void_p, ctypes.c_char_p, ctypes.c_char_p,
        ctypes.c_int, ctypes.c_int, ctypes.c_char_p, ctypes.c_int,
        ctypes.c_uint64, ctypes.c_int, ctypes.c_int, ctypes.c_char_p,
    ]
    lib.vernier_map_and_quantify_long.restype = ctypes.c_char_p
    lib.vernier_get_quant_obs.argtypes = [
        ctypes.c_void_p,
        ctypes.POINTER(ctypes.c_uint64),
        ctypes.POINTER(ctypes.c_char_p),
        ctypes.POINTER(ctypes.POINTER(ctypes.c_int64)),
        ctypes.POINTER(ctypes.POINTER(ctypes.c_float)),
        ctypes.POINTER(ctypes.POINTER(ctypes.c_int64)),
        ctypes.POINTER(ctypes.POINTER(ctypes.c_float)),
        ctypes.POINTER(ctypes.POINTER(ctypes.c_float)),
    ]
    lib.vernier_get_quant_csr.argtypes = [
        ctypes.c_void_p, ctypes.c_int,
        ctypes.POINTER(ctypes.c_uint32), ctypes.POINTER(ctypes.c_uint32), ctypes.POINTER(ctypes.c_uint64),
        ctypes.POINTER(ctypes.POINTER(ctypes.c_int64)),
        ctypes.POINTER(ctypes.POINTER(ctypes.c_int32)),
        ctypes.POINTER(ctypes.POINTER(ctypes.c_float)),
    ]
    lib.vernier_free_quant_csr.argtypes = [ctypes.c_void_p, ctypes.c_int]
    lib.vernier_free_quant_csr.restype = None
    lib.vernier_clear_quant.argtypes = [ctypes.c_void_p]
    lib.vernier_clear_quant.restype = None
    lib.vernier_cpu_lookup_kmers.argtypes = [
        ctypes.c_void_p,
        ctypes.POINTER(ctypes.c_uint64), ctypes.c_uint64,
        ctypes.POINTER(ctypes.c_uint32), ctypes.POINTER(ctypes.c_uint32),
    ]
    lib.vernier_cpu_lookup_kmers.restype = ctypes.c_int
    lib.vernier_get_gpu_ptrs.argtypes = [
        ctypes.c_void_p,
        ctypes.POINTER(ctypes.POINTER(ctypes.c_uint64)), ctypes.POINTER(ctypes.c_uint64),
        ctypes.POINTER(ctypes.POINTER(ctypes.c_uint32)), ctypes.POINTER(ctypes.c_uint64),
        ctypes.POINTER(ctypes.POINTER(ctypes.c_uint8)), ctypes.POINTER(ctypes.c_uint64),
        ctypes.POINTER(ctypes.POINTER(ctypes.c_uint32)), ctypes.POINTER(ctypes.c_uint64),
        ctypes.POINTER(ctypes.POINTER(ctypes.c_uint32)), ctypes.POINTER(ctypes.c_uint64),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_uint32), ctypes.POINTER(ctypes.c_int),
    ]
    lib.vernier_get_gpu_ptrs.restype = ctypes.c_int
    lib.vernier_read_layout.argtypes = [ctypes.c_char_p, ctypes.c_int, ctypes.c_int]
    lib.vernier_read_layout.restype = ctypes.c_void_p
    lib.vernier_free_cstr.argtypes = [ctypes.c_void_p]
    lib.vernier_free_cstr.restype = None
    lib.vernier_probe_fastqs.argtypes = [
        ctypes.c_char_p, ctypes.c_char_p, ctypes.c_uint64, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_void_p), ctypes.POINTER(ctypes.c_void_p),
    ]
    lib.vernier_probe_fastqs.restype = ctypes.c_int
    lib.vernier_index_signature.argtypes = [ctypes.c_void_p]
    lib.vernier_index_signature.restype = ctypes.c_char_p
    lib.vernier_map_and_quantify_paired_ex.argtypes = [
        ctypes.c_void_p,
        ctypes.c_char_p, ctypes.c_char_p,
        ctypes.c_int, ctypes.c_char_p, ctypes.c_char_p, ctypes.c_char_p,
        ctypes.c_char_p, ctypes.c_int, ctypes.c_uint64, ctypes.c_int,
        ctypes.c_char_p, ctypes.c_int,
        ctypes.c_uint64, ctypes.c_uint64,
        ctypes.c_char_p, ctypes.c_char_p, ctypes.c_char_p, ctypes.c_char_p,
    ]
    lib.vernier_map_and_quantify_paired_ex.restype = ctypes.c_char_p
    lib.vernier_merge_shards.argtypes = [
        ctypes.c_void_p,
        ctypes.c_char_p, ctypes.c_char_p,
        ctypes.c_int, ctypes.c_int,
    ]
    lib.vernier_merge_shards.restype = ctypes.c_char_p
    lib.vernier_sidecar_begin.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_double]
    lib.vernier_sidecar_begin.restype = None
    lib.vernier_sidecar_info.argtypes = [ctypes.c_void_p]
    lib.vernier_sidecar_info.restype = ctypes.c_char_p
    lib.vernier_sidecar_array.argtypes = [
        ctypes.c_void_p, ctypes.c_char_p,
        ctypes.POINTER(ctypes.c_void_p), ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_int),
    ]
    lib.vernier_sidecar_array.restype = ctypes.c_int
    lib.vernier_sidecar_end.argtypes = [ctypes.c_void_p]
    lib.vernier_sidecar_end.restype = None
    _LIB = lib
    return lib


def _parse_json_or_raise(raw: bytes) -> dict:
    d = json.loads(raw.decode())
    if "error" in d:
        raise RuntimeError(f"VERNIER native error: {d['error']}")
    return d


_EARLY_IMPORT_STARTED = False


def import_output_libraries_early() -> None:
    """Import pandas and anndata on a side thread: it takes over a second and overlaps the native mapping call, which releases the GIL."""
    global _EARLY_IMPORT_STARTED
    if _EARLY_IMPORT_STARTED:
        return
    _EARLY_IMPORT_STARTED = True

    def run() -> None:
        try:
            import anndata  # noqa: F401
            import scipy.sparse  # noqa: F401
        except Exception:
            pass  # reported when the output is built

    # Non-daemon so Python shutdown waits cleanly instead of killing C-extension import mid-flight.
    threading.Thread(target=run, name="vernier-imports", daemon=False).start()


class NativeIndex:
    """Managed handle to a native C++20 VERNIER v0.3.0 index."""

    def __init__(self) -> None:
        self._lib = get_lib()
        self._h = self._lib.vernier_create()
        if not self._h:
            raise RuntimeError("Failed to allocate NativeIndex")

    def __del__(self) -> None:
        if getattr(self, "_h", None):
            try:
                self._lib.vernier_destroy(self._h)
            except Exception:
                pass
            self._h = None

    def build(self, fasta_path: str | Path, gtf_path: str | Path, n_threads: int = 0) -> dict:
        rc = self._lib.vernier_build(self._h, str(fasta_path).encode(), str(gtf_path).encode(), int(n_threads))
        if rc != 0:
            detail = self._lib.vernier_last_error(self._h).decode(errors="replace") if hasattr(self._lib, "vernier_last_error") else ""
            raise RuntimeError(f"VERNIER index build failed (rc={rc}): {detail}" if detail else f"VERNIER index build failed (rc={rc})")
        self._cached_meta = None
        return self.stats()

    def save(self, path: str | Path) -> None:
        rc = self._lib.vernier_save(self._h, str(path).encode())
        if rc != 0:
            raise RuntimeError(f"Failed to save VERNIER index to {path}")

    def load(self, path: str | Path, n_threads: int = 0) -> dict:
        rc = self._lib.vernier_load_ex(self._h, str(path).encode(), int(n_threads))
        if rc != 0:
            raise RuntimeError(f"Failed to load VERNIER index from {path}")
        self._cached_meta = None
        return self.stats()

    def stats(self) -> dict:
        return _parse_json_or_raise(self._lib.vernier_stats_json(self._h))

    def probe_mappability(self, fq_path: str | Path, max_reads: int = 400) -> float:
        val = float(self._lib.vernier_probe_fastq_mappability(self._h, str(fq_path).encode(), int(max_reads)))
        if val < 0.0:
            raise RuntimeError(f"Failed to probe FASTQ mappability: {fq_path}")
        return val

    def load_gene_and_tx_metadata(self):
        if hasattr(self, "_cached_meta") and self._cached_meta is not None:
            return self._cached_meta
        import io, pandas as pd
        gb = self._lib.vernier_get_genes_blob(self._h).decode()
        tb = self._lib.vernier_get_txs_blob(self._h).decode()
        var_df = pd.read_csv(
            io.StringIO(gb), sep="\t", header=None,
            names=["gene_id", "gene_name", "chrom", "strand"],
            dtype={"gene_id": str, "gene_name": str, "chrom": str, "strand": np.int8},
        )
        var_df.index = var_df["gene_id"].values
        txs = tb.splitlines()
        self._cached_meta = (var_df, txs)
        return var_df, txs

    def get_zero_copy_tables(self) -> dict:
        bits_p = ctypes.POINTER(ctypes.c_uint64)()
        bkt_p = ctypes.POINTER(ctypes.c_uint32)()
        fp_p = ctypes.POINTER(ctypes.c_uint8)()
        poff_p = ctypes.POINTER(ctypes.c_uint32)()
        post_p = ctypes.POINTER(ctypes.c_uint32)()
        bits_n, bkt_n, fp_n, poff_n, post_n = (ctypes.c_uint64() for _ in range(5))
        k_o, s_o, t_o, u64_o = ctypes.c_int(), ctypes.c_int(), ctypes.c_int(), ctypes.c_int()
        bkt_m = ctypes.c_uint32()
        rc = self._lib.vernier_get_gpu_ptrs(
            self._h,
            ctypes.byref(bits_p), ctypes.byref(bits_n),
            ctypes.byref(bkt_p), ctypes.byref(bkt_n),
            ctypes.byref(fp_p), ctypes.byref(fp_n),
            ctypes.byref(poff_p), ctypes.byref(poff_n),
            ctypes.byref(post_p), ctypes.byref(post_n),
            ctypes.byref(k_o), ctypes.byref(s_o), ctypes.byref(t_o), ctypes.byref(bkt_m), ctypes.byref(u64_o),
        )
        if rc != 0:
            raise RuntimeError((self._lib.vernier_last_error(self._h).decode(errors="replace") if hasattr(self._lib, "vernier_last_error") else "") or "Failed to materialize VERNIER index lookup tables")
        if u64_o.value != 0:
            raise NotImplementedError("GPU syncmer lookup currently requires a 32-bit coordinate index (<= 4.29 Gbp).")
        return {
            "k": k_o.value, "s": s_o.value, "t": t_o.value, "bkt_mask": bkt_m.value,
            "genome_bits": np.ctypeslib.as_array(bits_p, shape=(bits_n.value,)),
            "bucket_start": np.ctypeslib.as_array(bkt_p, shape=(bkt_n.value,)),
            "fp_arr": np.ctypeslib.as_array(fp_p, shape=(fp_n.value,)),
            "post_off": np.ctypeslib.as_array(poff_p, shape=(poff_n.value,)),
            "postings": np.ctypeslib.as_array(post_p, shape=(post_n.value,)),
        }

    def cpu_lookup_kmers(self, kmers: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        arr = np.require(kmers, dtype=np.uint64, requirements=["C", "A"])
        n = arr.shape[0]
        po = np.empty(n, dtype=np.uint32)
        cnt = np.empty(n, dtype=np.uint32)
        rc = self._lib.vernier_cpu_lookup_kmers(
            self._h,
            arr.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
            ctypes.c_uint64(n),
            po.ctypes.data_as(ctypes.POINTER(ctypes.c_uint32)),
            cnt.ctypes.data_as(ctypes.POINTER(ctypes.c_uint32)),
        )
        if rc != 0:
            raise RuntimeError((self._lib.vernier_last_error(self._h).decode(errors="replace") if hasattr(self._lib, "vernier_last_error") else "") or "Failed to materialize VERNIER index lookup tables")
        return po, cnt

    def align_fastq(
        self, fq_path: str | Path, out_tsv: str | Path,
        protocol_strand: int = 99, max_reads: int = 0, n_threads: int = 0
    ) -> dict:
        res = self._lib.vernier_align_fastq(
            self._h, str(fq_path).encode(), str(out_tsv).encode(),
            int(protocol_strand), ctypes.c_uint64(max_reads), int(n_threads)
        )
        return _parse_json_or_raise(res)

    def _extract_native_anndata(self, genes_meta, txs_meta, umi_m_eff: float, compute_isoforms: bool = False):
        import anndata as ad
        import pandas as pd

        if genes_meta is None:
            genes_meta, txs_meta = self.load_gene_and_tx_metadata()

        n_obs = ctypes.c_uint64()
        obs_blob = ctypes.c_char_p()
        r_p = ctypes.POINTER(ctypes.c_int64)()
        u_p = ctypes.POINTER(ctypes.c_float)()
        g_p = ctypes.POINTER(ctypes.c_int64)()
        pep_p = ctypes.POINTER(ctypes.c_float)()
        pc_p = ctypes.POINTER(ctypes.c_float)()
        self._lib.vernier_get_quant_obs(
            self._h, ctypes.byref(n_obs), ctypes.byref(obs_blob),
            ctypes.byref(r_p), ctypes.byref(u_p), ctypes.byref(g_p),
            ctypes.byref(pep_p), ctypes.byref(pc_p),
        )
        n = int(n_obs.value)
        cells = obs_blob.value.decode().splitlines() if (n > 0 and obs_blob.value) else []

        import scipy.sparse as sp
        def pull_csr(which: int) -> sp.csr_matrix:
            nr, nc, nnz = ctypes.c_uint32(), ctypes.c_uint32(), ctypes.c_uint64()
            ip = ctypes.POINTER(ctypes.c_int64)()
            ix = ctypes.POINTER(ctypes.c_int32)()
            da = ctypes.POINTER(ctypes.c_float)()
            self._lib.vernier_get_quant_csr(
                self._h, int(which), ctypes.byref(nr), ctypes.byref(nc), ctypes.byref(nnz),
                ctypes.byref(ip), ctypes.byref(ix), ctypes.byref(da),
            )
            nrows, ncols, nz = int(nr.value), int(nc.value), int(nnz.value)
            if nrows == 0 or nz == 0:
                self._lib.vernier_free_quant_csr(self._h, int(which))
                return sp.csr_matrix((nrows, ncols), dtype=np.float32)
            indptr = np.ctypeslib.as_array(ip, shape=(nrows + 1,)).copy()
            indices = np.ctypeslib.as_array(ix, shape=(nz,)).copy()
            data = np.ctypeslib.as_array(da, shape=(nz,)).copy()
            self._lib.vernier_free_quant_csr(self._h, int(which))
            return sp.csr_matrix((data, indices, indptr), shape=(nrows, ncols))

        X_tot = pull_csr(0)
        X_spl = pull_csr(1)
        X_uns = pull_csr(2)
        X_amb = pull_csr(3)
        X_iso = pull_csr(4) if compute_isoforms else None
        X_int = pull_csr(5)

        if n > 0:
            p_cell_arr = np.ctypeslib.as_array(pc_p, shape=(n,)).copy()
            obs_df = pd.DataFrame(
                {
                    "n_reads": np.ctypeslib.as_array(r_p, shape=(n,)).copy(),
                    "n_umis": np.ctypeslib.as_array(u_p, shape=(n,)).copy(),
                    "n_genes": np.ctypeslib.as_array(g_p, shape=(n,)).copy(),
                    "mean_pep": np.ctypeslib.as_array(pep_p, shape=(n,)).copy(),
                    "p_cell": p_cell_arr,
                    "is_cell": (p_cell_arr >= 0.5),
                },
                index=cells,
            )
        else:
            obs_df = pd.DataFrame(columns=["n_reads", "n_umis", "n_genes", "mean_pep", "p_cell", "is_cell"])

        self._lib.vernier_clear_quant(self._h)

        if isinstance(genes_meta, pd.DataFrame):
            var_df = genes_meta.copy()
        else:
            var_df = pd.DataFrame(
                {"gene_id": [g[0] for g in genes_meta], "gene_name": [g[1] for g in genes_meta],
                 "chrom": [g[2] for g in genes_meta], "strand": [g[3] for g in genes_meta]},
                index=[g[0] for g in genes_meta],
            )
        adata = ad.AnnData(X=X_tot, obs=obs_df, var=var_df)
        adata.layers["spliced"] = X_spl
        adata.layers["unspliced"] = X_uns
        adata.layers["ambiguous"] = X_amb
        if X_int.nnz > 0:
            adata.layers["internal_reads"] = X_int
        if X_iso is not None:
            adata.uns["vernier_isoform_matrix"] = X_iso
            adata.uns["vernier_tx_ids"] = [t[0] if isinstance(t, tuple) else t for t in txs_meta]
        adata.uns["vernier_umi_m_eff"] = float(umi_m_eff)
        return adata

    def want_sidecar(self, wanted: bool, min_umis: float = 0.0) -> None:
        """Whether the next call that maps or merges also collects a sidecar (see `_sidecar._native_tables`)."""
        self._lib.vernier_sidecar_begin(self._h, int(bool(wanted)), float(min_umis))

    def map_and_quantify_paired_native(
        self,
        r1_paths: list[str | Path],
        r2_paths: list[str | Path],
        cb_stream: int,
        cb_spans: list[tuple[int, int]],
        umi_span: tuple[int, int] | None,
        genes_meta,
        txs_meta,
        anchor_spec: str = "",
        whitelist: set[str] | None = None,
        protocol_strand: int = 99,
        max_reads: int = 0,
        n_threads: int = 0,
        out_sam: str | Path = "",
        compute_isoforms: bool = False,
    ):
        r1_s = ";".join(str(p) for p in r1_paths)
        r2_s = ";".join(str(p) for p in r2_paths)
        cb_s = ",".join(f"{a}:{b}" for a, b in cb_spans)
        umi_s = f"{umi_span[0]}:{umi_span[1]}" if umi_span else ""
        wl_tmp = ""
        td_ctx = None
        try:
            if whitelist is not None:
                td_ctx = tempfile.TemporaryDirectory()
                wl_tmp = os.path.join(td_ctx.name, "wl.txt")
                Path(wl_tmp).write_text("\n".join(sorted(whitelist)) + "\n")
            res = self._lib.vernier_map_and_quantify_paired(
                self._h, r1_s.encode(), r2_s.encode(), int(cb_stream),
                cb_s.encode(), umi_s.encode(), anchor_spec.encode(),
                wl_tmp.encode(), int(protocol_strand), ctypes.c_uint64(max_reads),
                int(n_threads), str(out_sam).encode(),
                1 if compute_isoforms else 0,
            )
            stats = _parse_json_or_raise(res)
            adata = self._extract_native_anndata(genes_meta, txs_meta, stats.get("umi_m_eff", 0.0), compute_isoforms=compute_isoforms)
            return adata, stats
        finally:
            if td_ctx is not None:
                td_ctx.cleanup()

    def map_and_quantify_long_native(
        self,
        fq_paths: list[str | Path],
        anchor_seq: str,
        cb_len: int,
        umi_len: int,
        genes_meta,
        txs_meta,
        whitelist: set[str] | None = None,
        protocol_strand: int = 99,
        max_reads: int = 0,
        n_threads: int = 0,
        compute_isoforms: bool = False,
        out_sam: str | Path = "",
    ):
        fq_s = ";".join(str(p) for p in fq_paths)
        wl_tmp = ""
        td_ctx = None
        try:
            if whitelist is not None:
                td_ctx = tempfile.TemporaryDirectory()
                wl_tmp = os.path.join(td_ctx.name, "wl.txt")
                Path(wl_tmp).write_text("\n".join(sorted(whitelist)) + "\n")
            res = self._lib.vernier_map_and_quantify_long(
                self._h, fq_s.encode(), anchor_seq.encode(), int(cb_len), int(umi_len),
                wl_tmp.encode(), int(protocol_strand), ctypes.c_uint64(max_reads), int(n_threads),
                1 if compute_isoforms else 0, str(out_sam).encode() if out_sam else b"",
            )
            stats = _parse_json_or_raise(res)
            adata = self._extract_native_anndata(genes_meta, txs_meta, stats.get("umi_m_eff", 0.0), compute_isoforms=compute_isoforms)
            return adata, stats
        finally:
            if td_ctx is not None:
                td_ctx.cleanup()


    def index_signature(self) -> str:
        raw = self._lib.vernier_index_signature(self._h).decode()
        if raw.startswith('{"error":'):
            raise RuntimeError(json.loads(raw)["error"])
        return raw

    def map_paired_or_sra_native(
        self,
        r1_paths: Sequence[str | Path],
        r2_paths: Sequence[str | Path] | None,
        cb_stream: int,
        cb_spans: Sequence[tuple[int, int]],
        umi_span: tuple[int, int] | None,
        genes_meta: list[tuple[str, str, str, int]],
        txs_meta: list[tuple[str, int]],
        anchor_spec: str = "",
        whitelist: set[str] | None = None,
        protocol_strand: int = 99,
        max_reads: int = 0,
        n_threads: int = 0,
        out_sam: str | Path = "",
        compute_isoforms: bool = False,
        spot_range: tuple[int, int] | None = None,
        emit_shard_path: str | Path | None = None,
        layout_json: str = "{}",
        source_id: str = "",
        segments: str = "",
    ):
        r1_s = ";".join(str(p) for p in r1_paths).encode()
        r2_s = (";".join(str(p) for p in r2_paths)).encode() if r2_paths else b""
        cb_s = ",".join(f"{a}:{b}" for a, b in cb_spans).encode()
        umi_s = f"{umi_span[0]}:{umi_span[1]}".encode() if umi_span is not None else b""
        wl_tmp = None
        wl_b = b""
        if whitelist:
            tf = tempfile.NamedTemporaryFile("w", suffix=".wl.txt", delete=False)
            tf.write("\n".join(sorted(whitelist)) + "\n")
            tf.close()
            wl_tmp = Path(tf.name)
            wl_b = str(wl_tmp).encode()
        s_start = int(spot_range[0]) if spot_range is not None else 0
        s_end = int(spot_range[1]) if spot_range is not None else 0
        emit_b = str(emit_shard_path).encode() if emit_shard_path else b""
        try:
            raw = self._lib.vernier_map_and_quantify_paired_ex(
                self._h, r1_s, r2_s, int(cb_stream), cb_s, umi_s, anchor_spec.encode(),
                wl_b, int(protocol_strand), int(max_reads), int(n_threads),
                str(out_sam).encode(), 1 if compute_isoforms else 0,
                s_start, s_end, emit_b, layout_json.encode(), source_id.encode(), segments.encode(),
            ).decode()
        finally:
            if wl_tmp is not None:
                wl_tmp.unlink(missing_ok=True)
        res = json.loads(raw)
        if "error" in res:
            raise RuntimeError(res["error"])
        if emit_shard_path:
            return None, res
        adata = self._extract_native_anndata(genes_meta, txs_meta, res.get("umi_m_eff", 0.0), compute_isoforms=compute_isoforms)
        return adata, res

    def merge_shards_native(
        self,
        shard_paths: Sequence[str | Path],
        genes_meta: list[tuple[str, str, str, int]],
        txs_meta: list[tuple[str, int]],
        whitelist: set[str] | None = None,
        n_threads: int = 0,
        compute_isoforms: bool = False,
    ):
        sh_s = ";".join(str(p) for p in shard_paths).encode()
        wl_tmp = None
        wl_b = b""
        if whitelist:
            tf = tempfile.NamedTemporaryFile("w", suffix=".wl.txt", delete=False)
            tf.write("\n".join(sorted(whitelist)) + "\n")
            tf.close()
            wl_tmp = Path(tf.name)
            wl_b = str(wl_tmp).encode()
        try:
            raw = self._lib.vernier_merge_shards(
                self._h, sh_s, wl_b, int(n_threads), 1 if compute_isoforms else 0,
            ).decode()
        finally:
            if wl_tmp is not None:
                wl_tmp.unlink(missing_ok=True)
        res = json.loads(raw)
        if "error" in res:
            raise RuntimeError(res["error"])
        if isinstance(res.get("layout_json"), str):
            try:
                res["layout_json"] = json.loads(res["layout_json"])
            except Exception:
                res["layout_json"] = {}
        adata = self._extract_native_anndata(genes_meta, txs_meta, res.get("umi_m_eff", 0.0), compute_isoforms=compute_isoforms)
        return adata, res


def probe_fastqs_native(
    r1_paths: Sequence[str | Path],
    r2_paths: Sequence[str | Path] | None = None,
    max_reads: int = 100000,
    n_threads: int = 0,
    need_pilot: bool = True,
) -> tuple[dict, list[list[str]]]:
    """Read at most `max_reads` spots: statistics, among them the layout (see `read_layout_native`), and a pilot of the reads.

    Without `need_pilot` the pilot is empty if the layout names a cell: no more is needed then, and the strings stay out of Python.
    """
    lib = get_lib()
    stats_ptr, pilot_ptr = ctypes.c_void_p(), ctypes.c_void_p()
    try:
        lib.vernier_probe_fastqs(
            "\n".join(map(str, r1_paths)).encode(), "\n".join(map(str, r2_paths or [])).encode(), int(max_reads), int(n_threads), int(need_pilot),
            ctypes.byref(stats_ptr), ctypes.byref(pilot_ptr),
        )
        stats = json.loads(ctypes.cast(stats_ptr, ctypes.c_char_p).value) if stats_ptr.value else {}
        pilot = ctypes.cast(pilot_ptr, ctypes.c_char_p).value.decode() if pilot_ptr.value else ""
    finally:
        for p in (stats_ptr, pilot_ptr):
            if p.value:
                lib.vernier_free_cstr(p)
    if not stats.get("is_paired", False):
        return stats, [pilot.splitlines()]
    pairs = [line.split("\t", 1) for line in pilot.splitlines()]
    return stats, [[p[0] for p in pairs], [p[1] for p in pairs]]


def read_layout_native(reads: Sequence[Sequence[str]], cut: bool = False, n_threads: int = 0) -> dict:
    """How the reads of a library name cell and molecule. `reads` holds one list for every read of a spot, spot by spot.
    cut: the lists are stretches of long reads behind an adapter, so all begin at one place, and the last one is cDNA.

    named       does anything name the cell? The rest describes:
    segments    the reads that do, joined in this order, as [number, bases taken (0: all)]; `insert` is the transcript's read
    name, index columns of the joined read that name the cell and the molecule (null: nothing counts molecules)
    linked      a template, if linkers tell where the parts lie: `name` and `index` are then its columns
    tags        most inserts are one short oligo each: antibody tags or guides
    confidence  how far reads that share the rest of a name agree in each of its bases: 0 no more than chance, 1 always; -1 if too
                few names come back to tell
    cells       bits it takes to tell the cells apart; `saved`: bits a read that the name saves
    pieces      share of the inserts that hold a piece of another read; `in_place`: of these, in the same columns; `free`: its bases
    spots       how many the layout was read from; `insert_len`: median length of the transcript's read
    """
    lib = get_lib()
    ptr = lib.vernier_read_layout("\n".join("\t".join(spot) for spot in zip(*reads)).encode(), int(cut), int(n_threads))
    try:
        out = json.loads(ctypes.cast(ptr, ctypes.c_char_p).value)
    finally:
        lib.vernier_free_cstr(ptr)
    if "error" in out:
        raise RuntimeError(out["error"])
    return out


def is_sra_path(path: str | Path) -> bool:
    """Detect local .sra files strictly on regular files (never blocking on FIFOs/pipes/dirs)."""
    s = str(path)
    if not s or s == "-":
        return False
    try:
        import stat as _stat
        st = os.stat(s)
        exists = True
        if not _stat.S_ISREG(st.st_mode):
            return False
    except OSError:
        exists = False
    if s.lower().endswith(".sra"):
        return True
    if not exists:
        return False
    try:
        with open(s, "rb") as f:
            return f.read(8) == b"NCBI.sra"
    except OSError:
        return False


def call_cells_native(X_csr, error: float = 0.01, n_threads: int = 0, obs_names=None) -> np.ndarray:
    """The chance that each barcode of a count matrix (barcodes x features) holds a cell; those of one half and more are the calls.

    error      a type of RNA whose usual barcode could be one of the soup's with odds no smaller than this holds no cells
    obs_names  the barcodes' sequences: one base over and over is no barcode. Without them such barcodes may be called, and a warning says so
    The mapper counts features by gene and splice state, and only molecules that suit one gene; counts by gene will do.
    """
    if not (np.isfinite(error) and 0.0 < error < 1.0):
        raise ValueError(f"error must lie between 0 and 1, not {error}")
    X = X_csr.tocsr()
    n_obs, n_features = (int(k) for k in X.shape)
    if n_features > np.iinfo(np.int32).max:
        raise ValueError(f"{n_features} features are more than 32 bits can number")
    names = None
    if obs_names is None:
        import warnings
        warnings.warn("obs_names=None: a barcode that is one base over and over cannot be told from a cell's", UserWarning, stacklevel=2)
    else:
        names = [str(b) for b in obs_names]
        if len(names) != n_obs:
            raise ValueError(f"{len(names)} obs_names for {n_obs} barcodes")
        if any("\n" in b or "\0" in b for b in names):
            raise ValueError("obs_names must not hold line ends or null characters")
        names = "".join(b + "\n" for b in names).encode()
    out = np.zeros(n_obs, dtype=np.float32)
    i64, i32, f32 = (ctypes.POINTER(t) for t in (ctypes.c_int64, ctypes.c_int32, ctypes.c_float))
    fn = get_lib().vernier_call_cells
    fn.argtypes = [ctypes.c_int64, ctypes.c_int64, i64, i32, f32, ctypes.c_double, ctypes.c_int, ctypes.c_char_p, f32]
    fn.restype = ctypes.c_int64
    ptr, idx, val = (np.require(a, dtype=t, requirements=["C", "A"]) for a, t in ((X.indptr, np.int64), (X.indices, np.int32), (X.data, np.float32)))
    threads = int(n_threads) if int(n_threads) > 0 else max(1, min(32, os.cpu_count() or 1))
    if fn(n_obs, n_features, ptr.ctypes.data_as(i64), idx.ctypes.data_as(i32), val.ctypes.data_as(f32), float(error), threads, names, out.ctypes.data_as(f32)) < 0:
        raise ValueError("the cell caller refused this matrix (the reason is on standard error)")
    return out


def call_cells_dm_gtest_native(X_csr, fdr_alpha: float = 0.01, n_mc=None, mc_seed=None, n_threads: int = 0, obs_names=None) -> np.ndarray:
    """The former name of `call_cells_native`. `fdr_alpha` is its `error`; the caller draws no random numbers, so `n_mc` and `mc_seed` do nothing."""
    if n_mc is not None or mc_seed is not None:
        import warnings
        warnings.warn("the cell caller draws no random numbers: n_mc and mc_seed do nothing", DeprecationWarning, stacklevel=2)
    return call_cells_native(X_csr, error=fdr_alpha, n_threads=n_threads, obs_names=obs_names)


