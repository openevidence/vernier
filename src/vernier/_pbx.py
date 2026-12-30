"""Zero-dependency PBX1 v1 (.pbx) reader & writer conforming to PBX_METHOD_CONTRACT v1.

Implements the exact PBX1 v1 binary specification using only Python's standard
library (`zlib`, `struct`, `json`, `base64`, `urllib.request`) plus `numpy`
(with optional `scipy.sparse`, `anndata`/`pandas`, `zstandard`/`compression.zstd`,
and fast-path delegation to `panbiota_pbx` or `panbiota_atlas` when installed).

Key guarantees:
- Works identically on local paths (`str | os.PathLike`) and case-insensitive
  HTTP(S) Range URLs (`http://`, `https://`), raising `PbxError` on short EOF.
- Verifies header, directory, and block CRC-32 checksums plus strict bounds/OOB
  and overflow checks on every array, shard, and categorical code.
- Never exposes the 7 held-back legacy blocks (`cell/pseudotime`, `cell/flow`,
  `cell/branch`, `cell/fates`, `cell/fate_entropy`, `cell/cyclic_phase`,
  `cell/growth_rate`) or `meta["flow"]`.
- Preserves exact float32 bit patterns (including fractional EM counts and `NaN`
  for proteomics), and provides `round_pbx_counts()` using `np.rint` (never
  `floor` or `astype(int)`).
"""
from __future__ import annotations

import base64
import json
import math
import os
import struct
import urllib.request
import zlib
from pathlib import Path
from typing import Any, Iterator

import numpy as np

MAGIC = b"PBX1\x00\x00\x00\x00"
VERSION = 1
HEADER = struct.Struct("<8sHHIQIIIIIIQII")
HEADER_LENGTH = 64
CODEC_NONE, CODEC_ZSTD, CODEC_DEFLATE = 0, 1, 2
ESCAPE = 255
FRONT_READ = 256 * 1024

DTYPES = {
    "f32": "<f4", "f64": "<f8", "u8": "|u1", "i8": "|i1",
    "u16": "<u2", "u32": "<u4", "i32": "<i4",
}
HELD_BACK_BLOCKS = frozenset({
    "cell/pseudotime",
    "cell/flow",
    "cell/branch",
    "cell/fates",
    "cell/fate_entropy",
    "cell/cyclic_phase",
    "cell/growth_rate",
})
_HELD_BACK_OBS_COLS = frozenset({b.split("/", 1)[1] for b in HELD_BACK_BLOCKS})
_HELD_BACK_OBSM_KEYS = frozenset({f"X_{c}" for c in _HELD_BACK_OBS_COLS} | _HELD_BACK_OBS_COLS)
_HELD_BACK_PREFIXES = ("rheon_", "X_rheon_")


class PbxError(ValueError):
    """Raised when a .pbx file is invalid, truncated, out-of-bounds, or fails CRC-32 verification."""


def is_pbx_source(obj: Any) -> bool:
    """Return True when `obj` is a `.pbx` file path, `.pbx` HTTP(S) URL, or has PBX1 magic."""
    if isinstance(obj, PbxReader):
        return True
    if isinstance(obj, (str, os.PathLike)):
        s = os.fspath(obj)
        low = s.split("?", 1)[0].lower()
        if low.endswith(".pbx"):
            return True
        if not low.startswith(("http://", "https://")) and os.path.isfile(s):
            try:
                with open(s, "rb") as fh:
                    return fh.read(8) == MAGIC
            except OSError:
                return False
    return False


def _has_zstd() -> bool:
    try:
        from compression import zstd as _  # noqa: F401
        return True
    except Exception:
        pass
    try:
        import zstandard as _  # noqa: F401
        return True
    except Exception:
        return False


def _decompress(data: bytes, codec: int, raw_size: int) -> bytes:
    if raw_size < 0:
        raise PbxError(f"Negative unpacked block size {raw_size}")
    if codec == CODEC_NONE:
        if raw_size != len(data):
            raise PbxError(f"Raw block length {len(data)} != directory size {raw_size}")
        out = bytes(data)
    elif codec == CODEC_DEFLATE:
        if raw_size > 1032 * len(data):
            raise PbxError(f"Declared deflate raw size {raw_size} exceeds RFC-1951 1032x ceiling for {len(data)} compressed bytes")
        try:
            out = zlib.decompress(data, -15, raw_size or 1)
        except zlib.error as exc:
            raise PbxError(f"Invalid deflate-raw block: {exc}") from exc
    elif codec == CODEC_ZSTD:
        if raw_size > 32768 * len(data):
            raise PbxError(f"Declared zstd raw size {raw_size} exceeds RFC-8878 32768x ceiling for {len(data)} compressed bytes")
        out = None
        try:
            from compression import zstd as _py_zstd
            out = _py_zstd.decompress(data, max_length=raw_size)
        except Exception:
            pass
        if out is None:
            try:
                import zstandard
            except ImportError as exc:
                raise PbxError(
                    "Reading Zstandard-compressed .pbx cell chunks directly requires `zstandard` "
                    "(or Python 3.14 `compression.zstd`); install `zstandard` or use `read_counts_csr()` "
                    "which falls back automatically to deflate-raw gene shards."
                ) from exc
            try:
                out = zstandard.ZstdDecompressor().decompress(data, max_output_size=raw_size)
            except Exception as exc:
                raise PbxError(f"Invalid zstd block: {exc}") from exc
    else:
        raise PbxError(f"Unsupported .pbx codec {codec}")
    if len(out) != raw_size:
        raise PbxError(f"Unpacked block length {len(out)} != directory size {raw_size}")
    return out


def _unshuffle(buf: np.ndarray, dtype: np.dtype) -> np.ndarray:
    w = dtype.itemsize
    if w == 1:
        return buf.view(dtype)
    if buf.size % w != 0:
        raise PbxError(f"Shuffled buffer length {buf.size} is not a multiple of itemsize {w}")
    n = buf.size // w
    if w == 2:
        return buf[:n].astype(np.uint16).__ior__(buf[n:].astype(np.uint16) << np.uint16(8)).view(dtype)
    return np.ascontiguousarray(buf.reshape(w, n).T).reshape(-1).view(dtype)


def _decode_array(raw: bytes, spec: dict[str, Any]) -> Any:
    at, size = int(spec["at"]), int(spec["bytes"])
    if at < 0 or size < 0 or at + size > len(raw):
        raise PbxError(f"{spec.get('name', '?')}: array slice [{at}:{at + size}] out of bounds for {len(raw)} bytes")
    dtype_name = spec["dtype"]
    if dtype_name == "utf8":
        n = int(spec["shape"][0])
        if n < 0:
            raise PbxError(f"{spec.get('name', '?')}: negative utf8 length {n}")
        out = raw[at : at + size].decode("utf-8").split("\n") if n else []
        if len(out) != n:
            raise PbxError(f"{spec['name']}: decoded {len(out)} strings, expected {n}")
        return out
    if dtype_name not in DTYPES:
        raise PbxError(f"{spec.get('name', '?')}: unsupported dtype {dtype_name!r}")
    dt = np.dtype(DTYPES[dtype_name])
    shape = [int(x) for x in spec["shape"]]
    if any(x < 0 for x in shape):
        raise PbxError(f"{spec.get('name', '?')}: negative dimension in shape {shape}")
    expected_elems = math.prod(shape) if shape else 1
    if expected_elems * dt.itemsize != size:
        raise PbxError(f"{spec.get('name', '?')}: byte size {size} != shape {shape} * {dt.itemsize}")
    buf = np.frombuffer(raw, np.uint8, size, at)
    arr = _unshuffle(buf, dt) if spec.get("filter") == "shuffle" else buf.view(dt)
    return arr.reshape(shape).copy()


def _decode_shard(
    raw: bytes, rows: int, nnz: int, width: int, lut: np.ndarray, *, axis_limit: int | None = None
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    if rows < 0 or nnz < 0 or width not in (2, 4):
        raise PbxError(f"Invalid shard geometry: rows={rows}, nnz={nnz}, width={width}")
    b = np.frombuffer(raw, np.uint8)
    p = 4 * rows
    q = p + width * nnz
    r_end = q + nnz
    if r_end > b.size:
        raise PbxError(f"Truncated shard: need at least {r_end} bytes, got {b.size}")
    sizes = _unshuffle(b[:p], np.dtype("<u4"))
    if int(np.sum(sizes, dtype=np.int64)) != nnz:
        raise PbxError(f"Shard row sizes sum {int(np.sum(sizes, dtype=np.int64))} != nnz {nnz}")
    dt = np.dtype("<u2") if width == 2 else np.dtype("<u4")
    gaps = _unshuffle(b[p:q], dt)
    index = np.cumsum(gaps, dtype=dt)
    if nnz > 0:
        max_axis = (1 << 16) if width == 2 else (1 << 31)
        limit = max_axis if axis_limit is None else min(axis_limit, max_axis)
        if int(index.max()) >= limit:
            raise PbxError(f"Shard decoded index {int(index.max())} >= limit {limit}")
        if nnz > 1:
            row_ends = np.cumsum(sizes, dtype=np.int64)
            same_row = np.ones(nnz - 1, dtype=bool)
            valid_ends = row_ends[(row_ends > 0) & (row_ends < nnz)]
            if valid_ends.size:
                same_row[valid_ends - 1] = False
            within_next = index[:-1].astype(np.int64) + gaps[1:].astype(np.int64)
            if np.any(same_row & ((gaps[1:] == 0) | (within_next >= limit))):
                raise PbxError("Shard decoded indices overflow or wrap within a row")
    codes = b[q:r_end]
    values = lut[codes].copy()
    esc_mask = codes == ESCAPE
    n_esc = int(np.count_nonzero(esc_mask))
    rem = b.size - r_end
    if rem != 4 * n_esc:
        raise PbxError(f"Shard escape payload {rem} bytes != 4 * {n_esc} escapes")
    if n_esc > 0:
        values[esc_mask] = _unshuffle(b[r_end:], np.dtype("<f4"))
    return sizes, index, values


def _decode_categorical_codes(codes: np.ndarray, categories: list[Any], *, name: str) -> np.ndarray:
    arr = np.asarray(codes)
    if arr.size > 0:
        if int(arr.min()) < 0 or int(arr.max()) >= len(categories):
            raise PbxError(f"{name}: categorical code out of bounds [0, {len(categories)})")
    return np.asarray(categories, dtype=object)[arr]


def _strip_held_back_anndata(adata: Any) -> Any:
    for c in list(adata.obs.columns):
        if c in _HELD_BACK_OBS_COLS or str(c).startswith(_HELD_BACK_PREFIXES):
            del adata.obs[c]
    for k in list(adata.obsm.keys()):
        if k in _HELD_BACK_OBSM_KEYS or str(k).startswith(_HELD_BACK_PREFIXES):
            del adata.obsm[k]
    pbx_u = adata.uns.get("pbx")
    if isinstance(pbx_u, dict):
        pbx_u.pop("flow", None)
        tools_u = pbx_u.get("tools")
        if isinstance(tools_u, dict) and "rheon" in tools_u:
            t_clean = dict(tools_u)
            t_clean.pop("rheon", None)
            pbx_u["tools"] = t_clean
    return adata


class _FileSource:
    def __init__(self, path: str | os.PathLike[str]):
        self.path = os.fspath(path)
        self._fh = open(self.path, "rb")
        self.total_size: int | None = int(os.fstat(self._fh.fileno()).st_size)

    def read(self, offset: int, length: int) -> bytes:
        if offset < 0 or length < 0:
            raise PbxError(f"Invalid read range offset={offset}, length={length}")
        self._fh.seek(offset)
        return self._fh.read(length)

    def close(self) -> None:
        if not self._fh.closed:
            self._fh.close()


class _HttpRangeSource:
    def __init__(self, url: str, timeout: float = 60.0):
        self.url = url
        self.timeout = timeout
        self.total_size: int | None = None

    def read(self, offset: int, length: int) -> bytes:
        if offset < 0 or length < 0:
            raise PbxError(f"Invalid HTTP Range offset={offset}, length={length}")
        if length == 0:
            return b""
        req = urllib.request.Request(
            self.url,
            headers={"Range": f"bytes={offset}-{offset + length - 1}"},
        )
        with urllib.request.urlopen(req, timeout=self.timeout) as resp:
            cr = resp.headers.get("Content-Range", "")
            if "/" in cr:
                tot_s = cr.rsplit("/", 1)[1].strip()
                if tot_s.isdigit():
                    self.total_size = int(tot_s)
            return resp.read()

    def close(self) -> None:
        pass



def _validate_shard_table(
    t: dict[str, Any],
    expected_rows: int,
    label: str,
    *,
    other_dim: int,
    data_offset: int,
    file_length: int,
) -> tuple[list[int], int]:
    if not isinstance(t, dict):
        raise PbxError(f"{label} table must be a dict")
    starts_raw = t.get("start")
    if not isinstance(starts_raw, list) or len(starts_raw) < 1:
        raise PbxError(f"{label} table missing non-empty 'start' array")
    starts = [int(x) for x in starts_raw]
    if starts[0] != 0 or starts[-1] != expected_rows:
        raise PbxError(f"{label} table start boundaries [{starts[0]}, {starts[-1]}] do not partition [0, {expected_rows}]")
    n_shards = len(starts) - 1
    if expected_rows > 0 and n_shards > expected_rows:
        raise PbxError(f"{label} table has {n_shards} shards for {expected_rows} rows")
    for field in ("offset", "size", "raw", "values", "crc"):
        arr = t.get(field)
        if not isinstance(arr, list) or len(arr) != n_shards:
            raise PbxError(f"{label} table field {field!r} length mismatch (expected {n_shards})")
    width = int(t.get("index_width", 0))
    if width not in (2, 4):
        raise PbxError(f"{label} invalid index_width={width}")
    codec = int(t.get("codec", -1))
    if codec not in (CODEC_NONE, CODEC_ZSTD, CODEC_DEFLATE):
        raise PbxError(f"{label} unsupported codec={codec}")
    max_payload = max(0, int(file_length) - int(data_offset))
    total_raw = 0
    for i in range(n_shards):
        rows_i = int(starts[i + 1]) - int(starts[i])
        if rows_i <= 0:
            raise PbxError(f"{label} {i} range [{starts[i]}, {starts[i + 1]}) must be strictly increasing")
        off_i = int(t["offset"][i])
        comp_i = int(t["size"][i])
        raw_i = int(t["raw"][i])
        nnz_i = int(t["values"][i])
        if off_i < 0 or comp_i < 0 or raw_i < 0 or nnz_i < 0:
            raise PbxError(f"{label} {i} negative offset/size/raw/values ({off_i}, {comp_i}, {raw_i}, {nnz_i})")
        if off_i + comp_i > max_payload:
            raise PbxError(f"{label} {i} byte range [{data_offset + off_i}:{data_offset + off_i + comp_i}] exceeds file length {file_length}")
        # Exact wire-layout lower bound: 4*rows sizes + nnz*(width+1) gaps/codes must fit in raw_i
        if 4 * rows_i + nnz_i * (width + 1) > raw_i:
            raise PbxError(f"{label} {i} declared nnz={nnz_i} exceeds raw byte length {raw_i}")
        if nnz_i > rows_i * other_dim:
            raise PbxError(f"{label} {i} declared nnz={nnz_i} exceeds matrix capacity {rows_i}*{other_dim}")
        # Proven RFC-1951 deflate maximum expansion ceiling is 1,032:1 (raw_i <= 1032 * comp_i)
        if codec == CODEC_DEFLATE and raw_i > 1032 * comp_i:
            raise PbxError(f"{label} {i} raw size {raw_i} exceeds RFC-1951 1032x deflate ceiling for {comp_i} compressed bytes")
        # Proven RFC-8878 section 3.1.1.2.2 Zstandard block expansion ceiling is 32,768:1 (128 KiB / 4 B)
        if codec == CODEC_ZSTD and raw_i > 32768 * comp_i:
            raise PbxError(f"{label} {i} raw size {raw_i} exceeds RFC-8878 32768x zstd ceiling for {comp_i} compressed bytes")
        if codec == CODEC_NONE and raw_i != comp_i:
            raise PbxError(f"{label} {i} raw codec size mismatch ({raw_i} != {comp_i})")
        total_raw += raw_i
    if codec == CODEC_DEFLATE and total_raw > 1032 * max_payload:
        raise PbxError(f"{label} total raw size {total_raw} exceeds RFC-1951 1032x payload ceiling ({max_payload} bytes)")
    if codec == CODEC_ZSTD and total_raw > 32768 * max_payload:
        raise PbxError(f"{label} total raw size {total_raw} exceeds RFC-8878 32768x zstd payload ceiling ({max_payload} bytes)")
    if codec == CODEC_NONE and total_raw > max_payload:
        raise PbxError(f"{label} total raw size {total_raw} exceeds file payload ({max_payload} bytes)")
    return starts, n_shards

class PbxReader:
    """Lightweight reader for PBX v1 (.pbx) files and HTTP(S) Range URLs."""

    def __init__(self, source: str | os.PathLike[str]):
        s = os.fspath(source)
        self.path = s
        self._source = _HttpRangeSource(s) if s.lower().startswith(("http://", "https://")) else _FileSource(s)
        try:
            self._front = self._source.read(0, FRONT_READ)
            if len(self._front) < HEADER_LENGTH or self._front[:8] != MAGIC:
                raise PbxError(f"Not a PBX v1 file: {s}")
            h = HEADER.unpack(self._front[:HEADER_LENGTH])
            if (zlib.crc32(self._front[: HEADER_LENGTH - 4]) & 0xFFFFFFFF) != h[13]:
                raise PbxError("PBX header CRC-32 mismatch")
            self.version, self.flags, self.n_cells, self.n_genes = int(h[1]), int(h[3]), int(h[4]), int(h[5])
            if self.version != VERSION:
                raise PbxError(f"Unsupported PBX version {self.version} (expected {VERSION})")
            if self.n_cells < 0 or self.n_cells >= (1 << 31) or self.n_genes < 0 or self.n_genes >= (1 << 31):
                raise PbxError(f"PBX dimensions out of int32 range: n_cells={self.n_cells}, n_genes={self.n_genes}")
            dir_offset, dir_length, dir_raw, dir_crc = int(h[6]), int(h[7]), int(h[8]), int(h[9])
            self.data_offset, self.file_length, self.front_length = int(h[10]), int(h[11]), int(h[12])
            if self.file_length < HEADER_LENGTH:
                raise PbxError(f"PBX file_length {self.file_length} < header length {HEADER_LENGTH}")
            if self._source.total_size is not None and self._source.total_size < self.file_length:
                raise PbxError(f"Truncated PBX file: actual size {self._source.total_size} < header file_length {self.file_length}")
            if len(self._front) < min(self.file_length, FRONT_READ):
                raise PbxError(f"Truncated PBX front read: got {len(self._front)} < expected {min(self.file_length, FRONT_READ)}")
            if dir_offset < HEADER_LENGTH or dir_offset + dir_length > self.file_length:
                raise PbxError("PBX directory range out of file bounds")
            if self.data_offset > self.file_length:
                raise PbxError("PBX data_offset out of file bounds")
            packed = self._fetch(dir_offset, dir_length)
            if (zlib.crc32(packed) & 0xFFFFFFFF) != dir_crc:
                raise PbxError("PBX directory CRC-32 mismatch")
            self.directory: dict[str, Any] = json.loads(_decompress(packed, CODEC_DEFLATE, dir_raw))
            self.meta: dict[str, Any] = dict(self.directory.get("meta", {}))
            if "flow" in self.meta:
                self.meta.pop("flow", None)
            if isinstance(self.meta.get("tools"), dict) and "rheon" in self.meta["tools"]:
                t_clean = dict(self.meta["tools"])
                t_clean.pop("rheon", None)
                self.meta["tools"] = t_clean
            self.blocks: dict[str, dict[str, Any]] = {
                b["name"]: b
                for b in self.directory.get("blocks", [])
                if b["name"] not in HELD_BACK_BLOCKS
                and str(b["name"]).removeprefix("cell/") not in _HELD_BACK_OBS_COLS
                and not str(b.get("source", "")).startswith(_HELD_BACK_PREFIXES)
                and not str(b["name"]).removeprefix("cell/").startswith(_HELD_BACK_PREFIXES)
            }
            self._lut = np.zeros(256, np.float32)
            c = self.directory.get("counts")
            if c:
                d = np.frombuffer(base64.b64decode(c["dictionary"]), "<f4")
                if d.size > 256:
                    raise PbxError(f"PBX count dictionary length {d.size} exceeds 256")
                self._lut[: d.size] = d
        except Exception:
            self.close()
            raise

    def close(self) -> None:
        self._source.close()

    def __enter__(self) -> "PbxReader":
        return self

    def __exit__(self, *_: Any) -> None:
        self.close()

    def _fetch(self, offset: int, size: int) -> bytes:
        if offset < 0 or size < 0 or offset + size > self.file_length:
            raise PbxError(f"PBX read [{offset}:{offset + size}] exceeds file length {self.file_length}")
        if offset + size <= len(self._front):
            return self._front[offset : offset + size]
        out = self._source.read(offset, size)
        if len(out) != size:
            raise PbxError(f"Truncated PBX read at {offset}: wanted {size} bytes, got {len(out)}")
        return out

    def _read_block(self, name: str) -> dict[str, Any]:
        b = self.blocks[name]
        packed = self._fetch(self.data_offset + int(b["offset"]), int(b["size"]))
        if (zlib.crc32(packed) & 0xFFFFFFFF) != int(b["crc"]):
            raise PbxError(f"CRC-32 mismatch on block {name!r}")
        raw = _decompress(packed, int(b["codec"]), int(b["raw"]))
        return {a["name"]: _decode_array(raw, a) for a in b["arrays"]}

    @property
    def cell_columns(self) -> list[str]:
        return [n[5:] for n in self.blocks if n.startswith("cell/")]

    def gene_names(self) -> list[str]:
        if "gene/name" in self.blocks:
            out = list(next(iter(self._read_block("gene/name").values())))
            if len(out) != self.n_genes:
                raise PbxError(f"gene/name length {len(out)} != n_genes {self.n_genes}")
            return out
        return [f"gene_{i}" for i in range(self.n_genes)]

    def gene_ids(self) -> list[str]:
        if "gene/id" in self.blocks:
            out = list(next(iter(self._read_block("gene/id").values())))
            if len(out) != self.n_genes:
                raise PbxError(f"gene/id length {len(out)} != n_genes {self.n_genes}")
            return out
        return self.gene_names()

    def barcodes(self) -> list[str]:
        if "cell/barcode" in self.blocks:
            out = list(next(iter(self._read_block("cell/barcode").values())))
            if len(out) != self.n_cells:
                raise PbxError(f"cell/barcode length {len(out)} != n_cells {self.n_cells}")
            return out
        return [str(i) for i in range(self.n_cells)]

    def xy(self) -> np.ndarray | None:
        return next(iter(self._read_block("cell/xy").values())) if "cell/xy" in self.blocks else None

    def spatial(self) -> np.ndarray | None:
        return next(iter(self._read_block("cell/spatial").values())) if "cell/spatial" in self.blocks else None

    def latent(self) -> np.ndarray | None:
        return next(iter(self._read_block("latent").values())) if "latent" in self.blocks else None

    def cell_column(self, name: str) -> Any:
        key = f"cell/{name}"
        if key in HELD_BACK_BLOCKS or name.removeprefix("cell/") in _HELD_BACK_OBS_COLS or name.startswith(_HELD_BACK_PREFIXES):
            raise KeyError(f"Held-back column {name!r} is not exposed")
        b = self.blocks[key]
        arr = next(iter(self._read_block(b["name"]).values()))
        if "categories" in b:
            return _decode_categorical_codes(arr, b["categories"], name=key)
        return arr

    def iter_cell_chunks(self) -> Iterator[tuple[int, int, np.ndarray, np.ndarray, np.ndarray]]:
        """Yield `(row_start, row_end, indptr, indices, data)` CSR chunks over cells."""
        c = self.directory.get("counts")
        if not c or "cells" not in c:
            return
        t = c["cells"]
        starts, n_shards = _validate_shard_table(t, self.n_cells, "Cell chunk", other_dim=self.n_genes, data_offset=self.data_offset, file_length=self.file_length)
        width = int(t["index_width"])
        codec = int(t["codec"])
        for i in range(n_shards):
            a, b = int(starts[i]), int(starts[i + 1])
            if a < 0 or b < a or b > self.n_cells:
                raise PbxError(f"Cell chunk {i} row range [{a}, {b}) out of bounds for {self.n_cells}")
            packed = self._fetch(self.data_offset + int(t["offset"][i]), int(t["size"][i]))
            if (zlib.crc32(packed) & 0xFFFFFFFF) != int(t["crc"][i]):
                raise PbxError(f"CRC-32 mismatch on cell chunk {i}")
            raw = _decompress(packed, codec, int(t["raw"][i]))
            sizes, idx, vals = _decode_shard(raw, b - a, int(t["values"][i]), width, self._lut, axis_limit=self.n_genes)
            indptr = np.empty(b - a + 1, dtype=np.int64)
            indptr[0] = 0
            np.cumsum(sizes, dtype=np.int64, out=indptr[1:])
            yield a, b, indptr, idx.astype(np.int32, copy=False), vals

    def read_counts_csr(self, *, force_gene_fallback: bool = False):
        """Return full `(n_cells, n_genes)` float32 `scipy.sparse.csr_matrix`."""
        from scipy import sparse

        c = self.directory.get("counts")
        if not c:
            if self.n_cells > 0:
                if "cell/barcode" in self.blocks:
                    if len(self.barcodes()) != self.n_cells:
                        raise PbxError("PBX cell/barcode length does not match header n_cells")
                else:
                    max_payload = max(1, int(self.file_length) - int(self.data_offset))
                    if 4 * self.n_cells > 32768 * max_payload:
                        raise PbxError(f"PBX empty-counts header n_cells={self.n_cells} exceeds file payload capacity")
            return sparse.csr_matrix((self.n_cells, self.n_genes), dtype=np.float32)

        t_cells = c.get("cells")
        can_use_cells = (
            not force_gene_fallback
            and t_cells is not None
            and (int(t_cells["codec"]) != CODEC_ZSTD or _has_zstd())
        )
        if can_use_cells:
            _validate_shard_table(t_cells, self.n_cells, "Cell chunk", other_dim=self.n_genes, data_offset=self.data_offset, file_length=self.file_length)
            total_nnz = int(sum(int(v) for v in t_cells["values"]))
            cell_codec = int(t_cells["codec"])
            indptr = np.empty(self.n_cells + 1, dtype=np.int64)
            indptr[0] = 0
            if cell_codec == CODEC_ZSTD:
                idx_parts: list[np.ndarray] = []
                val_parts: list[np.ndarray] = []
                pos = 0
                for a, b, sub_ptr, sub_idx, sub_val in self.iter_cell_chunks():
                    nnz = sub_val.size
                    if pos + nnz > total_nnz:
                        raise PbxError("Cell chunks exceeded declared total nnz")
                    indptr[a + 1 : b + 1] = pos + sub_ptr[1:]
                    idx_parts.append(sub_idx)
                    val_parts.append(sub_val)
                    pos += nnz
                if pos != total_nnz:
                    raise PbxError(f"Cell chunks decoded {pos} nonzeros != declared {total_nnz}")
                indices = np.concatenate(idx_parts) if idx_parts else np.empty(0, dtype=np.int32)
                data = np.concatenate(val_parts) if val_parts else np.empty(0, dtype=np.float32)
                return sparse.csr_matrix((data, indices, indptr), shape=(self.n_cells, self.n_genes))
            indices = np.empty(total_nnz, dtype=np.int32)
            data = np.empty(total_nnz, dtype=np.float32)
            pos = 0
            for a, b, sub_ptr, sub_idx, sub_val in self.iter_cell_chunks():
                nnz = sub_val.size
                if pos + nnz > total_nnz:
                    raise PbxError("Cell chunks exceeded declared total nnz")
                indptr[a + 1 : b + 1] = pos + sub_ptr[1:]
                indices[pos : pos + nnz] = sub_idx
                data[pos : pos + nnz] = sub_val
                pos += nnz
            if pos != total_nnz:
                raise PbxError(f"Cell chunks decoded {pos} nonzeros != declared {total_nnz}")
            return sparse.csr_matrix((data, indices, indptr), shape=(self.n_cells, self.n_genes))

        # Pure-stdlib fallback via deflate-raw gene shards (zero external dependencies)
        t_genes = c.get("genes")
        if t_genes is None:
            raise PbxError("PBX counts has neither readable cell chunks nor gene shards")
        starts, n_shards = _validate_shard_table(t_genes, self.n_genes, "Gene shard", other_dim=self.n_cells, data_offset=self.data_offset, file_length=self.file_length)
        width = int(t_genes["index_width"])
        codec = int(t_genes["codec"])
        if codec == CODEC_ZSTD and not _has_zstd():
            raise PbxError("Reading Zstandard-compressed .pbx gene shards requires `zstandard` (or Python 3.14 `compression.zstd`)")
        total_nnz = int(sum(int(v) for v in t_genes["values"]))
        g_indptr = np.empty(self.n_genes + 1, dtype=np.int64)
        g_indptr[0] = 0
        if codec == CODEC_ZSTD:
            g_idx_parts: list[np.ndarray] = []
            g_val_parts: list[np.ndarray] = []
            pos = 0
            for i in range(n_shards):
                a, b = int(starts[i]), int(starts[i + 1])
                if a < 0 or b < a or b > self.n_genes:
                    raise PbxError(f"Gene shard {i} range [{a}, {b}) out of bounds for {self.n_genes}")
                packed = self._fetch(self.data_offset + int(t_genes["offset"][i]), int(t_genes["size"][i]))
                if (zlib.crc32(packed) & 0xFFFFFFFF) != int(t_genes["crc"][i]):
                    raise PbxError(f"CRC-32 mismatch on gene shard {i}")
                raw = _decompress(packed, codec, int(t_genes["raw"][i]))
                sizes, idx, vals = _decode_shard(raw, b - a, int(t_genes["values"][i]), width, self._lut, axis_limit=self.n_cells)
                nnz = vals.size
                np.cumsum(sizes, dtype=np.int64, out=g_indptr[a + 1 : b + 1])
                g_indptr[a + 1 : b + 1] += pos
                g_idx_parts.append(idx.astype(np.int32, copy=False))
                g_val_parts.append(vals)
                pos += nnz
            if pos != total_nnz:
                raise PbxError(f"Gene shards decoded {pos} nonzeros != declared {total_nnz}")
            g_indices = np.concatenate(g_idx_parts) if g_idx_parts else np.empty(0, dtype=np.int32)
            g_data = np.concatenate(g_val_parts) if g_val_parts else np.empty(0, dtype=np.float32)
            return sparse.csc_matrix((g_data, g_indices, g_indptr), shape=(self.n_cells, self.n_genes)).tocsr()
        g_indices = np.empty(total_nnz, dtype=np.int32)
        g_data = np.empty(total_nnz, dtype=np.float32)
        pos = 0
        for i in range(n_shards):
            a, b = int(starts[i]), int(starts[i + 1])
            if a < 0 or b < a or b > self.n_genes:
                raise PbxError(f"Gene shard {i} range [{a}, {b}) out of bounds for {self.n_genes}")
            packed = self._fetch(self.data_offset + int(t_genes["offset"][i]), int(t_genes["size"][i]))
            if (zlib.crc32(packed) & 0xFFFFFFFF) != int(t_genes["crc"][i]):
                raise PbxError(f"CRC-32 mismatch on gene shard {i}")
            raw = _decompress(packed, codec, int(t_genes["raw"][i]))
            sizes, idx, vals = _decode_shard(raw, b - a, int(t_genes["values"][i]), width, self._lut, axis_limit=self.n_cells)
            nnz = vals.size
            np.cumsum(sizes, dtype=np.int64, out=g_indptr[a + 1 : b + 1])
            g_indptr[a + 1 : b + 1] += pos
            g_indices[pos : pos + nnz] = idx.astype(np.int32, copy=False)
            g_data[pos : pos + nnz] = vals
            pos += nnz
        if pos != total_nnz:
            raise PbxError(f"Gene shards decoded {pos} nonzeros != declared {total_nnz}")
        return sparse.csc_matrix((g_data, g_indices, g_indptr), shape=(self.n_cells, self.n_genes)).tocsr()

    def to_dict(self, *, load_counts: bool = True) -> dict[str, Any]:
        """Return a plain dict `{X, obs, var, obsm, uns}` usable without `anndata` or `pandas`."""
        obs: dict[str, Any] = {}
        obsm: dict[str, np.ndarray] = {}
        for col in self.cell_columns:
            if col == "barcode":
                continue
            b = self.blocks[f"cell/{col}"]
            arr = next(iter(self._read_block(b["name"]).values()))
            if "categories" in b:
                obs[col] = _decode_categorical_codes(arr, b["categories"], name=b["name"])
            elif isinstance(arr, np.ndarray) and arr.ndim > 1:
                obsm["spatial" if col == "spatial" else f"X_{col}"] = arr
            else:
                if isinstance(arr, np.ndarray) and arr.shape[0] != self.n_cells:
                    raise PbxError(f"cell/{col} length {arr.shape[0]} != n_cells {self.n_cells}")
                obs[col] = arr
        lat = self.latent()
        if lat is not None:
            obsm["X_latent"] = lat
        var: dict[str, Any] = {"gene_name": self.gene_names(), "gene_id": self.gene_ids()}
        if "gene/svg" in self.blocks:
            b_svg = self.blocks["gene/svg"]
            svg = self._read_block("gene/svg")
            var["svg_qval"] = svg["qval"]
            cats = b_svg.get("categories")
            var["svg_category"] = (
                _decode_categorical_codes(svg["category"], cats, name="gene/svg") if cats else svg["category"]
            )
        return {
            "X": self.read_counts_csr() if load_counts else None,
            "barcodes": self.barcodes(),
            "obs": obs,
            "var": var,
            "obsm": obsm,
            "uns": {"pbx": dict(self.meta)},
            "shape": (self.n_cells, self.n_genes),
        }

    def to_anndata(self, *, load_counts: bool = True):
        """Materialize as an `anndata.AnnData` matching `panbiota_pbx.open_pbx().to_anndata()`."""
        import anndata as ad
        import pandas as pd

        obs: dict[str, Any] = {}
        obsm: dict[str, np.ndarray] = {}
        for col in self.cell_columns:
            if col == "barcode":
                continue
            b = self.blocks[f"cell/{col}"]
            arr = next(iter(self._read_block(b["name"]).values()))
            if "categories" in b:
                cats = b["categories"]
                if arr.size > 0 and (int(arr.min()) < 0 or int(arr.max()) >= len(cats)):
                    raise PbxError(f"{b['name']}: categorical code out of bounds [0, {len(cats)})")
                obs[col] = pd.Categorical.from_codes(arr, cats)
            elif isinstance(arr, np.ndarray) and arr.ndim > 1:
                obsm["spatial" if col == "spatial" else f"X_{col}"] = arr
            else:
                if isinstance(arr, np.ndarray) and arr.shape[0] != self.n_cells:
                    raise PbxError(f"cell/{col} length {arr.shape[0]} != n_cells {self.n_cells}")
                obs[col] = arr
        lat = self.latent()
        if lat is not None:
            obsm["X_latent"] = lat
        X = self.read_counts_csr() if load_counts else None
        a = ad.AnnData(
            X=X,
            obs=pd.DataFrame(obs, index=pd.Index(self.barcodes(), name="barcode")),
            var=pd.DataFrame({"gene_name": self.gene_names()}, index=pd.Index(self.gene_ids(), name="gene_id")),
            obsm=obsm,
        )
        if "gene/svg" in self.blocks:
            b_svg = self.blocks["gene/svg"]
            svg = self._read_block("gene/svg")
            a.var["svg_qval"] = svg["qval"]
            cats = b_svg.get("categories")
            if cats:
                codes = svg["category"]
                if codes.size > 0 and (int(codes.min()) < 0 or int(codes.max()) >= len(cats)):
                    raise PbxError(f"gene/svg: categorical code out of bounds [0, {len(cats)})")
                a.var["svg_category"] = pd.Categorical.from_codes(codes, cats)
            else:
                a.var["svg_category"] = pd.Categorical(svg["category"])
        a.uns["pbx"] = {k: v for k, v in self.meta.items() if isinstance(v, (str, int, float))}
        return _strip_held_back_anndata(a)


def _anndata_to_dict(ad_obj: Any, *, load_counts: bool) -> dict[str, Any]:
    ad_obj = _strip_held_back_anndata(ad_obj)
    return {
        "X": ad_obj.X if load_counts else None,
        "barcodes": [str(x) for x in ad_obj.obs_names],
        "obs": {c: np.asarray(ad_obj.obs[c]) for c in ad_obj.obs.columns},
        "var": {
            "gene_name": [str(x) for x in ad_obj.var["gene_name"]] if "gene_name" in ad_obj.var else [str(x) for x in ad_obj.var_names],
            "gene_id": [str(x) for x in ad_obj.var_names],
            **({
                k: np.asarray(ad_obj.var[k])
                for k in ("svg_qval", "svg_category")
                if k in ad_obj.var
            }),
        },
        "obsm": {k: np.asarray(v) for k, v in ad_obj.obsm.items()},
        "uns": {"pbx": dict(ad_obj.uns.get("pbx", {}))},
        "shape": tuple(ad_obj.shape),
    }


def _try_delegated_pbx(source: str | os.PathLike[str], *, as_anndata: bool, load_counts: bool):
    """Delegate to `panbiota_pbx.open_pbx` or `panbiota_atlas.PbxFile` when installed."""
    if not load_counts:
        return None
    s = os.fspath(source)
    try:
        from panbiota_pbx import open_pbx  # type: ignore
    except Exception:
        open_pbx = None
    if open_pbx is not None:
        try:
            f = open_pbx(s)
            try:
                if as_anndata:
                    return _strip_held_back_anndata(f.to_anndata())
                return _anndata_to_dict(f.to_anndata(), load_counts=load_counts)
            finally:
                if hasattr(f, "close"):
                    f.close()
        except Exception:
            pass
    try:
        from panbiota_atlas import PbxFile  # type: ignore
    except Exception:
        return None
    try:
        with PbxFile(s) as pf:
            ad_obj = _strip_held_back_anndata(pf.to_anndata(load_counts=load_counts))
            return ad_obj if as_anndata else _anndata_to_dict(ad_obj, load_counts=load_counts)
    except Exception:
        return None


def read_pbx(source: str | os.PathLike[str] | PbxReader, *, as_anndata: bool = False, load_counts: bool = True) -> Any:
    """Open a `.pbx` file, URL, or open `PbxReader` and return an `AnnData` (if `as_anndata=True`) or plain dict."""
    if isinstance(source, PbxReader):
        return source.to_anndata(load_counts=load_counts) if as_anndata else source.to_dict(load_counts=load_counts)
    delegated = _try_delegated_pbx(source, as_anndata=as_anndata, load_counts=load_counts)
    if delegated is not None:
        return delegated
    with PbxReader(source) as r:
        return r.to_anndata(load_counts=load_counts) if as_anndata else r.to_dict(load_counts=load_counts)


def load_pbx(source: str | os.PathLike[str] | PbxReader, *, as_anndata: bool = True, load_counts: bool = True) -> Any:
    """Load a `.pbx` file or HTTP(S) URL as an `AnnData` (default) or plain dict."""
    return read_pbx(source, as_anndata=as_anndata, load_counts=load_counts)


def round_pbx_counts(X):
    """Round fractional `.pbx` counts using `np.rint` (never `floor`/`astype(int)`), preserving NaNs."""
    from scipy import sparse

    if sparse.issparse(X):
        out = X.tocsr().copy()
        out.data = np.rint(out.data)
        out.eliminate_zeros()
        return out
    return np.rint(np.asarray(X))


def _shuffle(arr: np.ndarray) -> bytes:
    raw = np.ascontiguousarray(arr)
    w = raw.dtype.itemsize
    b = raw.view(np.uint8)
    if w == 1 or b.size == 0:
        return b.tobytes()
    return np.ascontiguousarray(b.reshape(-1, w).T).tobytes()


def _compress_deflate(raw: bytes) -> bytes:
    co = zlib.compressobj(level=6, method=zlib.DEFLATED, wbits=-15)
    return co.compress(raw) + co.flush()


def _compress_zstd_or_deflate(raw: bytes) -> tuple[bytes, int]:
    try:
        from compression import zstd as _py_zstd
        return _py_zstd.compress(raw), CODEC_ZSTD
    except Exception:
        pass
    try:
        import zstandard
        return zstandard.ZstdCompressor(level=3).compress(raw), CODEC_ZSTD
    except Exception:
        return _compress_deflate(raw), CODEC_DEFLATE


def _encode_shard(
    indptr: np.ndarray,
    indices: np.ndarray,
    data: np.ndarray,
    row_start: int,
    row_end: int,
    width: int,
    val_to_code: dict[int, int],
) -> tuple[bytes, int]:
    p0, p1 = int(indptr[row_start]), int(indptr[row_end])
    sizes = np.diff(indptr[row_start : row_end + 1]).astype("<u4", copy=False)
    idx_dt = np.dtype("<u2") if width == 2 else np.dtype("<u4")
    sub_idx = indices[p0:p1].astype(idx_dt, copy=False)
    sub_val = data[p0:p1].astype("<f4", copy=False)
    nnz = int(sub_val.size)
    if nnz > 0:
        gaps = np.empty(nnz, dtype=idx_dt)
        gaps[0] = sub_idx[0]
        if nnz > 1:
            gaps[1:] = sub_idx[1:] - sub_idx[:-1]
    else:
        gaps = np.empty(0, dtype=idx_dt)
    if nnz > 0 and val_to_code:
        bits = sub_val.view(np.dtype("<u4"))
        lut_items = sorted(val_to_code.items())
        lut_keys = np.fromiter((k for k, _ in lut_items), dtype=np.uint32, count=len(lut_items))
        lut_codes = np.fromiter((v for _, v in lut_items), dtype=np.uint8, count=len(lut_items))
        idx_pos = np.searchsorted(lut_keys, bits)
        hit = (idx_pos < lut_keys.size) & (lut_keys[np.minimum(idx_pos, lut_keys.size - 1)] == bits)
        codes = np.where(hit, lut_codes[np.minimum(idx_pos, lut_keys.size - 1)], np.uint8(ESCAPE)).astype(np.uint8, copy=False)
        escapes = sub_val[~hit].astype("<f4", copy=False)
    else:
        codes = np.full(nnz, ESCAPE, dtype=np.uint8)
        escapes = sub_val.astype("<f4", copy=False)
    parts = [_shuffle(sizes), _shuffle(gaps), codes.tobytes()]
    if escapes.size:
        parts.append(_shuffle(escapes))
    return b"".join(parts), nnz


def write_pbx(
    obj: Any,
    path: str | os.PathLike[str],
    *,
    barcodes: list[str] | None = None,
    gene_names: list[str] | None = None,
    gene_ids: list[str] | None = None,
    meta: dict[str, Any] | None = None,
) -> Path:
    """Write an `AnnData` or `(n_cells, n_genes)` sparse/dense count matrix to a standard PBX1 v1 `.pbx` file."""
    from scipy import sparse

    obs_extra: dict[str, np.ndarray] = {}
    meta_out: dict[str, Any] = {"modality": "rna", "matrix": "molecule counts"}
    if hasattr(obj, "X") and hasattr(obj, "obs") and hasattr(obj, "var"):
        X = sparse.csr_matrix(obj.X, dtype=np.float32)
        if barcodes is None:
            barcodes = [str(x) for x in obj.obs_names]
        if gene_ids is None:
            gene_ids = [str(x) for x in obj.var_names]
        if gene_names is None:
            gene_names = (
                [str(x) for x in obj.var["gene_name"]]
                if "gene_name" in obj.var
                else list(gene_ids)
            )
        for col in ("p_cell", "n_umis", "total_counts", "n_genes"):
            if col in obj.obs:
                arr = np.asarray(obj.obs[col])
                if np.issubdtype(arr.dtype, np.number):
                    obs_extra[col] = arr.astype("<f4" if np.issubdtype(arr.dtype, np.floating) else "<u4")
        if "is_cell" in obj.obs:
            obs_extra["is_cell"] = np.asarray(obj.obs["is_cell"], dtype=np.uint8)
        if isinstance(obj.uns.get("pbx"), dict):
            meta_out.update({k: v for k, v in obj.uns["pbx"].items() if isinstance(v, (str, int, float))})
    else:
        X = sparse.csr_matrix(obj, dtype=np.float32)
        n_c, n_g = X.shape
        if barcodes is None:
            barcodes = [str(i) for i in range(n_c)]
        if gene_ids is None:
            gene_ids = [f"gene_{i}" for i in range(n_g)]
        if gene_names is None:
            gene_names = list(gene_ids)
    if meta:
        meta_out.update(meta)

    X.sort_indices()
    X.eliminate_zeros()  # preserves NaNs since NaN != 0
    n_cells, n_genes = int(X.shape[0]), int(X.shape[1])
    if len(barcodes) != n_cells or len(gene_names) != n_genes or len(gene_ids) != n_genes:
        raise PbxError("barcodes / gene_names / gene_ids length mismatch with count matrix shape")
    for lbl, seq_items in (("barcodes", barcodes), ("gene_names", gene_names), ("gene_ids", gene_ids)):
        for it in seq_items:
            if "\n" in it or "\r" in it:
                raise PbxError(f"{lbl} entries must not contain newline or carriage-return characters")

    if X.nnz > 0:
        uniq_bits, cnts = np.unique(X.data.astype("<f4", copy=False).view(np.dtype("<u4")), return_counts=True)
        order = np.argsort(-cnts, kind="mergesort")[:255]
        dict_bits = uniq_bits[order]
        dict_f32 = dict_bits.view("<f4")
        val_to_code = {int(b): i for i, b in enumerate(dict_bits)}
    else:
        dict_f32 = np.empty(0, dtype="<f4")
        val_to_code = {}

    data_chunks: list[bytes] = []
    cur_off = 0

    def _append_aligned(packed: bytes) -> tuple[int, int, int]:
        nonlocal cur_off
        pad = (-cur_off) & 7
        if pad:
            data_chunks.append(b"\x00" * pad)
            cur_off += pad
        off = cur_off
        data_chunks.append(packed)
        cur_off += len(packed)
        return off, len(packed), zlib.crc32(packed) & 0xFFFFFFFF

    blocks: list[dict[str, Any]] = []

    def _add_utf8_block(name: str, arr_name: str, items: list[str]) -> None:
        raw = "\n".join(items).encode("utf-8") if items else b""
        packed = _compress_deflate(raw)
        off, sz, crc = _append_aligned(packed)
        blocks.append({
            "name": name, "type": "column", "codec": CODEC_DEFLATE,
            "offset": off, "size": sz, "raw": len(raw), "crc": crc,
            "arrays": [{"name": arr_name, "dtype": "utf8", "shape": [len(items)], "at": 0, "bytes": len(raw)}],
        })

    _add_utf8_block("cell/barcode", "barcode", barcodes)
    for col, arr in obs_extra.items():
        dt_tag = "f32" if arr.dtype == np.dtype("<f4") else ("u32" if arr.dtype == np.dtype("<u4") else "u8")
        raw = _shuffle(arr) if dt_tag != "u8" else arr.tobytes()
        packed = _compress_deflate(raw)
        off, sz, crc = _append_aligned(packed)
        a_spec: dict[str, Any] = {"name": col, "dtype": dt_tag, "shape": [n_cells], "at": 0, "bytes": len(raw)}
        if dt_tag != "u8":
            a_spec["filter"] = "shuffle"
        blocks.append({
            "name": f"cell/{col}", "type": "column", "codec": CODEC_DEFLATE,
            "offset": off, "size": sz, "raw": len(raw), "crc": crc,
            "arrays": [a_spec],
        })
    _add_utf8_block("gene/name", "name", gene_names)
    if gene_ids != gene_names:
        _add_utf8_block("gene/id", "id", gene_ids)

    front_data_end = cur_off

    Xc = X.tocsc()
    Xc.sort_indices()
    g_width = 2 if n_cells <= 65536 else 4
    g_starts, g_offs, g_sizes, g_raws, g_vals, g_crcs = [0], [], [], [], [], []
    i = 0
    while i < n_genes:
        j = i + 1
        nnz_acc = int(Xc.indptr[j] - Xc.indptr[i])
        while j < n_genes and (j - i) < 64:
            nxt = int(Xc.indptr[j + 1] - Xc.indptr[j])
            if nnz_acc + nxt > 65536:
                break
            nnz_acc += nxt
            j += 1
        raw, nnz = _encode_shard(Xc.indptr, Xc.indices, Xc.data, i, j, g_width, val_to_code)
        packed = _compress_deflate(raw)
        off, sz, crc = _append_aligned(packed)
        g_starts.append(j); g_offs.append(off); g_sizes.append(sz); g_raws.append(len(raw)); g_vals.append(nnz); g_crcs.append(crc)
        i = j

    c_width = 2 if n_genes <= 65536 else 4
    c_starts, c_offs, c_sizes, c_raws, c_vals, c_crcs = [0], [], [], [], [], []
    c_codec = CODEC_ZSTD if _has_zstd() else CODEC_DEFLATE
    i = 0
    while i < n_cells:
        j = i + 1
        nnz_acc = int(X.indptr[j] - X.indptr[i])
        while j < n_cells and (j - i) < 2048:
            nxt = int(X.indptr[j + 1] - X.indptr[j])
            if nnz_acc + nxt > 1048576:
                break
            nnz_acc += nxt
            j += 1
        raw, nnz = _encode_shard(X.indptr, X.indices, X.data, i, j, c_width, val_to_code)
        if c_codec == CODEC_ZSTD:
            packed, used_codec = _compress_zstd_or_deflate(raw)
            c_codec = used_codec
        else:
            packed = _compress_deflate(raw)
        off, sz, crc = _append_aligned(packed)
        c_starts.append(j); c_offs.append(off); c_sizes.append(sz); c_raws.append(len(raw)); c_vals.append(nnz); c_crcs.append(crc)
        i = j

    directory = {
        "format": "pbx",
        "version": VERSION,
        "meta": meta_out,
        "blocks": blocks,
        "counts": {
            "dictionary": base64.b64encode(dict_f32.tobytes()).decode("ascii"),
            "escape": ESCAPE,
            "genes": {"codec": CODEC_DEFLATE, "index_width": g_width, "start": g_starts, "offset": g_offs, "size": g_sizes, "raw": g_raws, "values": g_vals, "crc": g_crcs},
            "cells": {"codec": c_codec, "index_width": c_width, "start": c_starts, "offset": c_offs, "size": c_sizes, "raw": c_raws, "values": c_vals, "crc": c_crcs},
        },
    }
    dir_raw = json.dumps(directory, separators=(",", ":")).encode("utf-8")
    dir_packed = _compress_deflate(dir_raw)
    dir_crc = zlib.crc32(dir_packed) & 0xFFFFFFFF
    dir_offset = HEADER_LENGTH
    dir_end = dir_offset + len(dir_packed)
    pad_data = (-dir_end) & 7
    data_offset = dir_end + pad_data
    file_length = data_offset + cur_off
    front_length = data_offset + front_data_end

    hdr_wo_crc = struct.pack(
        "<8sHHIQIIIIIIQI",
        MAGIC, VERSION, HEADER_LENGTH, 0,
        n_cells, n_genes,
        dir_offset, len(dir_packed), len(dir_raw), dir_crc,
        data_offset, file_length, front_length,
    )
    hdr_crc = zlib.crc32(hdr_wo_crc) & 0xFFFFFFFF
    header = hdr_wo_crc + struct.pack("<I", hdr_crc)

    out_path = Path(path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "wb") as fh:
        fh.write(header)
        fh.write(dir_packed)
        if pad_data:
            fh.write(b"\x00" * pad_data)
        for ch in data_chunks:
            fh.write(ch)
    return out_path
