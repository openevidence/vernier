"""What a count matrix drops, kept beside it: splice junctions and 3' ends by cell, counts of reads that name one gene alone,
where unspliced reads lie in their gene, and what lies outside of genes. Written by `save_sidecar`, read by `read_sidecar`.

One file, `<prefix>.sidecar`: 8 bytes ``VRNSIDE1``, the length of a JSON header (uint64, little-endian), the header, and the
compressed blocks of the columns. A column is an array of integers or float32; it is stored as the difference of neighbours
where the header says ``delta``, with the bytes of its elements grouped by significance (``shuffle``), in blocks of 2^20
elements, each a Zstandard frame of its own, or a zlib stream where no Zstandard module was installed when it was written.
Blocks do not depend on the number of threads: the same input gives the same bytes.
"""
from __future__ import annotations

import ctypes
import hashlib
import io
import json
import os
import zlib
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

MAGIC = b"VRNSIDE1"
SUFFIX = ".sidecar"
FORMAT_VERSION = 1
_BLOCK = 1 << 20
_LEVEL = 6
_TABLES = ("ends", "links", "unique")
_STRANDS = np.array([0, 1, -1], dtype=np.int8)


def _zstd():
    """(name, compress, decompress) of the Zstandard module at hand, or None."""
    try:
        import zstandard
        return ("zstd", lambda b: zstandard.ZstdCompressor(level=_LEVEL).compress(b), lambda b: zstandard.ZstdDecompressor().decompress(b))
    except ImportError:
        pass
    try:
        from compression import zstd  # Python 3.14
        return ("zstd", lambda b: zstd.compress(b, _LEVEL), zstd.decompress)
    except ImportError:
        return None


def _codec(name: str | None = None):
    z = _zstd() if name in (None, "zstd") else None
    if z is not None:
        return z
    if name == "zstd":
        raise ImportError("This sidecar is compressed with Zstandard: pip install zstandard")
    return ("zlib", lambda b: zlib.compress(b, _LEVEL), zlib.decompress)


def sidecar_path(prefix: str | Path) -> Path:
    """The file of a sidecar: a folder holds `vernier.sidecar`, any other name gets the ending `.sidecar` unless it has it."""
    p = Path(prefix)
    if str(prefix).endswith(("/", os.sep)) or p.is_dir():
        return p / f"vernier{SUFFIX}"
    return p if p.name.endswith(SUFFIX) else p.with_name(p.name + SUFFIX)


def _smallest(a: np.ndarray) -> np.ndarray:
    if a.dtype.kind == "f" or a.size == 0:
        return a
    lo, hi = int(a.min()), int(a.max())
    for t in ((np.uint8, np.uint16, np.uint32, np.uint64) if lo >= 0 else (np.int8, np.int16, np.int32, np.int64)):
        if np.iinfo(t).min <= lo and hi <= np.iinfo(t).max:
            return a.astype(t, copy=False)
    return a


def _pack(a: np.ndarray, compress) -> bytes:
    raw = np.ascontiguousarray(a).view(np.uint8).reshape(-1, a.dtype.itemsize)
    return compress(raw.T.tobytes() if a.dtype.itemsize > 1 else raw.tobytes())


def _unpack(b: bytes, dtype: np.dtype, n: int, decompress) -> np.ndarray:
    raw = np.frombuffer(decompress(b), dtype=np.uint8)
    if raw.size != n * dtype.itemsize:
        raise ValueError("Corrupt sidecar: a block has the wrong length")
    return raw.reshape(dtype.itemsize, n).T.copy().view(dtype).reshape(n) if dtype.itemsize > 1 else raw.view(dtype)


@dataclass
class Sidecar:
    """Tables of a sidecar. Positions are 0-based; a strand is that of the transcript (1, -1, or 0: not known); counts are
    molecules, or reads where the library has no UMIs. `barcode_idx` is the row of the `.h5ad` written with it.

    junctions      barcode_idx, chrom_id, start, end, strand, umi_count: introns [start, end) crossed by a cell's molecules
    cleavage       barcode_idx, chrom_id, pos_bin24, strand, untemplated_polyA_flag, umi_count: the 3' end of each molecule,
                   as its base divided by 24. With the flag, a poly(A) tail that the genome does not hold follows the end;
                   without it, the end is only where the read stops. Libraries without UMIs keep flagged ends alone.
    unique_counts  cells x genes: molecules that name one gene alone, before any are shared out among several
    intronic_bins  genes x 10: unspliced molecules by tenth of their gene, from its 5' end, over the whole library
    intergenic     chrom_id, pos_bin24, strand, is_antisense, untemplated_polyA_flag, multi_locus, umi_count: molecules outside
                   of every gene of their strand, over the whole library; is_antisense: a gene lies on the other strand
    internal       for Smart-seq3 alone: `junctions`, `cleavage`, `unique_counts` and `intronic_bins` of its reads without UMI

    A read that fits another place of the genome equally well adds to no table but `intergenic`, where it is marked.
    `retained` marks the barcodes that have rows in the tables by cell.
    """

    barcodes: np.ndarray
    chrom_names: list[str]
    chrom_lengths: np.ndarray
    gene_ids: np.ndarray
    retained: np.ndarray
    junctions: Any
    cleavage: Any
    unique_counts: Any
    intronic_bins: np.ndarray
    intergenic: Any
    internal: dict[str, Any] | None = None
    meta: dict[str, Any] = field(default_factory=dict)


def _native_tables(native) -> tuple[dict, dict[str, np.ndarray]]:
    """Copy the arrays of the last sidecar out of a NativeIndex, and free them there."""
    lib, h = native._lib, native._h
    raw = lib.vernier_sidecar_info(h).decode()
    if not raw:
        raise RuntimeError("VERNIER native error: the sidecar asked for was not made")
    info = json.loads(raw)

    def get(name: str, dtype) -> np.ndarray:
        p, n, width = ctypes.c_void_p(), ctypes.c_uint64(), ctypes.c_int()
        if not lib.vernier_sidecar_array(h, name.encode(), ctypes.byref(p), ctypes.byref(n), ctypes.byref(width)):
            raise RuntimeError(f"VERNIER native error: no sidecar array {name!r}")
        dt = np.dtype(dtype)
        assert dt.itemsize == width.value, name
        if n.value == 0:
            return np.zeros(0, dt)
        return np.frombuffer((ctypes.c_char * (n.value * dt.itemsize)).from_address(p.value), dtype=dt).copy()

    out = {k: get(k, t) for k, t in (
        ("junction_chrom", np.uint32), ("junction_strand", np.uint32), ("junction_start", np.uint64), ("junction_end", np.uint64),
        ("outside_keys", np.uint64), ("outside_counts", np.uint32), ("first_bin", np.uint64), ("kept", np.uint8), ("depth", np.uint32),
        ("chroms", np.uint8))}
    for part in range(int(info["parts"])):
        out[f"{part}.intron"] = get(f"{part}.intron", np.uint32)
        for table in _TABLES:
            for k, t in (("key", np.uint64), ("cells", np.uint32), ("gap", np.uint32), ("count", np.float32 if table == "unique" else np.uint32)):
                out[f"{part}.{table}.{k}"] = get(f"{part}.{table}.{k}", t)
    lib.vernier_sidecar_end(h)
    return info, out


def _columns(info: dict, t: dict[str, np.ndarray], barcodes, gene_ids):
    """(name, array, delta) of every column of the file.

    The tables by cell are stored by key (3' end, junction or gene): the keys, how many barcodes have each, and those barcodes
    as steps from one to the next, in the order of `depth`, deepest first. Most counts are 1: `one` holds a bit for each row
    that says so, and `count` the others.
    """
    yield "retained", np.packbits(t["kept"]), False
    yield "depth", t["depth"], False
    yield "barcodes", np.frombuffer("\n".join(map(str, barcodes)).encode(), np.uint8), False
    yield "gene_ids", np.frombuffer("\n".join(map(str, gene_ids)).encode(), np.uint8), False
    yield "chroms", t["chroms"], False
    yield "first_bin", t["first_bin"], True
    for part in range(int(info["parts"])):
        yield f"{part}.intron", t[f"{part}.intron"], False
        for table in _TABLES:
            x = f"{part}.{table}"
            yield f"{x}.key", t[f"{x}.key"], True
            yield f"{x}.cells", t[f"{x}.cells"], False
            yield f"{x}.gap", t[f"{x}.gap"], False
            one = t[f"{x}.count"] == 1
            more = t[f"{x}.count"][~one]
            yield f"{x}.one", np.packbits(one), False
            yield f"{x}.count", more.astype(np.uint32) if more.dtype.kind == "f" and np.array_equal(more, np.rint(more)) else more, False
    yield "junction.chrom", t["junction_chrom"], True
    yield "junction.start", t["junction_start"], True
    yield "junction.length", t["junction_end"] - t["junction_start"], False
    yield "junction.strand", t["junction_strand"], False
    yield "outside.bin", t["outside_keys"] >> np.uint64(5), True
    yield "outside.flags", t["outside_keys"] & np.uint64(31), False
    yield "outside.count", t["outside_counts"], False


def write_sidecar(prefix: str | Path, info: dict, tables: dict[str, np.ndarray], *, barcodes, gene_ids, extra: dict | None = None,
                  n_threads: int = 0) -> Path:
    """Write the arrays of `_native_tables` as a sidecar file and return its path."""
    path = sidecar_path(prefix)
    path.parent.mkdir(parents=True, exist_ok=True)
    codec, compress, _ = _codec()
    header: dict[str, Any] = {"format": FORMAT_VERSION, "codec": codec, "n_obs": len(barcodes), "columns": [],
                              "obs_names_sha256": hashlib.sha256("\n".join(map(str, barcodes)).encode()).hexdigest(), **info, **(extra or {})}
    content = hashlib.sha256()
    body = io.BytesIO()
    # The OpenMP workers of the mapping before stay alive, one less than `n_threads`. This thread waits while the pool works, so four
    # more keep the process at `n_threads` + 4.
    threads = max(1, min(n_threads or os.cpu_count() or 1, 4))
    with ThreadPoolExecutor(threads) as pool:
        for name, a, delta in _columns(info, tables, barcodes, gene_ids):
            if delta:
                a = np.diff(a.astype(np.int64), prepend=np.int64(0))
            a = _smallest(a)
            a = a.astype(a.dtype.newbyteorder("<"), copy=False)
            content.update(f"{name}:{a.dtype.str}:{a.size}:{int(delta)}\n".encode())
            content.update(np.ascontiguousarray(a).data)
            blocks = list(pool.map(lambda at: _pack(a[at:at + _BLOCK], compress), range(0, a.size, _BLOCK)))
            header["columns"].append({"name": name, "dtype": a.dtype.str, "n": int(a.size), "delta": bool(delta), "at": body.tell(), "bytes": [len(b) for b in blocks]})
            for b in blocks:
                body.write(b)
    header["content_sha256"] = content.hexdigest()           # of the columns before compression: the same for either codec
    head = json.dumps(header, sort_keys=True, separators=(",", ":")).encode()
    tmp = path.with_name(f"{path.name}.tmp.{os.getpid()}")
    try:
        with tmp.open("wb") as f:
            f.write(MAGIC)
            f.write(len(head).to_bytes(8, "little"))
            f.write(head)
            f.write(body.getbuffer())
        os.replace(tmp, path)
    finally:
        tmp.unlink(missing_ok=True)
    return path


def read_sidecar(prefix: str | Path) -> Sidecar:
    """Read the sidecar written with `save_sidecar=prefix` (or a `.sidecar` file) into a `Sidecar`."""
    import pandas as pd
    import scipy.sparse as sp

    path = Path(prefix)
    if not path.is_file():
        path = sidecar_path(prefix)
    with path.open("rb") as f:
        magic = f.read(8)
        if magic == b"VRNVSC01":
            raise ValueError(f"{path} is the sidecar of one lane before merging: use `vernier merge --save-sidecar` on its .vsh")
        if magic != MAGIC:
            raise ValueError(f"Not a VERNIER sidecar: {path}")
        head = json.loads(f.read(int.from_bytes(f.read(8), "little")))
        body = f.read()
    if head["format"] != FORMAT_VERSION:
        raise ValueError(f"{path} has sidecar format {head['format']}; this version of VERNIER reads {FORMAT_VERSION}")
    _, _, decompress = _codec(head["codec"])
    content = hashlib.sha256()

    def load(name: str, c: dict) -> np.ndarray:
        dt, at, out = np.dtype(c["dtype"]), c["at"], []
        for i, size in enumerate(c["bytes"]):
            out.append(_unpack(body[at:at + size], dt, min(_BLOCK, c["n"] - i * _BLOCK), decompress))
            at += size
        a = np.concatenate(out) if out else np.zeros(0, dt)
        content.update(f"{name}:{a.dtype.str}:{a.size}:{int(c['delta'])}\n".encode())
        content.update(np.ascontiguousarray(a).data)
        return np.cumsum(a, dtype=np.int64) if c["delta"] else a

    col = {c["name"]: load(c["name"], c) for c in head["columns"]}
    if content.hexdigest() != head["content_sha256"]:
        raise ValueError(f"Corrupt sidecar (checksum mismatch): {path}")
    return _assemble(head, col, pd, sp)


def _assemble(head, col, pd, sp) -> Sidecar:
    def lines(name):
        s = col[name].tobytes().decode()
        return s.split("\n") if s else []

    chroms = [x.split("\t") for x in lines("chroms") if x]
    first_bin, bin_size = col["first_bin"], int(head["bin"])
    genes, n_obs = np.array(lines("gene_ids"), dtype=object), int(head["n_obs"])

    def place(bins):
        chrom = np.searchsorted(first_bin, bins, side="right") - 1
        return chrom.astype(np.int32), (bins - first_bin[chrom]).astype(np.int64)

    depth = col["depth"].astype(np.int64)
    by_depth = np.argsort(-depth, kind="stable")

    def table(name: str):
        """Barcode, key and count of its rows, by barcode and then by key."""
        cells = col[f"{name}.cells"].astype(np.int64)
        step = np.cumsum(col[f"{name}.gap"], dtype=np.int64)
        first = np.cumsum(cells) - cells                      # where each key's rows begin: the steps restart there
        before = np.concatenate([[0], step])[first]
        barcode = by_depth[step - np.repeat(before, cells)]
        one = np.unpackbits(col[f"{name}.one"], count=barcode.size).astype(bool)
        count = np.ones(barcode.size, dtype=np.float32 if col[f"{name}.count"].dtype.kind == "f" else np.int64)
        count[~one] = col[f"{name}.count"]
        order = np.argsort(barcode, kind="stable")
        return barcode[order], np.repeat(col[f"{name}.key"], cells)[order], count[order]

    def part(p: int) -> dict[str, Any]:
        cell, j, n = table(f"{p}.links")
        junctions = pd.DataFrame({
            "barcode_idx": cell, "chrom_id": junction_chrom[j], "start": junction_start[j], "end": junction_end[j],
            "strand": junction_strand[j], "umi_count": n})
        cell, key, n = table(f"{p}.ends")
        chrom, pos = place(key >> 3)
        cleavage = pd.DataFrame({
            "barcode_idx": cell, "chrom_id": chrom, "pos_bin24": pos, "strand": _STRANDS[(key >> 1) & 3],
            "untemplated_polyA_flag": (key & 1).astype(bool), "umi_count": n})
        cell, gene, n = table(f"{p}.unique")
        unique = sp.csr_matrix((n.astype(np.float32), gene.astype(np.int32), np.concatenate([[0], np.cumsum(np.bincount(cell, minlength=n_obs))])),
                               shape=(n_obs, genes.size))
        return {"junctions": junctions, "cleavage": cleavage, "unique_counts": unique, "intronic_bins": col[f"{p}.intron"].astype(np.uint32).reshape(-1, 10)}

    junction_chrom, junction_start = col["junction.chrom"].astype(np.int32), col["junction.start"].astype(np.int64)
    junction_end, junction_strand = junction_start + col["junction.length"].astype(np.int64), _STRANDS[col["junction.strand"]]
    chrom, pos = place(col["outside.bin"])
    flags = col["outside.flags"]
    intergenic = pd.DataFrame({
        "chrom_id": chrom, "pos_bin24": pos, "strand": _STRANDS[(flags >> 3) & 3], "is_antisense": (flags & 4) != 0,
        "untemplated_polyA_flag": (flags & 2) != 0, "multi_locus": (flags & 1) != 0, "umi_count": col["outside.count"].astype(np.int64)})
    assert bin_size == 24
    return Sidecar(
        barcodes=np.array(lines("barcodes"), dtype=object), chrom_names=[c[0] for c in chroms],
        chrom_lengths=np.array([int(c[1]) for c in chroms], dtype=np.int64), gene_ids=genes, retained=np.unpackbits(col["retained"], count=n_obs).astype(bool),
        intergenic=intergenic, internal=part(1) if int(head["parts"]) > 1 else None,
        meta={k: v for k, v in head.items() if k != "columns"}, **part(0))
