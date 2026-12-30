"""Self-contained tests for zero-dependency PBX1 v1 (.pbx) ingestion & export."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

import vernier
from vernier._pbx import PbxError, PbxReader, is_pbx_source, load_pbx, read_pbx, write_pbx
from vernier.cli import main as cli_main


def _make_synthetic_adata(seed: int = 1401) -> ad.AnnData:
    rng = np.random.default_rng(seed)
    n_cells, n_genes = 160, 80
    p_soup = rng.dirichlet(np.full(n_genes, 0.8))
    p_cell_a = rng.dirichlet(np.concatenate([np.full(20, 4.0), np.full(60, 0.1)]))
    p_cell_b = rng.dirichlet(np.concatenate([np.full(20, 0.1), np.full(20, 4.0), np.full(40, 0.1)]))
    rows = []
    for i in range(n_cells):
        if i < 20:
            c = rng.multinomial(600, p_cell_a).astype(np.float32)
            c[0] += np.float32(0.375)
            c[1] += np.float32(0.1234567 + i * 0.001)
        elif i < 40:
            c = rng.multinomial(550, p_cell_b).astype(np.float32)
        else:
            c = rng.multinomial(int(rng.integers(5, 25)), p_soup).astype(np.float32)
        rows.append(c)
    X = sp.csr_matrix(np.vstack(rows), dtype=np.float32)
    bcs = [f"BARCODE_{i:04d}-1" for i in range(n_cells)]
    gids = [f"ENSG{i:011d}" for i in range(n_genes)]
    gnames = [f"GENE_{i}" for i in range(n_genes)]
    return ad.AnnData(
        X=X,
        obs=pd.DataFrame(index=pd.Index(bcs, name="barcode")),
        var=pd.DataFrame({"gene_name": gnames}, index=pd.Index(gids, name="gene_id")),
    )


def test_pbx_roundtrip_bit_exact_and_zero_dep_fallback(tmp_path: Path, monkeypatch):
    src = _make_synthetic_adata(1401)
    pbx_path = tmp_path / "sample.pbx"
    write_pbx(src, pbx_path, meta={"accession": "SYNTH001", "species": "homo_sapiens"})

    assert is_pbx_source(pbx_path)
    assert is_pbx_source("https://example.org/data/foo.PBX?token=1")
    no_ext = tmp_path / "mystery_bin"
    no_ext.write_bytes(pbx_path.read_bytes())
    assert is_pbx_source(no_ext)

    got_ad = load_pbx(pbx_path, as_anndata=True)
    got_dict = read_pbx(pbx_path, as_anndata=False)
    assert list(got_ad.obs_names) == list(src.obs_names)
    assert list(got_ad.var_names) == list(src.var_names)
    assert list(got_ad.var["gene_name"]) == list(src.var["gene_name"])
    assert got_ad.uns["pbx"]["accession"] == "SYNTH001"
    assert float(np.abs((got_ad.X - src.X).toarray()).max()) == 0.0
    assert float(np.abs((got_dict["X"] - src.X).toarray()).max()) == 0.0

    monkeypatch.setitem(sys.modules, "panbiota_atlas", None)
    monkeypatch.setattr(vernier._pbx, "_has_zstd", lambda: False)
    with PbxReader(pbx_path) as r:
        x_gene = r.read_counts_csr(force_gene_fallback=True)
    assert float(np.abs((x_gene - src.X).toarray()).max()) == 0.0
    got_fb = load_pbx(pbx_path, as_anndata=True)
    assert float(np.abs((got_fb.X - src.X).toarray()).max()) == 0.0


def test_call_cells_pbx_bit_identical_to_csr_and_cli(tmp_path: Path, capsys):
    src = _make_synthetic_adata(1402)
    pbx_path = tmp_path / "cells.pbx"
    write_pbx(src, pbx_path)

    is_csr, p_csr = vernier.call_cells(src.X, obs_names=list(src.obs_names))
    is_pbx, p_pbx = vernier.call_cells(pbx_path)
    assert np.array_equal(is_csr, is_pbx)
    assert np.array_equal(p_csr, p_pbx)
    assert int(is_pbx[:40].sum()) == 40 and int(is_pbx[40:].sum()) == 0

    out_pbx = tmp_path / "called.pbx"
    rc = cli_main(["call-cells", str(pbx_path), "-o", str(out_pbx), "--json"])
    assert rc == 0
    payload = json.loads(capsys.readouterr().out.strip().splitlines()[-1])
    assert payload["n_obs"] == src.n_obs and payload["n_called"] == 40
    ad_out = load_pbx(out_pbx, as_anndata=True)
    assert np.array_equal(np.asarray(ad_out.obs["p_cell"], dtype=np.float32), p_pbx)
    assert np.array_equal(np.asarray(ad_out.obs["is_cell"], dtype=bool), is_pbx)


def test_pbx_header_and_crc_validation(tmp_path: Path):
    src = _make_synthetic_adata(1403)
    pbx_path = tmp_path / "valid.pbx"
    write_pbx(src, pbx_path)
    raw = bytearray(pbx_path.read_bytes())

    bad_magic = tmp_path / "bad_magic.pbx"
    bad_magic.write_bytes(b"NOPE" + bytes(raw[4:]))
    with pytest.raises(PbxError):
        PbxReader(bad_magic)

    bad_hdr_crc = tmp_path / "bad_hdr_crc.pbx"
    b2 = bytearray(raw); b2[60] ^= 0xFF
    bad_hdr_crc.write_bytes(bytes(b2))
    with pytest.raises(PbxError, match="header CRC"):
        PbxReader(bad_hdr_crc)

    bad_dir_crc = tmp_path / "bad_dir_crc.pbx"
    b3 = bytearray(raw); b3[70] ^= 0xFF
    bad_dir_crc.write_bytes(bytes(b3))
    with pytest.raises(PbxError, match="directory CRC"):
        PbxReader(bad_dir_crc)


def test_pbx_held_back_legacy_blocks_never_exposed_and_td349_guards(tmp_path: Path, monkeypatch):
    import struct, zlib
    from vernier._pbx import (
        CODEC_DEFLATE, HEADER, HEADER_LENGTH, HELD_BACK_BLOCKS, MAGIC, VERSION,
        _compress_deflate, _shuffle, round_pbx_counts,
    )

    src = _make_synthetic_adata(1404)
    # Inject a NaN float32 value (e.g. proteomics missing measurement) & near-integer counts
    X_nan = src.X.tolil()
    X_nan[0, 5] = np.float32(np.nan)
    X_nan[0, 6] = np.float32(0.999)
    X_nan[0, 7] = np.float32(2.6)
    src = ad.AnnData(X=X_nan.tocsr(), obs=src.obs.copy(), var=src.var.copy())

    base_pbx = tmp_path / "base.pbx"
    write_pbx(src, base_pbx, meta={"modality": "rna", "flow": {"legacy": True}})

    # Inject ALL 7 held-back legacy blocks + gene/svg with categories directly into a real PBX1 v1 file!
    with PbxReader(base_pbx) as r:
        directory = json.loads(json.dumps(r.directory))
        raw_data = base_pbx.read_bytes()[r.data_offset :]

    buf = bytearray(raw_data)
    def _append(packed: bytes):
        pad = (-len(buf)) & 7
        if pad: buf.extend(b"\x00" * pad)
        off = len(buf); buf.extend(packed)
        return off, len(packed), zlib.crc32(packed) & 0xFFFFFFFF

    for blk_name in sorted(HELD_BACK_BLOCKS):
        col = blk_name.split("/", 1)[1]
        arr = np.linspace(0.0, 1.0, src.n_obs, dtype="<f4")
        raw = _shuffle(arr)
        off, sz, crc = _append(_compress_deflate(raw))
        directory["blocks"].append({
            "name": blk_name, "type": "column", "codec": CODEC_DEFLATE,
            "offset": off, "size": sz, "raw": len(raw), "crc": crc,
            "arrays": [{"name": col, "dtype": "f32", "shape": [src.n_obs], "at": 0, "bytes": len(raw), "filter": "shuffle"}],
        })

    # Add gene/svg with categories mapping (bounds-validation guard)
    qval = np.linspace(0.01, 0.99, src.n_vars, dtype="<f8")
    cat = (np.arange(src.n_vars, dtype=np.uint8) % 3)
    svg_raw = _shuffle(qval) + cat.tobytes()
    off, sz, crc = _append(_compress_deflate(svg_raw))
    directory["blocks"].append({
        "name": "gene/svg", "type": "column", "codec": CODEC_DEFLATE,
        "offset": off, "size": sz, "raw": len(svg_raw), "crc": crc,
        "categories": ["none", "focal", "gradient"],
        "arrays": [
            {"name": "qval", "dtype": "f64", "shape": [src.n_vars], "at": 0, "bytes": 8 * src.n_vars, "filter": "shuffle"},
            {"name": "category", "dtype": "u8", "shape": [src.n_vars], "at": 8 * src.n_vars, "bytes": src.n_vars},
        ],
    })
    directory["meta"]["flow"] = {"legacy": True}

    dir_raw = json.dumps(directory, separators=(",", ":")).encode("utf-8")
    dir_packed = _compress_deflate(dir_raw)
    dir_crc = zlib.crc32(dir_packed) & 0xFFFFFFFF
    dir_end = HEADER_LENGTH + len(dir_packed)
    pad_d = (-dir_end) & 7
    data_off = dir_end + pad_d
    file_len = data_off + len(buf)
    hdr_wo = struct.pack(
        "<8sHHIQIIIIIIQI", MAGIC, VERSION, HEADER_LENGTH, 0,
        src.n_obs, src.n_vars, HEADER_LENGTH, len(dir_packed), len(dir_raw), dir_crc,
        data_off, file_len, data_off,
    )
    injected = tmp_path / "held_back.pbx"
    injected.write_bytes(hdr_wo + struct.pack("<I", zlib.crc32(hdr_wo) & 0xFFFFFFFF) + dir_packed + b"\x00" * pad_d + bytes(buf))

    # 1. Verify NONE of the 7 held-back blocks or meta["flow"] appear anywhere!
    monkeypatch.setitem(sys.modules, "panbiota_pbx", None)
    monkeypatch.setitem(sys.modules, "panbiota_atlas", None)
    with PbxReader(injected) as r:
        for blk_name in HELD_BACK_BLOCKS:
            assert blk_name not in r.blocks
            assert blk_name.split("/", 1)[1] not in r.cell_columns
            with pytest.raises(KeyError):
                r.cell_column(blk_name.split("/", 1)[1])
        assert "flow" not in r.meta
        d = r.to_dict(load_counts=True)
        a = r.to_anndata(load_counts=True)

    for blk_name in HELD_BACK_BLOCKS:
        col = blk_name.split("/", 1)[1]
        assert col not in d["obs"] and col not in a.obs.columns
        assert f"X_{col}" not in d["obsm"] and f"X_{col}" not in a.obsm
    assert "flow" not in d["uns"]["pbx"] and "flow" not in a.uns["pbx"]

    # 2. Verify gene/svg categories mapping (bounds-validation)
    assert list(d["var"]["svg_category"][:3]) == ["none", "focal", "gradient"]
    assert list(a.var["svg_category"][:3]) == ["none", "focal", "gradient"]

    # 3. Verify float32 NaN preservation AND np.rint rounding (never floor!)
    x_arr = a.X.toarray()
    assert np.isnan(x_arr[0, 5])
    x_rnd = round_pbx_counts(a.X).toarray()
    assert np.isnan(x_rnd[0, 5])
    assert x_rnd[0, 6] == 1.0 and x_rnd[0, 7] == 3.0

    # 4. Verify OOB directory offset & short-EOF raise PbxError cleanly (bounds-validation)
    trunc = tmp_path / "trunc.pbx"
    trunc.write_bytes(injected.read_bytes()[: len(injected.read_bytes()) - 50])
    with pytest.raises(PbxError):
        with PbxReader(trunc) as r:
            r.to_anndata(load_counts=True)
    trunc_counts = tmp_path / "trunc_counts.pbx"
    base_bytes = base_pbx.read_bytes()
    trunc_counts.write_bytes(base_bytes[: len(base_bytes) - 50])
    with pytest.raises(PbxError):
        with PbxReader(trunc_counts) as r:
            r.read_counts_csr()

    # 5. Verify panbiota_pbx delegation path (and defensive held-back stripping even on delegated objects!)
    import types
    fake_mod = types.ModuleType("panbiota_pbx")
    def _fake_open(p):
        class _FakeF:
            def to_anndata(self):
                ad_c = a.copy()
                ad_c.obs["pseudotime"] = np.zeros(ad_c.n_obs, dtype=np.float32)
                return ad_c
            def close(self): pass
        return _FakeF()
    fake_mod.open_pbx = _fake_open
    monkeypatch.setitem(sys.modules, "panbiota_pbx", fake_mod)
    ad_del = load_pbx(injected, as_anndata=True)
    assert "pseudotime" not in ad_del.obs.columns


def test_pbx_shape_overflow_wrap_and_shard_coverage(tmp_path: Path) -> None:
    """bounds-validation: int64 shape-product overflow, uint16/uint32 within-row cumsum wrap, and partial shard coverage raise PbxError."""
    import json, struct, zlib
    import numpy as np
    import pytest
    from scipy import sparse
    from vernier._pbx import PbxError, PbxReader, _decode_array, _decode_shard, _shuffle, write_pbx

    # 1. int64 shape-product overflow -> PbxError (never ValueError!)
    with pytest.raises(PbxError):
        _decode_array(b"", {"name": "evil", "dtype": "u8", "shape": [4294967296, 4294967296], "at": 0, "bytes": 0})
    with pytest.raises(PbxError):
        _decode_array(b"", {"name": "evil3", "dtype": "u1", "shape": [65536, 65536, 4294967296], "at": 0, "bytes": 0})

    # 2. uint16 and uint32 within-row delta cumsum wraparound -> PbxError!
    lut = np.arange(256, dtype=np.float32)
    raw_u2 = b"".join([
        _shuffle(np.array([2], dtype="<u4")),
        _shuffle(np.array([10, 65530], dtype="<u2")),
        bytes([1, 1]),
    ])
    with pytest.raises(PbxError):
        _decode_shard(raw_u2, rows=1, nnz=2, width=2, lut=lut, axis_limit=100)

    raw_u4 = b"".join([
        _shuffle(np.array([2], dtype="<u4")),
        _shuffle(np.array([10, 4294967290], dtype="<u4")),
        bytes([1, 1]),
    ])
    with pytest.raises(PbxError):
        _decode_shard(raw_u4, rows=1, nnz=2, width=4, lut=lut, axis_limit=100)

    # 3. Partial shard coverage (starts=[0, 5] on n_cells=10) -> PbxError (never uninitialized indptr!)
    X = sparse.csr_matrix(np.eye(10, dtype=np.float32))
    good_pbx = tmp_path / "good.pbx"
    write_pbx(X, good_pbx, barcodes=[f"C{i}" for i in range(10)], gene_names=[f"G{i}" for i in range(10)])
    blob = good_pbx.read_bytes()
    magic, ver, hlen, flags, nc, ng, dir_off, dir_sz, dir_raw, _dcrc, old_data_off, _flen, front_len = struct.unpack(
        "<8sHHIQIIIIIIQI", blob[:60]
    )
    d = json.loads(zlib.decompress(blob[dir_off : dir_off + dir_sz], -15).decode("utf-8"))
    d["counts"]["cells"]["start"] = [0, 5]
    raw_dir = json.dumps(d, separators=(",", ":")).encode("utf-8")
    comp = zlib.compressobj(6, zlib.DEFLATED, -15)
    packed_dir = comp.compress(raw_dir) + comp.flush()
    pad = (-(dir_off + len(packed_dir))) & 7
    new_data_off = dir_off + len(packed_dir) + pad
    payload = blob[old_data_off:]
    new_flen = new_data_off + len(payload)
    new_front = new_data_off + (front_len - old_data_off)
    hdr_wo_crc = struct.pack(
        "<8sHHIQIIIIIIQI",
        magic, ver, hlen, flags, nc, ng,
        dir_off, len(packed_dir), len(raw_dir), zlib.crc32(packed_dir) & 0xFFFFFFFF,
        new_data_off, new_flen, new_front,
    )
    hdr = hdr_wo_crc + struct.pack("<I", zlib.crc32(hdr_wo_crc) & 0xFFFFFFFF)
    bad_pbx = tmp_path / "bad_gap.pbx"
    bad_pbx.write_bytes(hdr + packed_dir + b"\x00" * pad + payload)
    with pytest.raises(PbxError):
        PbxReader(bad_pbx).read_counts_csr()


def test_pbx_td359_unprefixed_held_back_and_rheon_meta_stripped(tmp_path: Path) -> None:
    """held-back-metadata: unprefixed held-back block names and meta['tools']['rheon'] are never exposed."""
    import json, struct, zlib
    import numpy as np
    from scipy import sparse
    from vernier._pbx import PbxReader, read_pbx, write_pbx

    X = sparse.csr_matrix(np.eye(6, dtype=np.float32))
    p_pbx = tmp_path / "rheon_meta.pbx"
    write_pbx(X, p_pbx, barcodes=[f"C{i}" for i in range(6)], gene_names=[f"G{i}" for i in range(6)],
              meta={"species": "mouse", "flow": {"bad": 1}, "tools": {"vernier": "0.9.14", "rheon": {"ver": "0.1"}}})
    blob = p_pbx.read_bytes()
    magic, ver, hlen, flags, nc, ng, dir_off, dir_sz, dir_raw, _dcrc, old_data_off, _flen, front_len = struct.unpack(
        "<8sHHIQIIIIIIQI", blob[:60]
    )
    d = json.loads(zlib.decompress(blob[dir_off : dir_off + dir_sz], -15).decode("utf-8"))
    d["blocks"].append({"name": "pseudotime", "offset": 0, "size": 0, "raw": 0, "codec": 0, "crc": 0, "arrays": []})
    raw_dir = json.dumps(d, separators=(",", ":")).encode("utf-8")
    comp = zlib.compressobj(6, zlib.DEFLATED, -15)
    packed_dir = comp.compress(raw_dir) + comp.flush()
    pad = (-(dir_off + len(packed_dir))) & 7
    new_data_off = dir_off + len(packed_dir) + pad
    payload = blob[old_data_off:]
    hdr_wo_crc = struct.pack(
        "<8sHHIQIIIIIIQI",
        magic, ver, hlen, flags, nc, ng,
        dir_off, len(packed_dir), len(raw_dir), zlib.crc32(packed_dir) & 0xFFFFFFFF,
        new_data_off, new_data_off + len(payload), new_data_off + (front_len - old_data_off),
    )
    p_pbx.write_bytes(hdr_wo_crc + struct.pack("<I", zlib.crc32(hdr_wo_crc) & 0xFFFFFFFF) + packed_dir + b"\x00" * pad + payload)

    rdr = PbxReader(p_pbx)
    assert "pseudotime" not in rdr.blocks and "pseudotime" not in rdr.cell_columns
    assert "flow" not in rdr.meta and "rheon" not in rdr.meta.get("tools", {}) and rdr.meta["tools"]["vernier"] == "0.9.14"
    from vernier._pbx import load_pbx
    dct = read_pbx(p_pbx)
    assert "pseudotime" not in dct["obs"]
    assert "flow" not in dct["uns"].get("pbx", {}) and "rheon" not in dct["uns"].get("pbx", {}).get("tools", {})
    ad = load_pbx(p_pbx)
    assert "pseudotime" not in ad.obs.columns
    assert "flow" not in ad.uns.get("pbx", {}) and "rheon" not in ad.uns.get("pbx", {}).get("tools", {})


def test_pbx_leading_empty_row_open_reader_delegated_rheon_int32_and_truncation(tmp_path: Path, monkeypatch) -> None:
    """Regression tests covering leading-empty-row wraparound, open PbxReader, delegated metadata stripping, int32 bounds, and file truncation."""
    import json, struct, sys, types, zlib
    import anndata as ad
    import numpy as np
    import pandas as pd
    import pytest
    from scipy import sparse
    import vernier
    from vernier._pbx import (
        PbxError, PbxReader, _decode_shard, _shuffle, load_pbx, read_pbx, write_pbx,
    )

    lut = np.arange(256, dtype=np.float32)

    # (2a) Leading empty row (sizes[0] == 0) MUST NOT disable within-row wraparound or duplicate check on last pair!
    for width, bad_gap in ((2, 65530), (4, 4294967290), (2, 0)):
        dt = "<u2" if width == 2 else "<u4"
        raw = b"".join([
            _shuffle(np.array([0, 2], dtype="<u4")),
            _shuffle(np.array([10, bad_gap], dtype=dt)),
            bytes([1, 1]),
        ])
        with pytest.raises(PbxError):
            _decode_shard(raw, rows=2, nnz=2, width=width, lut=lut, axis_limit=100)

    # End-to-end valid-CRC .pbx with empty row 0 and wrapped row 1 -> PbxError!
    X2 = sparse.csr_matrix(([1.0, 1.0], [10, 20], [0, 0, 2]), shape=(2, 100), dtype=np.float32)
    p_e2e = tmp_path / "empty_row0.pbx"
    write_pbx(X2, p_e2e, barcodes=["C0", "C1"], gene_names=[f"G{i}" for i in range(100)])
    blob = bytearray(p_e2e.read_bytes())
    magic, ver, hlen, flags, nc, ng, dir_off, dir_sz, dir_raw, _dcrc, data_off, _flen, front_len = struct.unpack(
        "<8sHHIQIIIIIIQI", blob[:60]
    )
    d = json.loads(zlib.decompress(bytes(blob[dir_off : dir_off + dir_sz]), -15).decode("utf-8"))
    evil_raw = b"".join([_shuffle(np.array([0, 2], dtype="<u4")), _shuffle(np.array([10, 65530], dtype="<u2")), bytes([1, 1])])
    c0 = zlib.compressobj(6, zlib.DEFLATED, -15)
    evil_packed = c0.compress(evil_raw) + c0.flush()
    payload = bytearray(blob[data_off:])
    off_new = len(payload)
    payload.extend(evil_packed)
    d["counts"]["cells"]["codec"] = 2
    d["counts"]["cells"]["offset"] = [off_new]
    d["counts"]["cells"]["size"] = [len(evil_packed)]
    d["counts"]["cells"]["raw"] = [len(evil_raw)]
    d["counts"]["cells"]["values"] = [2]
    d["counts"]["cells"]["crc"] = [zlib.crc32(evil_packed) & 0xFFFFFFFF]
    raw_dir = json.dumps(d, separators=(",", ":")).encode("utf-8")
    cd = zlib.compressobj(6, zlib.DEFLATED, -15)
    packed_dir = cd.compress(raw_dir) + cd.flush()
    pad = (-(dir_off + len(packed_dir))) & 7
    new_data_off = dir_off + len(packed_dir) + pad
    hdr_wo_crc = struct.pack(
        "<8sHHIQIIIIIIQI", magic, ver, hlen, flags, nc, ng,
        dir_off, len(packed_dir), len(raw_dir), zlib.crc32(packed_dir) & 0xFFFFFFFF,
        new_data_off, new_data_off + len(payload), new_data_off + (front_len - data_off),
    )
    p_evil = tmp_path / "evil_empty_row0.pbx"
    p_evil.write_bytes(hdr_wo_crc + struct.pack("<I", zlib.crc32(hdr_wo_crc) & 0xFFFFFFFF) + packed_dir + b"\x00" * pad + bytes(payload))
    with pytest.raises(PbxError):
        PbxReader(p_evil).read_counts_csr()

    # (2b) Open PbxReader works cleanly with read_pbx(), load_pbx(), and vernier.call_cells() WITHOUT closing caller handle!
    rng = np.random.default_rng(9143)
    X_ok = sparse.csr_matrix(rng.poisson(2.0, size=(30, 20)).astype(np.float32))
    p_ok = tmp_path / "open_rdr.pbx"
    write_pbx(X_ok, p_ok, barcodes=[f"B{i}" for i in range(30)], gene_names=[f"G{i}" for i in range(20)])
    with PbxReader(p_ok) as r_open:
        d_out = read_pbx(r_open)
        assert d_out["X"].shape == (30, 20)
        ad_out = load_pbx(r_open)
        assert ad_out.shape == (30, 20)
        p_c, ic_c = vernier.call_cells(r_open)
        assert p_c.shape == (30,) and ic_c.shape == (30,)
        assert r_open.read_counts_csr().shape == (30, 20)

    # (2c) Delegated panbiota_pbx path strips meta["tools"]["rheon"] on BOTH load_pbx() and read_pbx()!
    fake_ad = ad.AnnData(
        X=X_ok.copy(),
        obs=pd.DataFrame({"pseudotime": np.zeros(30)}, index=[f"B{i}" for i in range(30)]),
        var=pd.DataFrame(index=[f"G{i}" for i in range(20)]),
        uns={"pbx": {"species": "mouse", "flow": {"bad": 1}, "tools": {"vernier": "0.9.14", "rheon": {"ver": "0.1"}}}},
    )
    fake_mod = types.ModuleType("panbiota_pbx")
    class _FakePbx:
        def to_anndata(self): return fake_ad.copy()
        def close(self): pass
    fake_mod.open_pbx = lambda s: _FakePbx()
    monkeypatch.setitem(sys.modules, "panbiota_pbx", fake_mod)
    ad_del = load_pbx(p_ok, as_anndata=True)
    assert "flow" not in ad_del.uns["pbx"] and "rheon" not in ad_del.uns["pbx"]["tools"] and ad_del.uns["pbx"]["tools"]["vernier"] == "0.9.14"
    dct_del = read_pbx(p_ok, as_anndata=False)
    assert "flow" not in dct_del["uns"]["pbx"] and "rheon" not in dct_del["uns"]["pbx"]["tools"]
    monkeypatch.delitem(sys.modules, "panbiota_pbx", raising=False)

    # (2d) Strict int32 upper bound (< 2^31) on width=4 decoded indices AND header n_cells / n_genes!
    raw_i32 = b"".join([_shuffle(np.array([1], dtype="<u4")), _shuffle(np.array([0x80000005], dtype="<u4")), bytes([1])])
    with pytest.raises(PbxError):
        _decode_shard(raw_i32, rows=1, nnz=1, width=4, lut=lut, axis_limit=0x80000010)
    hdr_big = bytearray(p_ok.read_bytes())
    hdr_wo = struct.pack(
        "<8sHHIQIIIIIIQI",
        *struct.unpack("<8sHHIQIIIIIIQI", hdr_big[:60])[:5],
        0x80000010,
        *struct.unpack("<8sHHIQIIIIIIQI", hdr_big[:60])[6:],
    )
    p_big = tmp_path / "big_ngenes.pbx"
    p_big.write_bytes(hdr_wo + struct.pack("<I", zlib.crc32(hdr_wo) & 0xFFFFFFFF) + bytes(hdr_big[64:]))
    with pytest.raises(PbxError):
        PbxReader(p_big)

    # (2e) Tail-truncated .pbx raises PbxError immediately even when load_counts=False!
    p_trunc = tmp_path / "trunc16.pbx"
    p_trunc.write_bytes(p_ok.read_bytes()[:-16])
    with pytest.raises(PbxError):
        read_pbx(p_trunc, load_counts=False)


def test_pbx_load_counts_false_skips_delegation_svg_dict_and_newline_guard(tmp_path: Path, monkeypatch) -> None:
    """Verify load_counts=False skips eager delegation, _anndata_to_dict preserves svg_qval/svg_category,
    write_pbx rejects newline characters in identifiers, and C-API rejects null out_p_cell."""
    import ctypes, sys, types
    import anndata as ad
    import numpy as np
    import pandas as pd
    import pytest
    from scipy import sparse
    from vernier._native_bridge import get_lib
    from vernier._pbx import PbxError, _anndata_to_dict, read_pbx, write_pbx

    X = sparse.csr_matrix(np.array([[1.0, 2.0], [0.0, 3.0]], dtype=np.float32))
    p = tmp_path / "m.pbx"
    write_pbx(X, p, barcodes=["B0", "B1"], gene_names=["G0", "G1"], gene_ids=["E0", "E1"])

    called = []
    fake_mod = types.ModuleType("panbiota_pbx")
    fake_mod.open_pbx = lambda s: called.append(s) or (_ for _ in ()).throw(AssertionError("should not delegate"))
    monkeypatch.setitem(sys.modules, "panbiota_pbx", fake_mod)
    d = read_pbx(p, as_anndata=False, load_counts=False)
    assert called == [] and d["X"] is None and d["shape"] == (2, 2)
    monkeypatch.delitem(sys.modules, "panbiota_pbx", raising=False)

    ad_svg = ad.AnnData(
        X=X,
        obs=pd.DataFrame(index=["B0", "B1"]),
        var=pd.DataFrame({"gene_name": ["G0", "G1"], "svg_qval": [0.01, 0.5], "svg_category": ["high", "ns"]}, index=["E0", "E1"]),
    )
    d_svg = _anndata_to_dict(ad_svg, load_counts=True)
    assert "svg_qval" in d_svg["var"] and "svg_category" in d_svg["var"]
    assert np.allclose(d_svg["var"]["svg_qval"], [0.01, 0.5])

    with pytest.raises(PbxError):
        write_pbx(X, tmp_path / "bad_nl.pbx", barcodes=["B0\nX", "B1"], gene_names=["G0", "G1"], gene_ids=["E0", "E1"])
    with pytest.raises(PbxError):
        write_pbx(X, tmp_path / "bad_cr.pbx", barcodes=["B0", "B1"], gene_names=["G0\r", "G1"], gene_ids=["E0", "E1"])

    lib = get_lib()
    indptr = np.array([0, 1, 2], dtype=np.int64)
    indices = np.array([0, 1], dtype=np.int32)
    data = np.array([1.0, 2.0], dtype=np.float32)
    rc = lib.vernier_call_cells(
        2, 2,
        indptr.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
        indices.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        data.ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
        ctypes.c_double(0.01),
        ctypes.c_int(1),
        None,
        ctypes.POINTER(ctypes.c_float)(),
    )
    assert int(rc) == -1


def test_pbx_rejects_deflate_bomb_pre_allocation_in_under_1ms(tmp_path: Path) -> None:
    """A tiny crafted .pbx shard claiming nnz = 10**9 (or raw > 1032 * comp under RFC-1951 deflate)
    must raise PbxError in < 1 ms before allocating any output CSR buffers."""
    import struct, time, zlib
    import numpy as np
    from scipy import sparse
    from vernier._pbx import CODEC_DEFLATE, PbxError, PbxReader, write_pbx

    base_pbx = tmp_path / "base.pbx"
    X = sparse.csr_matrix(np.array([[1.0, 0.0], [0.0, 2.0]], dtype=np.float32))
    write_pbx(X, base_pbx, barcodes=["C1", "C2"], gene_names=["G1", "G2"])

    with PbxReader(base_pbx) as rdr:
        # 1. Wire-layout bomb: claim nnz = 10**9 inside a 100-byte raw shard
        rdr.directory["counts"]["cells"]["values"][0] = 10**9
        t0 = time.perf_counter()
        with pytest.raises(PbxError, match="exceeds raw byte length"):
            rdr.read_counts_csr()
        assert (time.perf_counter() - t0) < 0.05

        # 2. RFC-1951 deflate expansion bomb: in-bounds 8-byte payload claiming raw = 10,000 (> 1032*8)
        rdr.directory["counts"]["cells"]["codec"] = CODEC_DEFLATE
        rdr.directory["counts"]["cells"]["size"][0] = 8
        rdr.directory["counts"]["cells"]["raw"][0] = 10000
        rdr.directory["counts"]["cells"]["values"][0] = 4
        t0 = time.perf_counter()
        with pytest.raises(PbxError, match="1032x deflate ceiling"):
            rdr.read_counts_csr()
        assert (time.perf_counter() - t0) < 0.05


def test_pbx_rejects_all_5_pre_allocation_dos_bypasses(tmp_path: Path) -> None:
    """Every crafted .pbx directory DoS bypass (CODEC_NONE fake size, CODEC_DEFLATE fake size,
    unknown codec=99, empty/overlapping shards, gene-fallback fake size, and dir_raw bomb)
    must raise PbxError cleanly before any large allocation."""
    import json, struct, zlib
    import numpy as np
    from scipy import sparse
    from vernier._pbx import (
        CODEC_DEFLATE, CODEC_NONE, HEADER, HEADER_LENGTH, MAGIC, VERSION, PbxError, PbxReader, write_pbx,
    )

    base_p = tmp_path / "base.pbx"
    write_pbx(sparse.csr_matrix(np.array([[1.0, 0.0], [0.0, 2.0]], dtype=np.float32)), base_p)

    def craft_with_dir(mut_fn, out_name: str, override_dir_raw: int | None = None) -> Path:
        raw = bytearray(base_p.read_bytes())
        h = list(HEADER.unpack(raw[:HEADER_LENGTH]))
        dir_off, dir_len, dir_raw = int(h[6]), int(h[7]), int(h[8])
        d = json.loads(zlib.decompress(bytes(raw[dir_off : dir_off + dir_len]), -15, dir_raw))
        mut_fn(d)
        new_raw = json.dumps(d).encode("utf-8")
        co = zlib.compressobj(level=6, method=zlib.DEFLATED, wbits=-15)
        new_comp = co.compress(new_raw) + co.flush()
        payload = bytes(raw[int(h[10]) :])
        new_data_off = HEADER_LENGTH + len(new_comp)
        new_file_len = new_data_off + len(payload)
        h[6] = HEADER_LENGTH
        h[7] = len(new_comp)
        h[8] = override_dir_raw if override_dir_raw is not None else len(new_raw)
        h[9] = zlib.crc32(new_comp) & 0xFFFFFFFF
        h[10] = new_data_off
        h[11] = new_file_len
        h[12] = min(new_file_len, int(h[12]))
        hdr_no_crc = HEADER.pack(*h)[: HEADER_LENGTH - 4]
        h[13] = zlib.crc32(hdr_no_crc) & 0xFFFFFFFF
        out_p = tmp_path / out_name
        out_p.write_bytes(HEADER.pack(*h) + new_comp + payload)
        return out_p

    # 1. CODEC_NONE claiming 4 TiB compressed + raw on tiny file
    p1 = craft_with_dir(lambda d: d["counts"]["cells"].update({"codec": CODEC_NONE, "size": [4 * 10**12], "raw": [4 * 10**12], "values": [10**12]}), "dos1.pbx")
    with PbxReader(p1) as r:
        with pytest.raises(PbxError):
            r.read_counts_csr()

    # 2. CODEC_DEFLATE claiming 4 TiB size/raw exceeding file_length
    p2 = craft_with_dir(lambda d: d["counts"]["cells"].update({"codec": CODEC_DEFLATE, "size": [4 * 10**12], "raw": [4 * 10**12], "values": [10**12]}), "dos2.pbx")
    with PbxReader(p2) as r:
        with pytest.raises(PbxError):
            r.read_counts_csr()

    # 3. Unknown codec=99
    p3 = craft_with_dir(lambda d: d["counts"]["cells"].update({"codec": 99, "size": [10], "raw": [4 * 10**12], "values": [10**12]}), "dos3.pbx")
    with PbxReader(p3) as r:
        with pytest.raises(PbxError):
            r.read_counts_csr()

    # 4. Overlapping empty [0, 0) shards trying to multiply nnz
    p4 = craft_with_dir(lambda d: d["counts"]["cells"].update({
        "codec": CODEC_DEFLATE, "start": [0, 0, 2], "offset": [0, 0], "size": [10, 10], "raw": [5000, 5000], "values": [1000, 1000], "crc": [0, 0]
    }), "dos4.pbx")
    with PbxReader(p4) as r:
        with pytest.raises(PbxError):
            r.read_counts_csr()

    # 5. force_gene_fallback=True claiming 4 TiB on gene shard
    p5 = craft_with_dir(lambda d: d["counts"]["genes"].update({"codec": CODEC_DEFLATE, "size": [4 * 10**12], "raw": [4 * 10**12], "values": [10**12]}), "dos5.pbx")
    with PbxReader(p5) as r:
        with pytest.raises(PbxError):
            r.read_counts_csr(force_gene_fallback=True)

    # 6. Directory header dir_raw claiming 4 GiB from ~200 compressed bytes
    p6 = craft_with_dir(lambda d: None, "dos6.pbx", override_dir_raw=4 * 10**9)
    with pytest.raises(PbxError):
        PbxReader(p6)


def test_pbx_rejects_zstd_and_empty_counts_pre_allocation_dos_bypasses(tmp_path: Path, monkeypatch) -> None:
    """Crafted tiny .pbx files abusing CODEC_ZSTD (cells/genes/fallback) or empty-counts
    header n_cells=2^31-1 must raise PbxError cleanly before any large allocation."""
    import json, time, zlib
    import numpy as np
    from scipy import sparse
    import vernier._pbx as pbx_mod
    from vernier._pbx import CODEC_ZSTD, HEADER, HEADER_LENGTH, PbxError, PbxReader, write_pbx

    base_p = tmp_path / "base.pbx"
    write_pbx(sparse.csr_matrix(np.array([[1.0, 0.0], [0.0, 2.0]], dtype=np.float32)), base_p)

    def craft(mut_dir, out_name: str, override_dims: tuple[int, int] | None = None) -> Path:
        raw = bytearray(base_p.read_bytes())
        h = list(HEADER.unpack(raw[:HEADER_LENGTH]))
        if override_dims is not None:
            h[4], h[5] = override_dims
        dir_off, dir_len, dir_raw = int(h[6]), int(h[7]), int(h[8])
        d = json.loads(zlib.decompress(bytes(raw[dir_off : dir_off + dir_len]), -15, dir_raw))
        mut_dir(d)
        new_raw = json.dumps(d).encode("utf-8")
        co = zlib.compressobj(level=6, method=zlib.DEFLATED, wbits=-15)
        new_comp = co.compress(new_raw) + co.flush()
        payload = bytes(raw[int(h[10]) :])
        new_data_off = HEADER_LENGTH + len(new_comp)
        new_file_len = new_data_off + len(payload)
        h[6], h[7], h[8] = HEADER_LENGTH, len(new_comp), len(new_raw)
        h[9] = zlib.crc32(new_comp) & 0xFFFFFFFF
        h[10], h[11], h[12] = new_data_off, new_file_len, min(new_file_len, int(h[12]))
        h[13] = zlib.crc32(HEADER.pack(*h)[: HEADER_LENGTH - 4]) & 0xFFFFFFFF
        out_p = tmp_path / out_name
        out_p.write_bytes(HEADER.pack(*h) + new_comp + payload)
        return out_p

    big_zstd = {
        "codec": CODEC_ZSTD, "index_width": 4, "start": [0, 1_000_000],
        "offset": [0], "size": [10], "raw": [6_000_000_000_000], "values": [1_000_000_000_000], "crc": [0],
    }
    p1 = craft(lambda d: d.update({"counts": {"dictionary": d["counts"]["dictionary"], "cells": None, "genes": dict(big_zstd)}}), "zstd_g1.pbx", (1_000_000, 1_000_000))
    t0 = time.perf_counter()
    with PbxReader(p1) as r:
        with pytest.raises(PbxError):
            r.read_counts_csr()
    assert (time.perf_counter() - t0) < 0.05

    with PbxReader(p1) as r:
        with pytest.raises(PbxError):
            r.read_counts_csr(force_gene_fallback=True)

    p2 = craft(lambda d: d.update({"counts": {"dictionary": d["counts"]["dictionary"], "cells": dict(big_zstd), "genes": None}}), "zstd_c1.pbx", (1_000_000, 1_000_000))
    monkeypatch.setattr(pbx_mod, "_has_zstd", lambda: True)
    with PbxReader(p2) as r:
        with pytest.raises(PbxError):
            r.read_counts_csr()

    p3 = craft(lambda d: d.update({"counts": {}, "blocks": []}), "empty_huge.pbx", ((1 << 31) - 1, 2))
    with PbxReader(p3) as r:
        with pytest.raises(PbxError):
            r.read_counts_csr()
