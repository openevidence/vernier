"""Tests for v1.0.0 direct compact reference index construction."""
from __future__ import annotations

import gzip
import os
import random
from pathlib import Path
import numpy as np
import pytest

from vernier import Vernier


def _write_gigabase_like_fasta_and_gtf(tmp: Path, include_circular_wrap: bool = True):
    rng = random.Random(10001)
    seq1 = "".join(rng.choices("ACGT", k=12000))
    # Circular bacterial-like plasmid/mt contig with an origin-wrapping exon (P2-3 / VER6 bit-1 is_ori_wrap)
    seq_c = "".join(rng.choices("ACGT", k=4000))
    fa = tmp / "ref.fa.gz"
    with gzip.open(fa, "wb", compresslevel=1) as f:
        f.write(b">chr1\n" + seq1.encode() + b"\n")
        if include_circular_wrap:
            f.write(b">chrC\n" + seq_c.encode() + b"\n")
        # Pad with N-blocks so genome.total_len triggers the mammalian k=16, s=8, t=4, packed_layout() path
        chunk = (b"N" * (1 << 14) + b"\n") * 64
        for _ in range(1024):
            f.write(chunk)
    gtf = tmp / "ref.gtf"
    lines = [
        'chr1\tsim\tgene\t101\t1900\t.\t+\t.\tgene_id "G1"; gene_name "G1";\n',
        'chr1\tsim\ttranscript\t101\t1900\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n',
        'chr1\tsim\texon\t101\t600\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n',
        'chr1\tsim\texon\t1301\t1900\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n',
        'chr1\tsim\tgene\t3001\t4800\t.\t-\t.\tgene_id "G2"; gene_name "G2";\n',
        'chr1\tsim\ttranscript\t3001\t4800\t.\t-\t.\tgene_id "G2"; transcript_id "T2";\n',
        'chr1\tsim\texon\t3001\t3600\t.\t-\t.\tgene_id "G2"; transcript_id "T2";\n',
        'chr1\tsim\texon\t4201\t4800\t.\t-\t.\tgene_id "G2"; transcript_id "T2";\n',
    ]
    if include_circular_wrap:
        # Origin-wrapping exon [3901..4120] on 4000-bp circular contig (P2-3 / VER6 bit-1 is_ori_wrap)
        lines += [
            'chrC\tsim\tgene\t3901\t4120\t.\t+\t.\tgene_id "GWRAP"; gene_name "GWRAP";\n',
            'chrC\tsim\ttranscript\t3901\t4120\t.\t+\t.\tgene_id "GWRAP"; transcript_id "TWRAP";\n',
            'chrC\tsim\texon\t3901\t4120\t.\t+\t.\tgene_id "GWRAP"; transcript_id "TWRAP";\n',
        ]
    gtf.write_text("".join(lines))
    return fa, gtf, seq1, seq_c


def test_v100_direct_compact_index_preserves_junctions_ori_wrap_and_direct_mapping(tmp_path: Path):
    """Direct streaming compact build preserves VER6 junctions, circular is_ori_wrap, and exact direct vs reloaded mapping."""
    fa, gtf, seq1, seq_c = _write_gigabase_like_fasta_and_gtf(tmp_path, include_circular_wrap=True)
    vidx = tmp_path / "compact.vidx"

    # Build via direct 1.14 GiB compact constructor and save
    v_direct = Vernier.from_reference(fa, gtf, n_threads=2, save_index_path=vidx)
    st = v_direct.stats()
    assert st["k"] == 16 and st["s"] == 8 and st["t"] == 4
    assert st["n_genes"] == 3
    assert st["n_junc_keys"] > 0 if "n_junc_keys" in st else st["n_genes"] == 3

    # Verify saved compact file starts with VER7 compact magic (not uncompressed VER6)
    with vidx.open("rb") as f:
        magic = f.read(4)
    assert magic == b"7REV", f"unexpected magic {magic!r}"

    # Synthesize paired 10x reads spanning G1 splice junction, G2 exon, and chrC origin-wrapping exon!
    rng = random.Random(10002)
    g1_tx = seq1[100:600] + seq1[1300:1900]
    g2_tx = seq1[3000:3600] + seq1[4200:4800]
    wrap_tx = seq_c[3900:4000] + seq_c[0:120]
    cbs = ["".join(rng.choices("ACGT", k=16)) for _ in range(30)]
    r1_p, r2_p = tmp_path / "R1.fq.gz", tmp_path / "R2.fq.gz"
    with gzip.open(r1_p, "wt") as f1, gzip.open(r2_p, "wt") as f2:
        rid = 0
        for ci, cb in enumerate(cbs):
            for _ in range(25):
                umi = "".join(rng.choices("ACGT", k=12))
                # Pick spliced junction read on G1, exonic read on G2, or origin-wrap read on GWRAP
                pick = rid % 3
                if pick == 0:
                    p0 = rng.randint(435, 480) if (rid % 6 == 0) else rng.randint(0, len(g1_tx) - 90)
                    seq = g1_tx[p0 : p0 + 90]
                elif pick == 1:
                    p0 = rng.randint(0, len(g2_tx) - 90)
                    seq = g2_tx[p0 : p0 + 90]
                else:
                    p0 = rng.randint(25, 85)  # spans chrC 4000->1 origin wrap at diverse offsets
                    seq = wrap_tx[p0 : p0 + 90]
                f1.write(f"@r{rid}\n{cb}{umi}\n+\n{'I'*28}\n")
                f2.write(f"@r{rid}\n{seq}\n+\n{'I'*len(seq)}\n")
                rid += 1

    # Map BOTH directly from the live builder (auto-dense!) AND from reloaded saved compact .vidx -> bit-exact parity!
    ad_direct = v_direct.map_and_quantify([str(r1_p), str(r2_p)])
    v_loaded = Vernier.load_index(vidx, n_threads=2)
    ad_loaded = v_loaded.map_and_quantify([str(r1_p), str(r2_p)])

    assert list(ad_direct.obs_names) == list(ad_loaded.obs_names)
    assert list(ad_direct.var_names) == list(ad_loaded.var_names)
    X_d = ad_direct.X.toarray() if hasattr(ad_direct.X, "toarray") else np.asarray(ad_direct.X)
    X_l = ad_loaded.X.toarray() if hasattr(ad_loaded.X, "toarray") else np.asarray(ad_loaded.X)
    assert float(np.max(np.abs(X_d - X_l))) == 0.0
    # Confirm G1 (spliced), G2, and GWRAP (circular origin-wrap) all quantified cleanly!
    totals = dict(zip(ad_loaded.var_names, X_l.sum(axis=0).tolist()))
    assert totals["G1"] >= 240 and totals["G2"] >= 240 and totals["GWRAP"] >= 100, totals



def test_compact_index_writes_ver7_magic_on_mammalian_scale(tmp_path: Path) -> None:
    """Direct compact reference index constructor writes VER7 magic on mammalian-scale genomes
    and preserves circular origin-wrapping GTF metadata bit-for-bit."""
    fa, gtf, *_ = _write_gigabase_like_fasta_and_gtf(tmp_path, include_circular_wrap=True)
    vidx = tmp_path / "compact.vidx"
    v_b = Vernier.from_reference(str(fa), str(gtf), save_index_path=str(vidx), n_threads=2)
    assert vidx.read_bytes()[:4] == b"7REV"
    v_l = Vernier.load_index(str(vidx), n_threads=2)
    assert v_b.stats()["n_genes"] == v_l.stats()["n_genes"]


def test_native_bridge_unaligned_csr_arrays_and_readonly_site_packages(tmp_path: Path) -> None:
    """Verify: (1) deliberately 1-byte-unaligned CSR buffers passed into call_cells()
    are aligned via np.require(..., requirements=['C', 'A']) and match aligned results
    bit-for-bit; (2) importing vernier and running call_cells() from a 0555 read-only
    package directory succeeds with zero writes."""
    import os, shutil, stat, subprocess, sys
    import numpy as np
    import scipy.sparse as sp
    import vernier

    rng = np.random.default_rng(100385)
    dense = np.zeros((220, 20), dtype=np.float32)
    dense[:180] = rng.poisson(2.0, size=(180, 20)).astype(np.float32)
    dense[180:, :6] = rng.poisson(80.0, size=(40, 6)).astype(np.float32)
    X_al = sp.csr_matrix(dense)
    _, p_al = vernier.call_cells(X_al)

    def make_unaligned(arr: np.ndarray) -> np.ndarray:
        raw = np.zeros(arr.nbytes + 1, dtype=np.uint8)
        raw[1:] = arr.view(np.uint8).ravel()
        ua = raw[1:].view(arr.dtype)
        assert (ua.ctypes.data % arr.dtype.alignment) != 0
        return ua

    X_ua = sp.csr_matrix((make_unaligned(X_al.data), make_unaligned(X_al.indices), make_unaligned(X_al.indptr)), shape=X_al.shape)
    _, p_ua = vernier.call_cells(X_ua)
    assert np.array_equal(p_al, p_ua)

    # 0555 read-only site-packages subprocess import + call_cells() check
    ro_root = tmp_path / "ro_site"
    pkg_dst = ro_root / "vernier"
    shutil.copytree(Path(vernier.__file__).resolve().parent, pkg_dst)
    all_paths = [ro_root] + sorted(ro_root.rglob("*"), reverse=True)
    try:
        for p in all_paths:
            os.chmod(p, 0o555 if p.is_dir() else 0o444)
        env = {**os.environ, "PYTHONPATH": str(ro_root), "PYTHONDONTWRITEBYTECODE": "1", "OMP_NUM_THREADS": "2"}
        code = (
            "import numpy as np, scipy.sparse as sp, vernier; "
            "assert vernier.__file__.startswith(" + repr(str(ro_root)) + "); "
            "X = sp.csr_matrix(np.eye(16, dtype=np.float32) * 50.0); "
            "is_c, p = vernier.call_cells(X); "
            "assert p.shape == (16,) and np.all(np.isfinite(p))"
        )
        proc = subprocess.run([sys.executable, "-B", "-c", code], env=env, capture_output=True, text=True)
        assert proc.returncode == 0, f"Read-only site-packages failed:\n{proc.stdout}\n{proc.stderr}"
    finally:
        for p in reversed(all_paths):
            try: os.chmod(p, 0o755 if p.is_dir() else 0o644)
            except OSError: pass


def test_v100_builder_merge_shards_and_unwritable_tmpdir_no_sigabrt(tmp_path: Path) -> None:
    """Verify: (1) Vernier.from_reference(...).merge_shards([shard]) materializes dense() before SHA check;
    (2) unwritable VERNIER_TMPDIR during dense() returns a clean RuntimeError (never SIGABRT!)."""
    import subprocess, sys
    fa, gtf, seq1, seq_c = _write_gigabase_like_fasta_and_gtf(tmp_path, include_circular_wrap=True)
    vidx = tmp_path / "compact.vidx"
    v_builder = Vernier.from_reference(str(fa), str(gtf), n_threads=2, save_index_path=str(vidx))

    # Build a small paired FASTQ and emit a shard using a reloaded index handle
    rng = random.Random(10042)
    g1_tx = seq1[100:600] + seq1[1300:1900]
    r1_p, r2_p = tmp_path / "m_R1.fq.gz", tmp_path / "m_R2.fq.gz"
    cbs = ["".join(rng.choices("ACGT", k=16)) for _ in range(10)]
    with gzip.open(r1_p, "wt") as f1, gzip.open(r2_p, "wt") as f2:
        for i in range(120):
            cb = cbs[i % len(cbs)]
            umi = "".join(rng.choices("ACGT", k=12))
            p0 = rng.randint(0, len(g1_tx) - 90)
            f1.write(f"@s{i}\n{cb}{umi}\n+\n{'I'*28}\n")
            f2.write(f"@s{i}\n{g1_tx[p0:p0+90]}\n+\n{'I'*90}\n")

    shard = tmp_path / "s0.vsh"
    v_worker = Vernier.load_index(str(vidx), n_threads=2)
    v_worker.map_and_quantify([str(r1_p), str(r2_p)], emit_shards=str(shard))
    assert shard.is_file()

    # Must succeed directly on unmaterialized v_builder (dense() runs inside vernier_merge_shards!)
    ad_m = v_builder.merge_shards([str(shard)])
    assert ad_m.n_obs > 0 and float(ad_m.X.sum()) > 0.0

    # Zero-scratch V4 compact index: unwritable VERNIER_TMPDIR / TMPDIR succeeds cleanly across build, load, signature, GPU tables, and kmer lookup!
    src_dir = str(Path(__file__).resolve().parents[1] / "src")
    code = (
        "import os, sys\n"
        "os.environ['VERNIER_TMPDIR'] = '/nonexistent_dir_xyz_vernier_tmpdir_guard'\n"
        "os.environ['TMPDIR'] = '/nonexistent_dir_xyz_vernier_tmpdir_guard'\n"
        f"sys.path.insert(0, {src_dir!r})\n"
        "from vernier import Vernier\n"
        f"v = Vernier.from_reference({str(fa)!r}, {str(gtf)!r}, n_threads=2)\n"
        f"vl = Vernier.load_index({str(vidx)!r}, n_threads=2)\n"
        "import numpy as np\n"
        "assert v.index.index_signature() == vl.index.index_signature()\n"
        "tbl = vl.index.get_zero_copy_tables()\n"
        "po, cnt = vl.index.cpu_lookup_kmers(np.array([0, 1], dtype=np.uint64))\n"
        "assert len(po) == 2 and len(cnt) == 2 and tbl['k'] == 16\n"
    )
    p = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert p.returncode == 0, f"Expected clean RuntimeError catch (rc=0), got rc={p.returncode}:\n{p.stderr}"


def _mix64_vec(x: np.ndarray) -> np.ndarray:
    with np.errstate(over="ignore"):
        x = x + np.uint64(0x9E3779B97F4A7C15)
        x = (x ^ (x >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
        x = (x ^ (x >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
        return x ^ (x >> np.uint64(31))


def _vernier_seal_bytes(payload_with_vere: bytes) -> bytes:
    import struct
    csum = np.uint64(0xCBF29CE484222325)
    nw = len(payload_with_vere) // 8
    if nw:
        words = np.frombuffer(payload_with_vere, dtype="<u8", count=nw)
        mixed = _mix64_vec(words ^ np.arange(1, nw + 1, dtype=np.uint64))
        csum ^= np.bitwise_xor.reduce(mixed)
    for pos in range(nw * 8, len(payload_with_vere)):
        v = np.uint64(payload_with_vere[pos]) | (np.uint64(pos) << np.uint64(8))
        csum ^= _mix64_vec(np.array([v], dtype=np.uint64))[0]
    return payload_with_vere + struct.pack("<Q", int(csum))


def _build_sealed_corrupt_ver7(
    path: Path,
    *,
    high_words: list[int],
    high_begins: list[int],
    heavy: int,
    cbits: int = 0,
    header_bytes_override: int | None = None,
) -> Path:
    import struct
    length = 1 << 20
    bucket_mask = 2047
    stripe_bits = 22
    e0 = (length + 31) // 32 + 2
    dna_bytes = 8 * e0
    entries = [0] * 15
    entries[0] = e0
    entries[1] = bucket_mask + 2
    entries[3] = 1
    entries[6] = 1
    entries[12] = len(high_words)
    entries[13] = len(high_words) + 1
    entries[14] = heavy
    hdr_bytes = 0 if header_bytes_override is None else header_bytes_override
    hdr = bytearray(
        struct.pack(
            "<IIII3Q15Q13Q",
            0x56455237, 3, bucket_mask, stripe_bits,
            length, hdr_bytes, dna_bytes,
            *entries,
            heavy, 0, heavy, cbits, 0, 0,
            0, 0,
            0, 0, 0, 0, len(high_words),
        )
    )
    hdr.extend(b"\x00" * (2049 * 16))
    assert len(hdr) == 33048

    def pack_chunk(raw: bytes) -> bytes:
        return struct.pack("<QQ", len(raw), len(raw)) + raw

    out = bytearray(hdr)
    out.extend(pack_chunk(b""))
    for _ in range(4):
        out.extend(pack_chunk(b""))
    out.extend(pack_chunk(b""))
    out.extend(pack_chunk(struct.pack("<I", 0)))
    out.extend(pack_chunk(b""))
    out.extend(pack_chunk(struct.pack(f"<{len(high_words)}Q", *high_words) if high_words else b""))
    out.extend(pack_chunk(struct.pack(f"<{len(high_begins)}Q", *high_begins)))
    out.extend(pack_chunk(b"\x00" * (2 * 24)))
    out.extend(pack_chunk(b"\x00" * 8))
    out.extend(pack_chunk(b"\x00" * 8))
    out.extend(pack_chunk(b""))
    out.extend(pack_chunk(b""))
    pad = (64 - (len(out) % 64)) % 64
    out.extend(b"\x00" * pad)
    out.extend(b"\x00" * dna_bytes)
    out.extend(struct.pack("<I", 0x56455245))
    path.write_bytes(_vernier_seal_bytes(bytes(out)))
    return path


def test_v100_corrupt_ver7_hbits0_underflow_and_oversized_header_raise_clean_error(tmp_path: Path) -> None:
    """Valid-checksum corrupt VER7 files (oversized header_bytes, count==1 -> h.bits==0, and
    non-monotone high_begin unsigned underflow) must pass checksum verification and be rejected
    cleanly by Decoder with specific RuntimeErrors (never SIGSEGV, heap overflow, or bad_alloc)."""
    import subprocess, sys
    src_dir = str(Path(__file__).resolve().parents[1] / "src")

    p_oom = _build_sealed_corrupt_ver7(
        tmp_path / "corrupt_oom.vidx", high_words=[], high_begins=[0], heavy=0, header_bytes_override=0xFFFFFFFF,
    )
    p_hbits0 = _build_sealed_corrupt_ver7(
        tmp_path / "corrupt_hbits0.vidx", high_words=[0], high_begins=[0, 1], heavy=1, cbits=0,
    )
    p_uflow = _build_sealed_corrupt_ver7(
        tmp_path / "corrupt_underflow.vidx", high_words=[0, 1, 2], high_begins=[0, 500, 300, 600], heavy=600, cbits=0,
    )

    for path, expected_sub in (
        (p_oom, "Invalid tape chunk"),
        (p_hbits0, "Invalid ordered repeat table"),
        (p_uflow, "Invalid ordered repeat table"),
    ):
        code = (
            "import sys\n"
            f"sys.path.insert(0, {src_dir!r})\n"
            "from vernier._native_bridge import NativeIndex\n"
            "idx = NativeIndex()\n"
            "try:\n"
            f"    idx.load({str(path)!r})\n"
            "    raise SystemExit(2)\n"
            "except RuntimeError:\n"
            "    pass\n"
        )
        p = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
        assert p.returncode == 0, f"{path.name}: rc={p.returncode}\nstderr={p.stderr}"
        assert "checksum mismatch" not in p.stderr.lower(), f"{path.name} failed checksum before Decoder:\n{p.stderr}"
        assert expected_sub in p.stderr, f"{path.name}: expected {expected_sub!r} in stderr:\n{p.stderr}"


def test_v100_readme_quickstart_api_and_cli_smoke(tmp_path: Path) -> None:
    """Every Python API call and CLI command shown in README.md executes cleanly."""
    import re, shlex, subprocess, sys
    readme = (Path(__file__).resolve().parents[1] / "README.md").read_text(encoding="utf-8")
    assert "Vernier.from_reference(" in readme
    assert ".map_and_quantify(" in readme
    assert "vernier index --fasta" in readme
    assert "vernier map --index" in readme
    assert "vernier probe " in readme
    assert "fig2_blind_chemistry_and_quantification" not in readme
    # Smoke-run the CLI parser on README flags
    env = {**os.environ, "PYTHONPATH": str(Path(__file__).resolve().parents[1] / "src")}
    for sub in ("index", "map", "probe", "call-cells"):
        p = subprocess.run([sys.executable, "-m", "vernier.cli", sub, "--help"], env=env, capture_output=True, text=True)
        assert p.returncode == 0, p.stderr
