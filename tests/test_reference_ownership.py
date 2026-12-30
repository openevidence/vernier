"""A saved reference is a copy, not backing storage for the live builder."""
from __future__ import annotations

import gzip
from hashlib import sha256
import os
from pathlib import Path
import random

import pytest

from vernier import Vernier


def _digest(path: Path) -> bytes:
    h = sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            h.update(chunk)
    return h.digest()


@pytest.mark.parametrize("large", [False, True])
def test_saved_image_is_independent(tmp_path: Path, large: bool):
    if large and not os.environ.get("VERNIER_TEST_LARGE"):
        pytest.skip("set VERNIER_TEST_LARGE for the gigabase reference check")
    fa, gtf = tmp_path / "ref.fa.gz", tmp_path / "ref.gtf"
    rng = random.Random(173501)
    seq = "".join(rng.choices("ACGT", k=8192))
    with gzip.open(fa, "wb", compresslevel=1) as f:
        f.write(b">one\n" + seq.encode() + b"\n")
        if large:
            # Reach the 16-base seed layout without a large input file.
            chunk = (b"N" * (1 << 14) + b"\n") * 64
            for _ in range(1024):
                f.write(chunk)
    gtf.write_text('one\tsim\texon\t31\t910\t.\t+\t.\tgene_id "g"; transcript_id "t";\n')
    a, b = tmp_path / "first.vidx", tmp_path / "second.vidx"
    mapper = Vernier.from_reference(fa, gtf, n_threads=2, save_index_path=a)
    expected = _digest(a)
    if large:
        assert mapper.stats()["k"] == 16
        assert a.read_bytes()[:4] == b"7REV"
    # Mutate a byte immediately before the trailer, then save again. A
    # FASTA-built index must not borrow any part of the published copy.
    with a.open("r+b") as f:
        f.seek(-13, os.SEEK_END)
        old = f.read(1)
        f.seek(-1, os.SEEK_CUR)
        f.write(bytes([old[0] ^ 1]))
    mapper.index.save(b)
    assert _digest(b) == expected
    assert Vernier.load_index(b, n_threads=2).stats() == mapper.stats()
