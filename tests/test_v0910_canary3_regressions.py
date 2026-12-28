"""Regression tests for v0.9.10 Canary-3 layout & partner-merge fixes."""
from __future__ import annotations

import random

from vernier._native_bridge import read_layout_native


def test_v0910_place_leaves_preserves_multiplexed_discrete_round1_well_block() -> None:
    """Parse-style 3-block split-pool where Round-1 [78,86) correlates modestly with transcript place
    (multiplexed tissues/primers: 25% tissue-specific transcripts, 75% shared housekeeping) across many cells
    must NEVER drop Block 3 [78,86). Fails on v0.9.9 (7401272aeb73), passes on v0.9.10!
    """
    rng = random.Random(31111778)
    rs = lambda n: "".join(rng.choices("ACGT", k=n))
    L1 = "GTGGCCGATGTTTCGCATCGGCGTACGACT"
    L2 = "ATCCACGTGCTTGAGACTGTGG"
    W0 = [rs(8) for _ in range(96)]
    W1 = [rs(8) for _ in range(96)]
    W2 = [rs(8) for _ in range(48)]
    shared_tx = [rs(48) for _ in range(200)]
    tissue_tx = [[rs(48) for _ in range(4)] for _ in range(48)]
    r1, r2 = [], []
    for _ in range(10000):
        w0 = rng.randrange(96)
        w1 = rng.randrange(96)
        w2 = rng.randrange(48)
        r1.append(rs(10) + W0[w0] + L1 + W1[w1] + L2 + W2[w2])
        r2.append(rng.choice(tissue_tx[w2]) if rng.random() < 0.25 else rng.choice(shared_tx))
    lay = read_layout_native([r1, r2], n_threads=4)
    assert lay["named"] is True, lay
    assert lay["name"] == [[10, 18], [48, 56], [78, 86]], f"Block 3 dropped: {lay['name']}"
    assert lay["index"] == [0, 10], lay["index"]
