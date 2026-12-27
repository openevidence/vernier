"""Barcodes in several parts held by linkers: planted truth, and one-part barcodes beside inserts that recur."""
import random

import pytest

from vernier.chemistry import infer_chemistry_from_streams

L1, L2 = "GTGGCCGATGTTTCGCATCGGCGTACGACT", "ATCCACGTGCTTGAGACTGTGG"


def _mk(seed):
    r = random.Random(seed)
    return r, (lambda n: "".join(r.choice("ACGT") for _ in range(n)))


@pytest.mark.parametrize("hexamer", [0.0, 0.75])
def test_split_pool_with_shifted_reads_is_found(hexamer):
    r, rs = _mk(1)
    w = [[rs(8) for _ in range(96)] for _ in range(4)]
    cells = [tuple(r.randrange(96) for _ in range(3)) for _ in range(250)]
    genes = [rs(400) for _ in range(300)]
    tech, bio = [], []
    for _ in range(8000):
        x, y, z = r.choice(cells)
        tail = w[3][z] + rs(60) if r.random() < hexamer else w[2][z] + "T" * 15 + rs(45)
        s = rs(10) + w[0][x] + L1 + w[1][y] + L2 + tail
        tech.append(s[r.choice((0, 0, 1, 2, 3)):][:115])
        o = r.randrange(300)
        bio.append(r.choice(genes)[o:o + 90])
    sp = infer_chemistry_from_streams([tech, bio])
    assert sp.mode == "combinatorial" and sp.cb_stream == 0 and sp.anchor_spec, sp
    assert sp.cb_spans == [(10, 18), (48, 56), (78, 86)] and sp.umi_span == (0, 10), sp


@pytest.mark.parametrize("cells,genes,types", [(10, 40, 3), (25, 12, 8), (100, 40, 8), (1000, 200, 8)])
def test_ordinary_barcode_with_recurrent_insert_is_not_split_pool(cells, genes, types):
    r, rs = _mk(cells + genes)
    cb = [rs(16) for _ in range(cells)]
    kind = [r.randrange(types) for _ in range(cells)]
    end, body = [rs(60) for _ in range(genes)], [rs(400) for _ in range(genes)]
    weight = [[r.paretovariate(0.7) for _ in range(genes)] for _ in range(types)]
    tech, bio = [], []
    for _ in range(8000):
        c = r.randrange(cells)
        g = r.choices(range(genes), weight[kind[c]])[0]
        tech.append((cb[c] + rs(12) + "T" * 20 + end[g])[:68])
        o = r.randrange(300)
        bio.append(body[g][o:o + 90])
    sp = infer_chemistry_from_streams([tech, bio])
    assert sp.mode == "standard_droplet" and sp.cb_spans == [(0, 16)] and sp.umi_span == (16, 28) and not sp.anchor_spec, sp
