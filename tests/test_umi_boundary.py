"""A UMI ends where the constant bases of the kit's oligo begin, however many reads miss them."""
from __future__ import annotations

import random

import pytest

from vernier.chemistry import infer_chemistry_from_streams

RC = str.maketrans("ACGT", "TGCA")
TSO = "TTTCTTATATGGG"


@pytest.mark.parametrize("r1_len", [28, 60])
def test_ten_base_umi_before_a_weak_poly_t(r1_len):
    """A quarter of the reads are random, an eighth of the beads lack a base, and T makes up 58% of what follows the UMI."""
    rng = random.Random(20261203 + r1_len)
    seq = lambda n: "".join(rng.choices("ACGT", k=n))
    cells, txs = [seq(16) for _ in range(300)], [seq(700) for _ in range(200)]
    s1, s2 = [], []
    while len(s1) < 12000:
        if rng.random() < 0.25:
            s1.append(seq(r1_len)); s2.append(seq(91))
            continue
        tx = rng.choice(txs)
        bead = rng.choice(cells) + seq(10)
        if rng.random() < 0.12:
            at = rng.randrange(len(bead))
            bead = bead[:at] + bead[at + 1:]
        tail = "".join("T" if rng.random() < 0.58 else rng.choice("ACG") for _ in range(25)) + tx[::-1].translate(RC)[80:240]
        s1.append((bead + tail)[:r1_len])
        at = rng.randrange(150, 550)
        s2.append(tx[at:at + 91])
    spec = infer_chemistry_from_streams([s1, s2])
    assert (spec.mode, spec.cb_spans, spec.umi_span) == ("standard_droplet", [(0, 16)], (16, 26)), spec


@pytest.mark.parametrize("seed", range(4))
@pytest.mark.parametrize("share, again, copied", [(0.84, 0.3, 0.0), (0.95, 0.3, 0.0), (0.9, 0.0, 0.04)])
def test_ten_base_umi_before_the_switch_oligo_of_a_long_read(seed, share, again, copied):
    """10x 5' v2 with a read 1 of 150 bases, as in ERR11588454, ERR11588459, SRR20277909 and SRR20277910. In the last two most
    molecules are read once, and a few hundredths of the reads (`copied`) are fragments of ribosomal RNA with neither barcode nor
    oligo: many begin at the same base, and so look like copies of a molecule that agree far behind the UMI."""
    rng = random.Random(seed)
    seq = lambda n: "".join(rng.choices("ACGT", k=n))
    cells, txs = [seq(16) for _ in range(400)], [seq(900) for _ in range(300)]
    rrna = seq(5000)
    starts = [rng.randrange(600, 4800) for _ in range(200)]
    s1, s2 = [], []
    while len(s1) < 14000:
        if rng.random() < copied:
            at = starts[min(int(rng.paretovariate(0.6)), 200) - 1]
            far = rng.randrange(150, 400)
            s1.append(rrna[at - 150:at][::-1].translate(RC)); s2.append(rrna[at - far:at - far + 150])
            continue
        tx, cb, umi = rng.choice(txs), rng.choice(cells), seq(10)
        for _ in range(1 + int(rng.random() < again)):
            oligo = TSO if rng.random() < share else seq(13)
            oligo = "".join(rng.choice("ACGT") if rng.random() < 0.02 else b for b in oligo)
            start = rng.randrange(200)
            s1.append((cb + umi + oligo + tx[:200])[:150])
            s2.append(tx[start + 250:start + 400][::-1].translate(RC))
    spec = infer_chemistry_from_streams([s1, s2])
    assert (spec.mode, spec.cb_spans, spec.umi_span) == ("standard_droplet", [(0, 16)], (16, 26)), spec
