"""The layout of a library is read from its reads alone: made-up libraries of many designs, and inputs that hold no cells."""
from __future__ import annotations

import random

import pytest

from vernier._native_bridge import read_layout_native
from vernier.chemistry import infer_chemistry_from_streams

RC = str.maketrans("ACGT", "TGCA")


class Library:
    """Cells, transcripts and what is written beside them, all from one seed."""

    def __init__(self, seed: int, cells: int = 400, genes: int = 200):
        self.r = random.Random(seed)
        self.cells = [self.seq(16) for _ in range(cells)]
        self.tx = [self.seq(1000) for _ in range(genes)]
        self.weight = [self.r.paretovariate(1.0) for _ in range(genes)]

    def seq(self, n: int) -> str:
        return "".join(self.r.choices("ACGT", k=n))

    def cdna(self, length: int = 91) -> str:
        tx = self.r.choices(self.tx, self.weight)[0]
        at = self.r.randrange(len(tx) - length)
        return tx[at : at + length]

    def with_errors(self, s: str, rate: float) -> str:
        return "".join(self.r.choice("ACGT".replace(b, "")) if self.r.random() < rate else b for b in s)


def layout(spots: list[tuple[str, ...]]) -> dict:
    """The law itself on whole spots: which reads name the cell, where, and where the molecule's index lies."""
    return read_layout_native(list(zip(*spots)))


def assert_layout(spots, segments: list[list[int]], name: list[list[int]], index: list[int], insert: int):
    o = layout(spots)
    assert o["named"] and [o[k] for k in ("segments", "name", "index", "insert")] == [segments, name, index, insert], o


# ---------------------------------------------------------------------------------------------- droplets, one barcode

@pytest.mark.parametrize("length", [28, 60, 151])
def test_three_prime_droplets_with_read_through(length):
    """[16 barcode][12 index][poly(T)][the transcript's end, read from the same base on in every read of a gene]."""
    lib = Library(1)
    spots = []
    for _ in range(12000):
        g = lib.r.choices(range(200), lib.weight)[0]
        end = lib.tx[g][::-1].translate(RC)
        at = lib.r.randrange(500, 800)
        spots.append(((lib.r.choice(lib.cells) + lib.seq(12) + "T" * 30 + end)[:length], lib.tx[g][at : at + 91]))
    assert_layout(spots, [[0, 0]], [[0, 16]], [16, 28], 1)


@pytest.mark.parametrize("genes,copies", [(12, (1,)), (200, (1,)), (200, (1, 2, 4))])
def test_five_prime_droplets_read_from_one_start(genes, copies):
    """Read 1 goes on into the transcript, always from its first base; both mates come from one fragment."""
    lib = Library(2, cells=200, genes=genes)
    spots = []
    while len(spots) < 6000:
        tx, cell, index = lib.r.choice(lib.tx), lib.r.choice(lib.cells), lib.seq(10)
        for _ in range(lib.r.choice(copies)):
            end = lib.r.randrange(150, 450)
            spots.append((cell + index + "TTTCTTATATGGG" + tx[:111], tx[end - 150 : end][::-1].translate(RC)))
    assert_layout(spots, [[0, 0]], [[0, 16]], [16, 26], 1)


@pytest.mark.parametrize("genes", [5, 300])
def test_copies_cut_at_different_places_do_not_join_the_index_to_the_barcode(genes):
    """Copies of a molecule are cut after amplification, so they come back with their index, but from another base on."""
    lib = Library(3, cells=200, genes=genes)
    spots = []
    while len(spots) < 4000:
        tx, cell, index = lib.r.choices(lib.tx, lib.weight)[0], lib.r.choice(lib.cells), lib.seq(10)
        for _ in range(lib.r.choice((1, 1, 2))):
            at = lib.r.randrange(350)
            spots.append((cell + index + ("TT" if lib.r.random() < 0.7 else lib.seq(2)), tx[at : at + 90]))
    assert_layout(spots, [[0, 0]], [[0, 16]], [16, 26], 1)


@pytest.mark.parametrize("behind", [True, False])
def test_reads_of_one_transcript_make_up_most_of_a_file(behind):
    """A coordinate-sorted file: five reads in six are one and the same transcript."""
    lib = Library(4, cells=80)
    row = lambda tx: (lib.r.choice(lib.cells) + lib.seq(12), tx[:90])
    same, other = [row(lib.tx[0]) for _ in range(10000)], [row(lib.r.choice(lib.tx[:20])) for _ in range(2000)]
    assert_layout(other + same if behind else same + other, [[0, 0]], [[0, 16]], [16, 28], 1)


# ------------------------------------------------------------------------------------- index reads beside the barcode

def pool(lib: Library, sets: list[list[str]], spots: int, error: float = 0.003, hop: float = 0.0, two: bool = False) -> list[tuple[str, ...]]:
    """Every cell belongs to one sample, every sample has one index sequence or a set of four."""
    out: list[tuple[str, ...]] = []
    while len(out) < spots:
        c, index, cdna = lib.r.randrange(len(lib.cells)), lib.seq(12), lib.cdna()
        for _ in range(lib.r.choice((1, 1, 2, 3))):
            s = lib.r.randrange(len(sets)) if lib.r.random() < hop else c % len(sets)
            i7 = lib.with_errors(lib.r.choice(sets[s]), error)
            out.append(((i7, lib.with_errors(sets[s][0][::-1], error)) if two else (i7,)) + (lib.cells[c] + index, cdna))
    lib.r.shuffle(out)
    return out


@pytest.mark.parametrize("samples,of_each,two,hop", [(1, 4, False, 0.0), (2, 4, False, 0.0), (12, 4, False, 0.0), (12, 1, False, 0.0), (12, 1, True, 0.0), (12, 1, True, 0.02)])
def test_a_samples_index_never_joins_the_barcode(samples, of_each, two, hop):
    lib = Library(5, cells=1200, genes=400)
    sets = [[lib.seq(10) for _ in range(of_each)] for _ in range(samples)]
    spots = pool(lib, sets, 40000, hop=hop, two=two)
    k = 2 if two else 1
    assert_layout(spots, [[k, 0]], [[0, 16]], [16, 28], k + 1)


def test_an_index_read_that_is_half_of_the_barcode_joins_it():
    """inDrops v3: [61 cDNA][8 barcode][8 sample][8 barcode, 6 index]."""
    lib = Library(6, cells=1)
    first, second = [lib.seq(8) for _ in range(384)], [lib.seq(8) for _ in range(384)]
    cells = [(lib.r.choice(first), lib.r.choice(second)) for _ in range(3000)]
    spots = []
    for _ in range(30000):
        a, b = lib.r.choice(cells)
        spots.append((lib.cdna(61), a, "GGTTTACT", b + lib.seq(6)))
    assert_layout(spots, [[1, 8], [3, 0]], [[0, 16]], [16, 22], 0)


# --------------------------------------------------------------------------------------- barcodes of several blocks

def test_blocks_held_by_linkers_with_a_short_list_in_front():
    """[10 index][8][12 linker][8][12 linker][8, of only twelve wells that share a base]."""
    lib = Library(7, cells=1)
    first, second = ([lib.seq(8) for _ in range(96)] for _ in range(2))
    third = [s[:5] + "C" + s[6:] for s in (lib.seq(8) for _ in range(12))]
    l1, l2 = lib.seq(12), lib.seq(12)
    cells = [(lib.r.choice(first), lib.r.choice(second), lib.r.choice(third)) for _ in range(300)]
    spots = []
    for _ in range(12000):
        a, b, c = lib.r.choice(cells)
        spots.append((lib.with_errors(lib.seq(10) + a + l1 + b + l2 + c, 0.003), lib.cdna(75)))
    assert_layout(spots, [[0, 0]], [[10, 18], [30, 38], [50, 58]], [0, 10], 1)


def test_a_first_block_of_two_lengths_is_moved_into_step():
    """sci-RNA-seq3: [9 or 10 bases][CAGAGC][8 index][10 bases]."""
    lib = Library(8, cells=1)
    first, second = [lib.seq(9 + k % 2) for k in range(96)], [lib.seq(10) for _ in range(384)]
    cells = [(lib.r.choice(first), lib.r.choice(second)) for _ in range(1500)]
    spots = []
    for _ in range(20000):
        a, b = lib.r.choice(cells)
        spots.append(((a + "CAGAGC" + lib.seq(8) + b)[:34], lib.cdna(52)))
    o = layout(spots)
    assert o["named"] and o["linked"] and [b - a for a, b in o["name"]] == [10, 10] and o["index"][1] - o["index"][0] == 8, o
    assert o["placed"] > 0.95, o["placed"]  # reads of the shorter first blocks count as well


def test_linkers_that_come_in_four_versions():
    """GEXSCOPE: [8][16 linker][8][16 linker][8][12 index]; each base of a linker is used equally often in every column."""
    lib = Library(14, cells=1)
    blocks = [[lib.seq(8) for _ in range(96)] for _ in range(3)]
    turn = lambda s, k: "".join("ACGT"[("ACGT".index(b) + k) % 4] for b in s)
    l1, l2 = ([turn(s, k) for k in range(4)] for s in (lib.seq(16), lib.seq(16)))
    cells = [(lib.r.choice(blocks[0]), lib.r.choice(l1), lib.r.choice(blocks[1]), lib.r.choice(l2), lib.r.choice(blocks[2])) for _ in range(1000)]
    spots = [(lib.with_errors("".join(lib.r.choice(cells)) + lib.seq(12) + "T" * 10, 0.003), lib.cdna()) for _ in range(20000)]
    assert_layout(spots, [[0, 0]], [[0, 8], [24, 32], [48, 56]], [56, 68], 1)
    o = layout(spots)
    assert o["linked"] and o["placed"] > 0.95, o["placed"]


def test_three_bases_in_four_versions_belong_to_the_barcode():
    """[7][3, one of four][7][12 index]: too short to hold anything in place, and no other part of the barcode tells them."""
    lib = Library(15, cells=1)
    front, back = [lib.seq(7) for _ in range(900)], [lib.seq(7) for _ in range(800)]
    cells = ["".join(map(lib.r.choice, (front, ("ATG", "CGA", "GCT", "TAC"), back))) for _ in range(6000)]
    spots = [(lib.with_errors(lib.r.choice(cells) + lib.seq(12), 0.003), lib.cdna()) for _ in range(40000)]
    assert_layout(spots, [[0, 0]], [[0, 17]], [17, 29], 1)


# ------------------------------------------------------------------------------------------------------ no cells here

def test_no_cells_in_bulk_reads_that_begin_at_the_poly_a_site():
    """[8 random bases][poly(T)][the gene's end]: it comes back as often as a cell does, but its place tells it."""
    lib = Library(9, genes=20)
    ends = [lib.seq(22) + "T" * 11 + lib.seq(75) for _ in range(20)]
    spots = []
    for _ in range(4000):
        g = lib.r.randrange(20)
        at = lib.r.randrange(650)
        spots.append((lib.tx[g][at : at + 150], "TGGTGGTA" + lib.seq(8) + "T" * 26 + ends[g]))
    assert not layout(spots)["named"]
    assert infer_chemistry_from_streams(list(zip(*spots))).mode == "paired_no_cb"


@pytest.mark.parametrize("n", [500, 5000, 40000])
def test_nothing_is_named_in_structureless_reads(n):
    lib = Library(10)
    noise = [(lib.seq(28), lib.seq(91)) for _ in range(n)]
    cdna = [(lib.cdna(75), lib.cdna(75)) for _ in range(n)]
    assert not layout(noise)["named"] and not layout(cdna)["named"]


def test_a_barcode_without_an_index_has_none():
    """scATAC: a read of nothing but the barcode, [7][9] of two lists. A cell's reads agree in all of it, but they are no copies."""
    lib = Library(16, cells=1)
    front, back = [lib.seq(7) for _ in range(480)], [lib.seq(9) for _ in range(1536)]
    cells = [lib.r.choice(front) + lib.r.choice(back) for _ in range(9000)]
    peaks = [lib.seq(400) for _ in range(6000)]
    spots = []
    while len(spots) < 40000:
        peak, at, cell = lib.r.choice(peaks), lib.r.randrange(350), lib.r.choice(cells)
        spots += [(lib.with_errors(cell, 0.003), peak[at : at + 50])] * (2 if lib.r.random() < 0.05 else 1)
    o = layout(spots)
    assert o["named"] and o["name"] == [[0, 16]] and o["index"] is None, o
    spec = infer_chemistry_from_streams(list(zip(*spots)))
    assert spec.cb_len == 16 and spec.umi_len == 0


def test_tags_are_told_from_transcripts():
    lib = Library(11, cells=300)
    tags = [lib.seq(15) for _ in range(40)]
    spots = [(lib.r.choice(lib.cells) + lib.seq(12), lib.seq(10) + lib.r.choice(tags) + lib.seq(9) + "GCTTTAAGGCCGGTCCTAGCAA" + lib.seq(34)) for _ in range(12000)]
    o = layout(spots)
    assert o["named"] and o["tags"], o


# --------------------------------------------------------------------------------------------------------- long reads

TSO, LEFT = "AAGCAGTGGTATCAACGCAGAGTAC", "CTACACGACGCTCTTCCGATCT"


def _misread(lib: Library, s: str, rate: float) -> str:
    """Bases lost, gained and changed, a third of the errors each."""
    return "".join("" if (x := lib.r.random()) < rate / 3 else b + lib.seq(1) if x < 2 * rate / 3 else lib.seq(1) if x < rate else b for b in s)


def _long(lib: Library, begin: str, cdna: str, rate: float) -> str:
    """[the sequencer's adapter][begin][cDNA][the other end's oligo], read from either side."""
    s = _misread(lib, lib.seq(lib.r.randrange(10, 40)) + begin + cdna[: lib.r.randrange(350, 900)] + "CCCATGTACTCTGCGTTGATACCACTGCTT", rate)
    return s if lib.r.random() < 0.5 else s[::-1].translate(RC)


THREE_PRIME, FIVE_PRIME = ((12, 12, 12), "T" * 30), ((10, 10, 10, 10, 10, 10, 9, 11), "TTTCTTATATGGG")


@pytest.mark.parametrize("rate,kit", [(0.005, THREE_PRIME), (0.05, THREE_PRIME), (0.005, FIVE_PRIME), (0.05, FIVE_PRIME), (0.1, FIVE_PRIME)])
def test_long_reads_of_droplets(rate, kit):
    """A base lost or gained in the index moves what lies behind it, and not the barcode; one in the barcode moves its last base."""
    index, behind = kit
    lib = Library(17)
    ends = [tx[::-1].translate(RC) for tx in lib.tx]
    reads = [_long(lib, LEFT + lib.r.choice(lib.cells) + lib.seq(lib.r.choice(index)) + behind, lib.r.choices(ends, lib.weight)[0], rate) for _ in range(12000)]
    spec = infer_chemistry_from_streams([reads])
    assert (spec.mode, spec.cb_len, spec.umi_len) == ("long_read_single", 16, index[0]), spec
    anchor, _, spacer = spec.anchor_seq.partition("|")
    assert anchor == "CTTCCGATCT" and (spacer.startswith("TTTCTTATATGGG") if "CTTAT" in behind else not spacer), spec


@pytest.mark.parametrize("seed", range(3))
def test_stretches_behind_an_adapter_are_in_step(seed):
    """A base lost or gained in the index moves the spacer behind it. To move the reads for the spacer's sake would put their barcodes out of step."""
    lib = Library(seed, cells=400, genes=1)
    reads = [_misread(lib, lib.r.choice(lib.cells) + lib.seq(lib.r.choice((10,) * 8 + (9, 11))) + "TTTCTTATATGGG" + lib.tx[0], 0.03) for _ in range(12000)]
    o = read_layout_native([[s[:70] for s in reads], [s[70:161] for s in reads]], cut=True)
    assert o["name"] == [[0, 16]] and o["index"] == [16, 26], o


@pytest.mark.parametrize("seed", range(6))
def test_amplicon_of_three_genes_with_copies(seed):
    """Each cell holds mostly one gene, read from one base on: that reads of a cell are alike does not make its barcode transcript."""
    lib = Library(seed, cells=1500, genes=3)
    home, reads = {c: lib.r.randrange(3) for c in lib.cells}, []
    while len(reads) < 12000:
        c = lib.r.choice(lib.cells)
        molecule = c + lib.seq(10) + "TTTCTTATATGGG" + lib.tx[home[c] if lib.r.random() < 0.6 else lib.r.randrange(3)]
        reads += [_misread(lib, molecule, 0.02) for _ in range(lib.r.randint(1, 5))]
    lib.r.shuffle(reads)
    assert read_layout_native([[s[:70] for s in reads], [s[70:161] for s in reads]], cut=True)["name"] == [[0, 16]]


@pytest.mark.parametrize("seed", range(4))
def test_one_molecule_in_nearly_half_of_the_reads(seed):
    """It begins with T: the adapter and that T are no adapter, behind which all barcodes are a base short. It has no poly(T): what it has there is no spacer."""
    lib = Library(seed)
    ends = [tx[::-1].translate(RC) for tx in lib.tx]
    one = "T" + lib.seq(27), lib.r.choice(ends)
    other = lambda: (lib.r.choice(lib.cells) + lib.seq(12) + "T" * 30, lib.r.choices(ends, lib.weight)[0])
    pick = lambda: one if lib.r.random() < 0.45 else other()
    spec = infer_chemistry_from_streams([[_long(lib, LEFT + name, cdna, 0.01) for name, cdna in (pick() for _ in range(12000))]])
    assert (spec.anchor_seq, spec.cb_len, spec.umi_len) == ("CTTCCGATCT", 16, 12), spec


@pytest.mark.parametrize("seed", range(3))
def test_an_adapter_and_a_barcode_s_first_base_are_no_adapter(seed):
    """Most reads hold one molecule, which begins with A, and most barcodes begin with C: behind the adapter and that C every barcode is a base short."""
    lib = Library(seed)
    ends = [tx[::-1].translate(RC) for tx in lib.tx]
    one, weight = LEFT + "A" + lib.seq(59) + ends[0], [8 if c[0] == "C" else 1 for c in lib.cells]
    other = lambda: LEFT + lib.r.choices(lib.cells, weight)[0] + lib.seq(10) + "TTTCTTATATGGG" + lib.r.choices(ends, lib.weight)[0]
    spec = infer_chemistry_from_streams([[_long(lib, "", one if lib.r.random() < 0.56 else other(), 0.005) for _ in range(12000)]])
    assert spec.cb_len in (0, 16), spec


def test_free_bases_between_adapter_and_barcode():
    """The mapper finds a barcode by the constant bases in front of it. Where they are free, the library is refused."""
    lib = Library(0)
    ends = [tx[::-1].translate(RC) for tx in lib.tx]
    spec = infer_chemistry_from_streams([[_long(lib, LEFT + lib.seq(3) + lib.r.choice(lib.cells) + lib.seq(12) + "T" * 30, lib.r.choices(ends, lib.weight)[0], 0.005) for _ in range(12000)]])
    assert spec.mode == "long_read_no_cb" and spec.cb_len == 0, spec


def test_the_first_reads_of_a_long_read_file_may_be_poor():
    """They hold no adapter; the others do."""
    lib = Library(3)
    ends = [tx[::-1].translate(RC) for tx in lib.tx]
    good = [_long(lib, LEFT + lib.r.choice(lib.cells) + lib.seq(12) + "T" * 30, lib.r.choices(ends, lib.weight)[0], 0.02) for _ in range(10000)]
    spec = infer_chemistry_from_streams([[lib.seq(700) for _ in range(2000)] + good])
    assert (spec.anchor_seq, spec.cb_len, spec.umi_len) == ("CTTCCGATCT", 16, 12), spec


@pytest.mark.parametrize("seed", range(3))
def test_a_joint_in_a_few_forms_is_no_barcode(seed):
    """The joint in ONT's rapid adapter is read in a few forms, which come back in reads of any place. They tell one another's bases poorly."""
    lib = Library(seed)
    forms = {"TGATT": 40, "ACCAG": 38, "TGGAT": 22, "TGATC": 19, "ACCGG": 18, "TGATG": 15, "GCAAA": 11, "GCAAT": 9, "GCAGT": 8, "TGGTC": 8}
    joint = lambda: lib.r.choices(list(forms), forms.values())[0] + lib.seq(3)
    begin = lambda: "GCTTGGGTGTTTA" + joint() + "ATCGCCTACCGTGACAAGAAAGTTGTCGGTGTCTTTGTGACTTGCCTGTCGCTCTATCTTC" + "T" * 25
    spec = infer_chemistry_from_streams([[_long(lib, begin(), lib.r.choices(lib.tx, lib.weight)[0][lib.r.randrange(300) :], 0.03) for _ in range(12000)]])
    assert spec.mode == "long_read_no_cb" and spec.cb_len == 0, spec


@pytest.mark.parametrize("seed,rate", [(0, 0.05), (2, 0.05), (3, 0.05), (1, 0.08), (1, 0.1)])
def test_an_oligo_in_four_forms_is_no_barcode(seed, rate):
    """What stands behind a sample's oligo comes back in reads of any place, in a few forms with errors: the adapter goes on."""
    lib = Library(seed, cells=4, genes=200)
    forms = ("GCAATGAAGTCGCAGGGTTGGG", TSO + "T" * 25, "TTTCTGTTGGTGCTGATATTGCTGGG", "ACTTGCCTGTCGCTCTATCTTC" + "T" * 25)
    begin = lambda: "ACACTACGCTCTGACTACTATGCGTCGAGTAT" + lib.r.choice(forms)
    spec = infer_chemistry_from_streams([[_long(lib, begin(), lib.r.choices(lib.tx, lib.weight)[0][lib.r.randrange(300) :], rate) for _ in range(12000)]])
    assert spec.mode == "long_read_no_cb" and spec.cb_len == 0, spec


def test_molecules_read_one_behind_the_other():
    """Every read holds eight molecules, and so by chance every beginning of a barcode: the adapter still ends where the barcodes begin."""
    lib = Library(20)
    piece = lambda: LEFT + lib.r.choice(lib.cells) + lib.seq(12) + "T" * 30 + lib.seq(400) + "CCCATGTACTCTGCGTTGATACCACTGCTT"
    spec = infer_chemistry_from_streams([["".join(piece() for _ in range(8)) for _ in range(1500)]])
    assert (spec.mode, spec.cb_len, spec.umi_len, spec.concatemer) == ("long_read_concatemer", 16, 12, 8) and spec.anchor_seq == "CTTCCGATCT", spec


@pytest.mark.parametrize("rate", [0.005, 0.02])
@pytest.mark.parametrize("begin", [("AAGCAGTGGTATCAACGCAGAG", "TAC" + "T" * 25, "TACATGGG"), ("GTTACTATGTGCCTCAGCACTTAACC", "TTTCTGTTGGTGCTGATATTGCTGGG", "TACTTGCCTGTCGCTCTATCTTC" + "T" * 25)])
def test_bulk_long_reads_name_no_cell(begin, rate):
    """Oligos in two versions, with errors, come back in reads of any place, as a cell's barcode does."""
    lib = Library(1, cells=400, genes=1)
    spec = infer_chemistry_from_streams([[_long(lib, begin[0] + lib.r.choice(begin[1:]), lib.seq(900), rate) for _ in range(20000)]])
    assert spec.mode == "long_read_no_cb" and spec.cb_len == 0, spec


@pytest.mark.parametrize("seed", range(3))
def test_one_sequence_beside_many_is_no_name(seed):
    """Behind an oligo a quarter of the reads hold poly(T), with a few errors; what stands there in the others never comes back."""
    lib = Library(30 + seed, cells=1, genes=1)
    oligo = lambda: "TATCAACGCAGAGTAC"[lib.r.random() < 0.1 :] + ("T" * 25 if lib.r.random() < 0.25 else "ATGGG")
    spots = [((_misread(lib, oligo(), 0.005) + lib.seq(70))[:70], lib.seq(91)) for _ in range(5000)]
    assert not layout(spots)["named"]


# ------------------------------------------------------------------------------------------------------- invariances

def _split_pool(seed: int) -> list[tuple[str, ...]]:
    lib = Library(seed, cells=1)
    w = [[lib.seq(8) for _ in range(96)] for _ in range(3)]
    cells = [tuple(lib.r.randrange(96) for _ in range(3)) for _ in range(250)]
    spots = []
    for _ in range(8000):
        x, y, z = lib.r.choice(cells)
        s = lib.seq(10) + w[0][x] + "GTGGCCGATGTTTCGCATCGGCGTACGACT" + w[1][y] + "ATCCACGTGCTTGAGACTGTGG" + w[2][z] + "T" * 15
        spots.append((s[lib.r.choice((0, 0, 0, 1, 2)) :][:100], lib.cdna(75)))
    return spots


@pytest.mark.parametrize("make", [lambda: _split_pool(12), lambda: pool(Library(13, cells=600), [["ACGTTGCA", "TTGACCAG", "CAACGGTT", "GGTTAATC"]], 20000)])
def test_order_of_spots_and_threads_do_not_matter(make):
    spots = make()
    whole = layout(spots)
    assert whole["named"], whole
    for seed in range(3):
        again = spots[:]
        random.Random(seed).shuffle(again)
        assert layout(again) == whole
    assert read_layout_native(list(zip(*spots)), n_threads=1) == whole


def test_order_and_side_of_long_reads_do_not_matter():
    lib = Library(5)
    ends = [tx[::-1].translate(RC) for tx in lib.tx]
    reads = [_long(lib, LEFT + lib.r.choice(lib.cells) + lib.seq(12) + "T" * 30, lib.r.choices(ends, lib.weight)[0], 0.03) for _ in range(6000)]
    whole = infer_chemistry_from_streams([reads])
    assert whole.cb_len == 16, whole
    for seed in range(3):
        r = random.Random(seed)
        again = [s if r.random() < 0.5 else s[::-1].translate(RC) for s in reads]
        r.shuffle(again)
        assert infer_chemistry_from_streams([again]) == whole


def test_mates_may_come_in_either_order():
    spots = _split_pool(14)
    a, b = layout(spots), layout([s[::-1] for s in spots])
    assert (a["segments"], a["insert"]) == ([[0, 0]], 1) and (b["segments"], b["insert"]) == ([[1, 0]], 0)
    assert a["name"] == b["name"] and a["index"] == b["index"]
