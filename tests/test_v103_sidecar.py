"""The sidecar: junctions, 3' ends, unique-only counts and molecules outside of genes, beside an unchanged matrix."""
from __future__ import annotations

import json
import random
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import vernier
from vernier import Vernier
from vernier.chemistry import ChemistrySpec

pytestmark = pytest.mark.filterwarnings("ignore:Uniform read quality")

CHEM = dict(mode="standard_droplet", cb_stream=0, cdna_stream=1, cb_spans=[(0, 16)], umi_span=(16, 28), cb_len=16, umi_len=12)
RC = str.maketrans("ACGT", "TGCA")


def _rc(s: str) -> str:
    return s.translate(RC)[::-1]


def _seq(rng, n: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(n))


@pytest.fixture(scope="module")
def ref(tmp_path_factory):
    """Two chromosomes: gene P on + with three exons, gene M on - with two, and nothing beyond base 6000."""
    d = tmp_path_factory.mktemp("ref")
    rng = random.Random(103)
    c1, c2 = _seq(rng, 9000), _seq(rng, 9000)
    # canonical splice sites
    def site(c, a, b, minus=False):
        l, r = ("CT", "AC") if minus else ("GT", "AG")
        return c[:a] + l + c[a + 2:b - 2] + r + c[b:]
    c1 = site(site(c1, 700, 1200), 1500, 2100)
    c2 = site(c2, 900, 1700, minus=True)
    # poly(A) sites followed by no genomic A, so that a tail is untemplated
    c1 = c1[:2500] + "CGC" + c1[2503:]
    c2 = c2[:497] + "GCG" + c2[500:]
    (d / "g.fa").write_text(f">chr1\n{c1}\n>chr2\n{c2}\n")
    def tx(chrom, strand, g, exons):
        lo, hi = exons[0][0] + 1, exons[-1][1]
        a = f'gene_id "{g}"; gene_name "{g}";'
        rows = [f'{chrom}\tV\tgene\t{lo}\t{hi}\t.\t{strand}\t.\t{a}', f'{chrom}\tV\ttranscript\t{lo}\t{hi}\t.\t{strand}\t.\t{a} transcript_id "{g}t";']
        rows += [f'{chrom}\tV\texon\t{s + 1}\t{e}\t.\t{strand}\t.\t{a} transcript_id "{g}t";' for s, e in exons]
        return "\n".join(rows) + "\n"
    P, M = [(400, 700), (1200, 1500), (2100, 2500)], [(500, 900), (1700, 2100)]
    (d / "g.gtf").write_text(tx("chr1", "+", "P", P) + tx("chr2", "-", "M", M))
    v = Vernier.from_reference(d / "g.fa", d / "g.gtf", n_threads=2, save_index_path=d / "g.vidx")
    return dict(v=v, dir=d, c=(c1, c2), P=P, M=M)


def _spliced(ref, gene: str):
    """The transcript's sequence and, base by base, where it lies."""
    chrom, exons = (0, ref["P"]) if gene == "P" else (1, ref["M"])
    at = [p for s, e in exons for p in range(s, e)]
    s = "".join(ref["c"][chrom][p] for p in at)
    return (s, at) if gene == "P" else (_rc(s), at[::-1])


def _library(ref, seed: int, n_cells: int = 12, lanes: int = 1, barcodes=None):
    """FASTQ text by lane, and what the sidecar should say."""
    rng = random.Random(seed)
    cbs = barcodes or [_seq(rng, 16) for _ in range(n_cells)]
    out = [([], []) for _ in range(lanes)]
    truth = dict(junctions=Counter(), ends=Counter(), unique=Counter(), intron=Counter(), outside=Counter())
    nr = 0
    def emit(cb, umi, cdna):
        nonlocal nr
        a, b = out[rng.randrange(lanes)]
        a.append(f"@r{nr}\n{cb}{umi}\n+\n{'I' * 28}\n"); b.append(f"@r{nr}\n{cdna}\n+\n{'I' * len(cdna)}\n"); nr += 1
    for cb in cbs:
        for k in range(48):
            umi, kind = _seq(rng, 12), ("spliced", "tail", "intron", "outside", "antisense", "spliced")[k % 6]
            copies = 1 + rng.randrange(3)
            gene = "PM"[rng.randrange(2)]
            chrom, strand = (0, 1) if gene == "P" else (1, -1)
            s, at = _spliced(ref, gene)
            reads = []                                         # (sequence, positions 5' to 3', tail)
            clear = lambda w: all(12 <= i <= len(w) - 12 for i in range(1, len(w)) if abs(w[i] - w[i - 1]) > 1)
            if kind == "spliced":                              # a junction within a few bases of a read's end may be clipped
                base = rng.randrange(0, len(s) - 91 - 60)
                for _ in range(copies):
                    o = rng.choice([o for o in range(base, base + 60) if clear(at[o:o + 91])])
                    reads.append((s[o:o + 91], at[o:o + 91], False))
            elif kind == "tail":
                for _ in range(copies):
                    n = 55 + rng.randrange(10)
                    reads.append((s[-n:] + "A" * (91 - n), at[-n:], True))
                o = next(o for o in range(len(s) - 200, 0, -1) if clear(at[o:o + 91]))
                reads.append((s[o:o + 91], at[o:o + 91], False))
            elif kind == "intron":
                a, b = (1500, 2100) if gene == "P" else (900, 1700)
                o = rng.randrange(a + 20, b - 111)
                w = list(range(o, o + 91))
                q = "".join(ref["c"][chrom][p] for p in w)
                reads = [(q, w, False) if strand > 0 else (_rc(q), w[::-1], False)] * copies
            else:
                if kind == "outside":
                    chrom, strand, lo, hi = rng.randrange(2), rng.choice((1, -1)), 6000, 8800
                else:
                    strand, (lo, hi) = -strand, ((1210, 1400) if gene == "P" else (1710, 2000))
                o = rng.randrange(lo, hi)
                w = list(range(o, o + 91))
                q = "".join(ref["c"][chrom][p] for p in w)
                reads = [(q, w, False) if strand > 0 else (_rc(q), w[::-1], False)] * copies
            for q, _, _ in reads:
                emit(cb, umi, q)
            ends = [(tail, w[-1] * strand) for _, w, tail in reads]
            tail, end = max(ends)
            key = (chrom, abs(end) // 24, strand)
            if kind in ("outside", "antisense"):
                truth["outside"][(*key, kind == "antisense", tail, False)] += 1
                continue
            truth["unique"][(cb, gene)] += 1
            truth["ends"][(cb, *key, tail)] += 1
            jumps = {(min(x, y) + 1, max(x, y)) for _, w, _ in reads for x, y in zip(w, w[1:]) if abs(x - y) > 1}
            for a, b in jumps:
                truth["junctions"][(cb, chrom, a, b, strand)] += 1
            if kind == "intron":
                lo, hi = (400, 2500) if gene == "P" else (500, 2100)
                p = abs(end) // 24 * 24 + 12
                along = min(max(p - lo, 0), hi - lo - 1)
                truth["intron"][(gene, (along if strand > 0 else hi - lo - 1 - along) * 10 // (hi - lo))] += 1
    return ["".join(a) for a, _ in out], ["".join(b) for _, b in out], truth, cbs


def _write(d: Path, r1, r2):
    paths = ([], [])
    for i, (a, b) in enumerate(zip(r1, r2)):
        for m, text in enumerate((a, b)):
            p = d / f"L{i}_R{m + 1}.fq"
            p.write_text(text)
            paths[m].append(p)
    return paths


def _same_matrix(a, b):
    assert list(a.obs_names) == list(b.obs_names)
    for x, y in [(a.X, b.X), *((a.layers[k], b.layers[k]) for k in a.layers)]:
        assert np.array_equal(x.indptr, y.indptr) and np.array_equal(x.indices, y.indices) and np.array_equal(x.data, y.data)
    pd.testing.assert_frame_equal(a.obs, b.obs, check_exact=True)
    assert a.uns["vernier_provenance"]["counts_sha256"] == b.uns["vernier_provenance"]["counts_sha256"]


def _counters(sc, part=None):
    j, e = (sc.junctions, sc.cleavage) if part is None else (part["junctions"], part["cleavage"])
    names = sc.barcodes
    return dict(
        junctions=Counter({(names[r[0]], *map(int, r[1:5])): r[5] for r in j.itertuples(index=False)}),
        ends=Counter({(names[r[0]], *map(int, r[1:4]), bool(r[4])): r[5] for r in e.itertuples(index=False)}),
        outside=Counter({(*map(int, r[:3]), *map(bool, r[3:6])): r[6] for r in sc.intergenic.itertuples(index=False)}))


def test_sidecar_counts_the_molecules_that_were_simulated_and_leaves_the_matrix_alone(ref, tmp_path):
    r1, r2, truth, cbs = _library(ref, 1)
    fq = _write(tmp_path, r1, r2)
    v, chem = ref["v"], ChemistrySpec(**CHEM)
    plain = v.map_and_quantify(fq, chemistry=chem, protocol_strand="forward")
    ad = v.map_and_quantify(fq, chemistry=chem, protocol_strand="forward", save_sidecar=tmp_path / "s")
    _same_matrix(plain, ad)
    sc = vernier.read_sidecar(tmp_path / "s")
    assert list(sc.barcodes) == list(ad.obs_names) and list(sc.gene_ids) == list(ad.var_names) and sc.chrom_names == ["chr1", "chr2"]
    assert sc.meta["counts_sha256"] == ad.uns["vernier_provenance"]["counts_sha256"]
    got = _counters(sc)
    assert got["junctions"] == truth["junctions"]
    assert got["ends"] == truth["ends"]
    assert got["outside"] == truth["outside"]
    u = sc.unique_counts.toarray()
    assert {(sc.barcodes[i], sc.gene_ids[g]): u[i, g] for i, g in zip(*np.nonzero(u))} == dict(truth["unique"])
    i10 = sc.intronic_bins
    assert {(sc.gene_ids[g], b): int(i10[g, b]) for g, b in zip(*np.nonzero(i10))} == dict(truth["intron"])


@pytest.mark.parametrize("spill", [None, "40"])
def test_sidecar_is_the_same_file_for_any_number_of_threads_and_from_disk(ref, tmp_path, monkeypatch, spill):
    r1, r2, truth, _ = _library(ref, 2, n_cells=30)
    fq = _write(tmp_path, r1, r2)
    chem, files = ChemistrySpec(**CHEM), []
    monkeypatch.setenv("VERNIER_TMPDIR", str(tmp_path))
    if spill:
        monkeypatch.setenv("VERNIER_SPILL_RECORDS", spill)
    for nt in (1, 4, 16):
        v = Vernier.load_index(ref["dir"] / "g.vidx", n_threads=nt)
        v.map_and_quantify(fq, chemistry=chem, protocol_strand="forward", save_sidecar=tmp_path / f"t{nt}")
        files.append((tmp_path / f"t{nt}.sidecar").read_bytes())
    assert files[0] == files[1] == files[2]
    assert _counters(vernier.read_sidecar(tmp_path / "t1"))["junctions"] == truth["junctions"]
    assert not list(tmp_path.glob("vernier_qspill*"))


def _errors(rng, text: str, share: float, span) -> str:
    """Substitute one base of the barcode or UMI in a share of reads."""
    lines = text.split("\n")
    for i in range(1, len(lines), 4):
        if rng.random() < share:
            p = rng.randrange(*span)
            s = lines[i]
            lines[i] = s[:p] + rng.choice([b for b in "ACGT" if b != s[p]]) + s[p + 1:]
    return "\n".join(lines)


def test_lanes_merge_into_the_sidecar_of_the_whole(ref, tmp_path):
    """Copies of one molecule in several lanes, read with errors in barcode and UMI, count once."""
    r1, r2, truth, _ = _library(ref, 3, n_cells=25, lanes=3)
    rng = random.Random(33)
    r1 = [_errors(rng, _errors(rng, t, 0.05, (0, 16)), 0.05, (16, 28)) for t in r1]
    fq = _write(tmp_path, r1, r2)
    v, chem = ref["v"], ChemistrySpec(**CHEM)
    whole = v.map_and_quantify(fq, chemistry=chem, protocol_strand="forward", save_sidecar=tmp_path / "whole")
    shards = []
    for i in range(3):
        for name, kw in (("plain", {}), ("side", dict(save_sidecar=True))):
            sh = tmp_path / f"{name}{i}.vsh"
            v.map_and_quantify([fq[0][i], fq[1][i]], chemistry=chem, protocol_strand="forward", emit_shards=sh, **kw)
        shards.append(sh)
    assert not list(tmp_path.glob("plain*.vsc"))
    merged = v.merge_shards(shards[::-1], save_sidecar=tmp_path / "merged")
    _same_matrix(whole, merged)
    _same_matrix(v.merge_shards([tmp_path / f"plain{i}.vsh" for i in range(3)]), merged)
    a, b = (vernier.read_sidecar(tmp_path / k) for k in ("whole", "merged"))
    assert a.meta["content_sha256"] == b.meta["content_sha256"]
    assert a.unique_counts.sum() == pytest.approx(merged.X[a.retained].sum(), rel=1e-3)
    assert sum(_counters(b)["junctions"].values()) >= 0.97 * sum(truth["junctions"].values())

    with pytest.raises(FileNotFoundError, match="plain0.vsc"):
        v.merge_shards([tmp_path / "plain0.vsh"], save_sidecar=tmp_path / "x")
    beside = tmp_path / "side0.vsc"
    good = beside.read_bytes()
    for bad, why in ((good[:-40], "truncated|checksum|Corrupt"), (good[:200] + bytes([good[200] ^ 1]) + good[201:], "Corrupt"), ((tmp_path / "side1.vsc").read_bytes(), "Corrupt")):
        beside.write_bytes(bad)
        with pytest.raises(RuntimeError, match=why):
            v.merge_shards(shards, save_sidecar=tmp_path / "x")
    v.merge_shards(shards)                                     # without a sidecar nobody reads them


def test_lanes_whose_archives_number_their_reads_differently_merge(ref, tmp_path):
    """ERR11588454 and ERR11588459: one lane was deposited with its index read, so that its reads are 2 and 3, not 1 and 2."""
    r1, r2, _, cbs = _library(ref, 4, lanes=2)
    fq = _write(tmp_path, r1, r2)
    v = ref["v"]
    def lane(i, name, strand="forward", **kw):
        sh = tmp_path / f"{name}.vsh"
        v.map_and_quantify([fq[0][i], fq[1][i]], chemistry=ChemistrySpec(**{**CHEM, **kw}), protocol_strand=strand, emit_shards=sh)
        return sh
    a, b, same = lane(0, "a", segments="1:0|2:0"), lane(1, "b", segments="2:0|3:0"), lane(1, "same", segments="1:0|2:0")
    want = v.merge_shards([a, same])
    _same_matrix(want, v.merge_shards([a, b]))
    _same_matrix(want, v.merge_shards([b, a]))
    for name, kw in (("spans", dict(cb_spans=[(0, 14)], cb_len=14)), ("umi", dict(umi_span=(16, 26), umi_len=10)), ("mode", dict(mode="other_droplet")),
                     ("anchor", dict(anchor_seq="ACGT")), ("strand", dict(strand="unstranded"))):
        other = lane(1, name, segments="2:0|3:0", **kw)
        with pytest.raises(RuntimeError, match="layout mismatch"):
            v.merge_shards([a, other])


def test_reads_without_umis_and_plates_with_both_kinds(ref, tmp_path):
    rng = random.Random(5)
    v = ref["v"]
    s, at = _spliced(ref, "P")
    j = Counter()
    cells = []
    for c in range(3):
        a, b = [], []
        for i in range(150):
            o = rng.randrange(0, len(s) - 220)
            w1, w2 = at[o:o + 75], at[o + 140:o + 215]
            a.append(f"@{i}\n{s[o:o + 75]}\n+\n{'I' * 75}\n"); b.append(f"@{i}\n{_rc(s[o + 140:o + 215])}\n+\n{'I' * 75}\n")
            for w in (w1, w2):
                for x, y in zip(w, w[1:]):
                    if y - x > 1: j[(c, x + 1, y)] += 1
        (tmp_path / f"cell{c}_1.fq").write_text("".join(a)); (tmp_path / f"cell{c}_2.fq").write_text("".join(b))
        cells.append((tmp_path / f"cell{c}_1.fq", tmp_path / f"cell{c}_2.fq"))
    fq = ([x for x, _ in cells], [y for _, y in cells])
    chem = ChemistrySpec(mode="paired_no_cb", cb_stream=None, cdna_stream=0, cb_spans=[], umi_span=None, cb_len=0, umi_len=0)
    kw = dict(chemistry=chem, protocol_strand="unstranded", allow_unbarcoded=True)
    plain, ad = v.map_and_quantify(fq, **kw), v.map_and_quantify(fq, save_sidecar=tmp_path / "ss2", **kw)
    _same_matrix(plain, ad)
    sc = vernier.read_sidecar(tmp_path / "ss2")
    got = Counter({(int(sc.barcodes[r.barcode_idx].removeprefix("cell").split("_")[0]), r.start, r.end): r.umi_count for r in sc.junctions.itertuples()})
    assert sc.meta["has_umi"] is False and set(sc.junctions.strand) == {1}
    assert sum((got - j).values()) == 0 and sum(got.values()) >= 0.9 * sum(j.values())     # overhangs of a few bases stay clipped
    assert sc.cleavage.untemplated_polyA_flag.all()

    # Smart-seq3: tagged reads are molecules, the others internal reads
    tag, a, b, n_tag, n_int = "ATTGCGCAATG", [], [], 0, 0
    for i in range(200):
        o = rng.randrange(0, len(s) - 260)
        mate = _rc(s[o + 150:o + 240])
        if i % 2:
            r = tag + _seq(rng, 8) + "GGG" + s[o:o + 90]; n_tag += 1
        else:
            r = s[o:o + 112]; n_int += 1
        a.append(f"@{i}\n{r}\n+\n{'I' * len(r)}\n"); b.append(f"@{i}\n{mate}\n+\n{'I' * 90}\n")
    (tmp_path / "p_1.fq").write_text("".join(a)); (tmp_path / "p_2.fq").write_text("".join(b))
    chem = ChemistrySpec(mode="smartseq3_umi", cb_stream=None, cdna_stream=0, cb_spans=[], umi_span=(11, 19), cb_len=0, umi_len=8, anchor_seq=f"{tag}|GGG")
    kw = dict(chemistry=chem, allow_unbarcoded=True)
    fq = [tmp_path / "p_1.fq", tmp_path / "p_2.fq"]
    plain, ad = v.map_and_quantify(fq, **kw), v.map_and_quantify(fq, save_sidecar=tmp_path / "ss3", **kw)
    _same_matrix(plain, ad)
    sc = vernier.read_sidecar(tmp_path / "ss3")
    assert sc.unique_counts.sum() == pytest.approx(ad.X.sum(), rel=0.01) and sc.unique_counts.sum() <= n_tag
    assert sc.internal["unique_counts"].sum() == pytest.approx(ad.layers["internal_reads"].sum(), rel=0.01)
    assert sc.junctions.umi_count.sum() > 20 and sc.internal["junctions"].umi_count.sum() > 20
    v.map_and_quantify(fq, emit_shards=tmp_path / "p.vsh", save_sidecar=True, **kw)
    _same_matrix(ad, v.merge_shards([tmp_path / "p.vsh"], save_sidecar=tmp_path / "ss3m"))
    assert vernier.read_sidecar(tmp_path / "ss3m").meta["content_sha256"] == sc.meta["content_sha256"]


def test_small_barcodes_are_left_out_unless_asked_for(ref, tmp_path):
    r1, r2, _, cbs = _library(ref, 6, n_cells=8)
    rng = random.Random(66)
    s, _ = _spliced(ref, "P")
    r1[0] += "".join(f"@x{i}\n{_seq(rng, 28)}\n+\n{'I' * 28}\n" for i in range(50))
    r2[0] += "".join(f"@x{i}\n{s[250:341]}\n+\n{'I' * 91}\n" for i in range(50))
    fq = _write(tmp_path, r1, r2)
    v, chem = ref["v"], ChemistrySpec(**CHEM)
    kw = dict(chemistry=chem, protocol_strand="forward")
    ad = v.map_and_quantify(fq, save_sidecar=tmp_path / "ten", **kw)
    v.map_and_quantify(fq, save_sidecar=tmp_path / "all", sidecar_min_umis=0, **kw)
    ten, every = vernier.read_sidecar(tmp_path / "ten"), vernier.read_sidecar(tmp_path / "all.sidecar")
    big = (ad.obs.n_umis >= 10) | (ad.obs.p_cell >= 0.5)
    assert np.array_equal(ten.retained, big) and every.retained.all() and len(every.barcodes) == len(ten.barcodes) == ad.n_obs
    want = every.junctions[big.to_numpy()[every.junctions.barcode_idx]].reset_index(drop=True)
    pd.testing.assert_frame_equal(ten.junctions, want)
    pd.testing.assert_frame_equal(ten.intergenic, every.intergenic)


def test_file_without_zstandard_and_damage(ref, tmp_path, monkeypatch):
    from vernier import _sidecar
    from vernier._sidecar import sidecar_path
    r1, r2, _, _ = _library(ref, 7, n_cells=4)
    fq = _write(tmp_path, r1, r2)
    kw = dict(chemistry=ChemistrySpec(**CHEM), protocol_strand="forward")
    ref["v"].map_and_quantify(fq, save_sidecar=f"{tmp_path}/", **kw)
    assert sidecar_path(tmp_path) == tmp_path / "vernier.sidecar" and (tmp_path / "vernier.sidecar").is_file()
    first = vernier.read_sidecar(tmp_path)
    with monkeypatch.context() as m:
        m.setattr(_sidecar, "_zstd", lambda: None)
        ref["v"].map_and_quantify(fq, save_sidecar=tmp_path / "z", **kw)
        z = vernier.read_sidecar(tmp_path / "z")
    assert z.meta["codec"] == "zlib" and z.meta["content_sha256"] == first.meta["content_sha256"]
    pd.testing.assert_frame_equal(z.junctions, first.junctions)
    raw = bytearray((tmp_path / "z.sidecar").read_bytes())
    raw[-3] ^= 0xFF
    (tmp_path / "bad.sidecar").write_bytes(raw)
    with pytest.raises(Exception):
        vernier.read_sidecar(tmp_path / "bad")
    # nothing assigned at all
    (tmp_path / "n1.fq").write_text("".join(f"@{i}\n{'ACGT' * 7}\n+\n{'I' * 28}\n" for i in range(30)))
    (tmp_path / "n2.fq").write_text("".join(f"@{i}\n{_seq(random.Random(i), 91)}\n+\n{'I' * 91}\n" for i in range(30)))
    ad = ref["v"].map_and_quantify([tmp_path / "n1.fq", tmp_path / "n2.fq"], save_sidecar=tmp_path / "none", **kw)
    assert len(vernier.read_sidecar(tmp_path / "none").junctions) == 0 and ad.n_obs == 0


def test_command_line(ref, tmp_path, capsys):
    from vernier.cli import main
    r1, r2, _, _ = _library(ref, 8, n_cells=40)
    fq = _write(tmp_path, r1, r2)
    probe = tmp_path / "p.json"
    probe.write_text(json.dumps({"inferred_layout": ChemistrySpec(**CHEM).to_dict()}))
    x = ["-x", str(ref["dir"] / "g.vidx"), "-t", "2"]
    files = [str(fq[0][0]), str(fq[1][0])]
    assert main(["map", *x, "--strand", "forward", "--layout-from", str(probe), "-o", str(tmp_path / "a.h5ad"), "--save-sidecar", str(tmp_path / "a"), *files]) == 0
    capsys.readouterr()
    assert main(["map", *x, "--strand", "forward", "--layout-from", str(probe), "--emit-shards", str(tmp_path / "b.vsh"), "--save-sidecar", "1", *files]) == 0
    assert json.loads(capsys.readouterr().out)["sidecar_shard_path"] == str(tmp_path / "b.vsc")
    assert main(["merge", *x, "-o", str(tmp_path / "b.h5ad"), "--save-sidecar", str(tmp_path / "b"), str(tmp_path / "b.vsh")]) == 0
    a, b = vernier.read_sidecar(tmp_path / "a"), vernier.read_sidecar(tmp_path / "b")
    assert a.meta["content_sha256"] == b.meta["content_sha256"]
    with pytest.raises(ValueError, match="before merging"):
        vernier.read_sidecar(tmp_path / "b.vsc")
