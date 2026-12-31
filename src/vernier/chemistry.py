"""How the reads of a library name cell and molecule, found from the reads alone.

Reads of a spot are read by one law, whatever the kit (`_native/vernier_layout.hpp`): the layout is the shortest way to write
them down. A stretch that repeats as cells do is the cell's name, a stretch that pieces of other cells' reads explain is the
transcript, constant stretches are linkers, and what nothing explains beside the name counts molecules.

What is left to this module: long reads, whose barcode has to be cut out from behind an adapter first; Smart-seq3, whose tag
says "this read counts a molecule" and not which cell; and saying plainly why a library cannot be counted.
"""
from __future__ import annotations

from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path
from typing import Sequence

import numpy as np

from ._native_bridge import probe_fastqs_native, read_layout_native

TSO_CORE_SEQ = "AGTGGTATCAACGCAGAGTAC"
LINKED_TAG = "__LINKED__ "
MIN_INSERT = 30                                       # bases: a shorter read, or a shorter oligo in its place, is no transcript to map
CONSTANT = 0.625                                      # share of the reads: midway between even use of four bases and one base only


class UnresolvedChemistryError(ValueError):
    """Structured error raised when blind chemistry detection cannot resolve a valid barcode layout."""

    def __init__(self, message: str, *, status: str = "unresolved_chemistry", exit_code: int = 3, diagnostics: dict | None = None):
        super().__init__(message)
        self.status = status
        self.exit_code = int(exit_code)
        self.diagnostics = diagnostics or {}


def detect_tso_concatemer(seqs: Sequence[str], max_check: int = 2000) -> dict[str, float | int | str]:
    """Detect template-switching oligo (TSO) concatemer artifacts (>=2 copies of TSO core in a read)."""
    n_chk = min(len(seqs), max_check)
    if n_chk == 0:
        return {"core_seq": TSO_CORE_SEQ, "reads_checked": 0, "core_fraction": 0.0, "concatemer_2plus_fraction": 0.0}
    n_core = 0
    n_conc = 0
    rc_core = "GTACTCTGCGTTGATACCACT"
    for s in seqs[:n_chk]:
        su = s.upper()
        c = su.count(TSO_CORE_SEQ) + su.count(rc_core)
        if c >= 1:
            n_core += 1
        if c >= 2:
            n_conc += 1
    return {
        "core_seq": TSO_CORE_SEQ,
        "reads_checked": int(n_chk),
        "core_fraction": round(n_core / n_chk, 4),
        "concatemer_2plus_fraction": round(n_conc / n_chk, 4),
    }


@dataclass
class ChemistrySpec:
    mode: str
    cb_stream: int | None = None
    cdna_stream: int | str | None = None
    cb_spans: list[tuple[int, int]] = field(default_factory=list)
    umi_span: tuple[int, int] | None = None
    cb_len: int = 0
    umi_len: int = 0
    anchor_seq: str = ""
    anchor_spec: str = ""
    anchor_relative: bool = False
    concatemer: int = 1
    strand: str = "auto"
    pilot_reads: int = 0
    cdna_median_len: int = 0
    segments: str = ""                                # which segments of an archive's spot make up its two reads: "0:8,2:0|3:0"
    tags: bool = False                                # most inserts are one short oligo each: antibody tags or guides
    evidence: dict = field(default_factory=dict)      # what the layout rests on, see `read_layout_native`

    def __post_init__(self) -> None:
        # Reads are matched in the T alphabet, so anchors from a seqspec or saved layout must be too.
        self.anchor_seq = _canon_seq(self.anchor_seq)
        self.anchor_spec = _canon_seq(self.anchor_spec)

    def to_dict(self) -> dict:
        return {
            "mode": self.mode,
            "cb_stream": self.cb_stream,
            "cdna_stream": self.cdna_stream,
            "cb_spans": [list(x) for x in self.cb_spans],
            "umi_span": list(self.umi_span) if self.umi_span else None,
            "cb_len": self.cb_len,
            "umi_len": self.umi_len,
            "anchor_seq": self.anchor_seq,
            "anchor_spec": self.anchor_spec,
            "anchor_relative": self.anchor_relative,
            "concatemer": self.concatemer,
            "strand": self.strand,
            "pilot_reads": self.pilot_reads,
            "segments": self.segments,
            "tags": self.tags,
            "evidence": dict(self.evidence),
        }

    @classmethod
    def from_probe_json(cls, source: str | Path | dict) -> "ChemistrySpec":
        """Build a locked ChemistrySpec directly from `vernier probe --json` output (for --layout-from)."""
        import json as _json
        if isinstance(source, (str, Path)):
            data = _json.loads(Path(source).read_text(encoding="utf-8"))
        else:
            data = dict(source)
        lay = data.get("inferred_layout") if isinstance(data.get("inferred_layout"), dict) else data
        if not isinstance(lay, dict) or not lay.get("mode") or lay.get("mode") == "unresolved":
            raise ValueError(f"Probe JSON does not contain a resolved chemistry layout (status={data.get('status')!r})")
        if lay["mode"] == "anchor_relative_stagger" or (
            "segments" not in lay and sum(bool(s.get("selected")) for s in (data.get("sra_segments") or [])) > 2
        ):
            raise ValueError("This layout was saved by an earlier version: probe the library again")
        cb_spans = [(int(a), int(b)) for a, b in (lay.get("cb_spans") or [])]
        u_raw = lay.get("umi_span")
        umi_span = (int(u_raw[0]), int(u_raw[1])) if u_raw is not None else None
        return cls(
            mode=str(lay["mode"]),
            cb_stream=(int(lay["cb_stream"]) if lay.get("cb_stream") is not None else None),
            cdna_stream=(lay.get("cdna_stream") if isinstance(lay.get("cdna_stream"), str) else (int(lay["cdna_stream"]) if lay.get("cdna_stream") is not None else 0)),
            cb_spans=cb_spans,
            umi_span=umi_span,
            cb_len=int(lay.get("cb_len", sum(b - a for a, b in cb_spans))),
            umi_len=int(lay.get("umi_len", (umi_span[1] - umi_span[0]) if umi_span else 0)),
            anchor_seq=str(lay.get("anchor_seq", "")),
            anchor_spec=str(lay.get("anchor_spec", "")),
            anchor_relative=bool(lay.get("anchor_relative", False)),
            concatemer=int(lay.get("concatemer", 1)),
            pilot_reads=int(data.get("reads_inspected", 0) or 0),
            segments=str(lay.get("segments") or ""),
        )


def _canon_seq(line: str) -> str:
    """Canonical read alphabet shared with the native FASTQ reader: uppercase, RNA 'U' spelled 'T'."""
    return line.strip().upper().replace("U", "T")


def _is_clean_read(s: str) -> bool:
    """At most a fifth N, and not one letter throughout: two-colour instruments write G where they see no signal."""
    return bool(s) and s.count("N") * 5 <= len(s) and max(s.count(b) for b in "ACGT") * 5 <= len(s) * 4


def _pos_entropy_and_cov(seqs: Sequence[str], max_len: int) -> tuple[np.ndarray, np.ndarray]:
    counts = np.zeros((max_len, 4), dtype=np.float64)
    seq_tot = np.zeros(max_len, dtype=np.float64)
    if seqs and all(len(s) >= max_len for s in seqs):
        mat = np.frombuffer("".join(s[:max_len].upper() for s in seqs).encode("ascii"), dtype=np.uint8).reshape(len(seqs), max_len)
        counts[:, 0] = np.sum(mat == 65, axis=0)
        counts[:, 1] = np.sum(mat == 67, axis=0)
        counts[:, 2] = np.sum(mat == 71, axis=0)
        counts[:, 3] = np.sum((mat == 84) | (mat == 85), axis=0)
        seq_tot[:] = float(len(seqs))
        # Ambiguous IUPAC bases ('N') carry maximum-entropy uniform prior (0.25 over A/C/G/T)
        n_ambig = np.maximum(0.0, seq_tot - counts.sum(axis=1))
        counts += 0.25 * n_ambig[:, None]
    else:
        bmap = {"A": 0, "a": 0, "C": 1, "c": 1, "G": 2, "g": 2, "T": 3, "t": 3, "U": 3, "u": 3}
        for s in seqs:
            L = min(len(s), max_len)
            for i in range(L):
                seq_tot[i] += 1.0
                v = bmap.get(s[i], -1)
                if v >= 0:
                    counts[i, v] += 1.0
                else:
                    counts[i, :] += 0.25
    cov = seq_tot / max(1.0, float(len(seqs)))
    p = np.divide(counts, np.maximum(seq_tot[:, None], 1.0))
    with np.errstate(divide="ignore", invalid="ignore"):
        H = -np.sum(np.where(p > 0, p * np.log2(p), 0.0), axis=1)
    return H, cov


def _detect_5p_umi_tag(seqs: Sequence[str]) -> tuple[str, int, str] | None:
    """Blindly detect a dual-read-class 5' UMI-tag architecture (e.g. Smart-seq3 / Smart-seq3xpress):
    a conserved >=8-bp 5'-anchored tag at pos 0 present on >=2% of reads (no upper cap),
    immediately followed by a high-entropy UMI (4-16 bp, H >= 1.4), a conserved spacer (2-8 bp, H < 0.8),
    and variable cDNA (mean H >= 1.3 across the next 10 bp). Returns (tag, umi_len, spacer) or None.
    """
    n_s = min(4000, len(seqs))
    sample = [s for s in (seqs[(i * len(seqs)) // n_s] for i in range(n_s)) if len(s) >= 40] if n_s > 0 else []
    if len(sample) < 100:
        return None
    k8_cnt = Counter(s[:8] for s in sample if "N" not in s[:8] and len(set(s[:8])) >= 3)
    if not k8_cnt:
        return None
    top_k8, n_hits = k8_cnt.most_common(1)[0]
    frac = n_hits / len(sample)
    if frac < 0.02 or n_hits < 20:
        return None
    tagged = [s for s in sample if s.startswith(top_k8)]
    L_chk = min(48, int(np.median([len(s) for s in tagged])))
    if L_chk < 26:
        return None
    H_t, _ = _pos_entropy_and_cov(tagged, L_chk)
    # 1. Extend conserved 5' tag rightward from pos 8 while H < 0.6
    tag_len = 8
    while tag_len < L_chk - 16 and H_t[tag_len] < 0.6:
        tag_len += 1
    tag = "".join(Counter(s[p] for s in tagged if len(s) > p and s[p] in "ACGT").most_common(1)[0][0] for p in range(tag_len))
    if len(set(tag)) < 3:
        return None
    # 2. High-entropy UMI span immediately following tag
    u0 = tag_len
    u1 = u0
    while u1 < L_chk - 12 and H_t[u1] >= 1.4:
        u1 += 1
    umi_len = u1 - u0
    if not (4 <= umi_len <= 16):
        return None
    # 3. Conserved spacer immediately following UMI (e.g. GGG on Smart-seq3 / Smart-seq3xpress)
    sp0 = u1
    sp1 = sp0
    while sp1 < L_chk - 10 and H_t[sp1] < 0.8:
        sp1 += 1
    sp_len = sp1 - sp0
    if not (2 <= sp_len <= 8):
        return None
    spacer = "".join(Counter(s[p] for s in tagged if len(s) > p and s[p] in "ACGT").most_common(1)[0][0] for p in range(sp0, sp1))
    # 4. Variable cDNA immediately following spacer
    if sp1 + 10 > L_chk or float(np.mean(H_t[sp1 : sp1 + 10])) < 1.3:
        return None
    return tag, umi_len, spacer


def infer_chemistry(fastq_paths: Sequence[str | Path | Sequence[str | Path]], max_reads: int = 160000, n_threads: int = 0) -> ChemistrySpec:
    """The layout of a library: one path (long or single reads, or a local .sra), or two paths (or two lists of lanes) of read pairs."""
    lists = [[str(p) for p in item] if isinstance(item, (list, tuple)) else [str(item)] for item in fastq_paths]
    if not (1 <= len(lists) <= 2):
        raise ValueError(f"Expected 1 or 2 FASTQ streams, got {len(lists)}")
    stats, streams = probe_fastqs_native(lists[0], lists[1] if len(lists) == 2 else None, max_reads=max_reads, n_threads=n_threads, need_pilot=False)
    if not stats.get("ok", False):
        raise RuntimeError(stats.get("error") or f"Could not read {lists[0][0]}")
    return infer_chemistry_from_streams(streams, layout=stats.get("layout"), archive=bool(stats.get("is_sra")), n_threads=n_threads)


def infer_chemistry_from_streams(streams: Sequence[Sequence[str]], *, layout: dict | None = None, archive: bool = False, n_threads: int = 0) -> ChemistrySpec:
    """The layout of a library from a pilot of its reads: one list of single reads, or two lists of mates.

    `layout` is what `probe_fastqs_native` found in the same reads (if it names a cell, no reads are needed), and `archive` says
    that they come from an .sra file, whose spots may hold more reads than the two that are handed on.
    """
    if not (1 <= len(streams) <= 2):
        raise ValueError(f"Expected 1 or 2 FASTQ streams, got {len(streams)}")
    n = len(streams[0])
    length = [int(np.median([len(s) for s in st if s] or [0])) for st in streams]      # a mate that was not sequenced has none
    if len(streams) == 1:
        if length[0] >= 200:
            return _long_read_layout(streams[0])
        return _smartseq3(streams) or ChemistrySpec(mode="single_end_no_cb", cdna_stream=0, pilot_reads=n)

    lay = layout if layout is not None else read_layout_native(streams, n_threads=n_threads)
    if lay["named"]:
        cb = 0 if lay["first"] else 1
        spans = [(int(a), int(b)) for a, b in lay["name"]]
        umi = (int(lay["index"][0]), int(lay["index"][1])) if lay["index"] else None
        return ChemistrySpec(
            mode="combinatorial" if lay["linked"] or len(spans) > 1 else "standard_droplet",
            cb_stream=cb, cdna_stream=1 - cb, cb_spans=spans, umi_span=umi,
            cb_len=sum(b - a for a, b in spans), umi_len=(umi[1] - umi[0]) if umi else 0,
            anchor_spec=LINKED_TAG + lay["linked"] if lay["linked"] else "", segments=lay["reads"] if archive else "",
            pilot_reads=int(lay["spots"]), cdna_median_len=int(lay["insert_len"]), tags=bool(lay["tags"]),
            evidence={k: lay[k] for k in ("confidence", "cells", "saved", "pieces", "in_place", "free", "bases")},
        )

    # Nothing names a cell: a plate's or a bulk library's file, or one whose barcode was lost.
    clean = [i for i in range(n) if _is_clean_read(streams[0][i]) and _is_clean_read(streams[1][i])]
    pilot = [[st[i] for i in clean] for st in streams] if len(clean) >= min(500, n) else streams
    tagged = _smartseq3(pilot)
    if tagged is not None:
        return tagged
    tso = detect_tso_concatemer(pilot[int(length[1] >= length[0])])
    if float(tso["concatemer_2plus_fraction"]) >= 0.50:
        raise UnresolvedChemistryError(
            f"VERNIER detected a TSO concatemer artifact ({tso['concatemer_2plus_fraction'] * 100:.1f}% of reads contain >=2 TSO copies; cb_len=0).",
            status="tso_concatemer_artifact", diagnostics={"tso_diagnostics": tso},
        )
    for i, st in enumerate(streams):
        one_base = sum(max(map(x.count, "ACGT")) > CONSTANT * len(x) for x in st) / max(1, len(st))
        if one_base > 0.5:
            raise UnresolvedChemistryError(
                f"VERNIER found no barcode: read {i + 1} is one base repeated in {100 * one_base:.0f}% of reads, so it failed or its barcode was not sequenced (cb_len=0).",
                status="no_barcode", diagnostics={"read": i + 1, "one_base_fraction": round(one_base, 4)},
            )
    if lay["tags"] or min(length) < MIN_INSERT:
        raise UnresolvedChemistryError(
            "VERNIER found no cell barcode (cb_len=0), and " + ("the inserts are short oligos: antibody tags or guides." if lay["tags"] else "one of the reads is too short to be a transcript's.")
            + " Provide a declarative --seqspec YAML file, --layout-from a sibling run, or an explicit ChemistrySpec.",
            status="atac_or_short_tag_only" if lay["tags"] or max(length) < MIN_INSERT else "unresolved_chemistry", diagnostics={"read_lengths": length},
        )
    return ChemistrySpec(mode="paired_no_cb", cdna_stream="paired", pilot_reads=n)


def _smartseq3(streams: Sequence[Sequence[str]]) -> ChemistrySpec | None:
    """Reads that begin with a tag and a molecule's index, beside reads that do not; every file is one cell."""
    hits = [(found, i) for i, st in enumerate(streams) if (found := _detect_5p_umi_tag(st)) is not None]
    if not hits:
        return None
    (tag, n_umi, spacer), i = min(hits, key=lambda x: (-len(x[0][0]), x[0][0], x[0][2]))
    return ChemistrySpec(
        mode="smartseq3_umi", cdna_stream=i, umi_span=(len(tag), len(tag) + n_umi), umi_len=n_umi,
        anchor_seq=f"{tag}|{spacer}", pilot_reads=len(streams[i]),
    )


_COMPLEMENT = str.maketrans("ACGTUNacgtun", "TGCAANtgcaan")
KNOWN = 0.8                                           # known but for reading errors, as in the law
MOLECULE = 1600                                       # bases of a long cDNA: a read that holds many counts as many


def _adapters(reads: Sequence[str], k: int = 10) -> list[str]:
    """Constant stretches of `k` bases or more that a tenth of the sequences hold (if they are both sides of a read, a fifth of the
    reads): words that overlap, as long as most copies go on alike.

    A word whose last base varies behind the others runs from an adapter into what follows it, a barcode for one, and is none.
    """
    held: Counter[str] = Counter()
    seen: Counter[str] = Counter()
    for s in reads:
        words = [s[i : i + k] for i in range(len(s) - k + 1)]
        held.update(set(words))
        seen.update(words)
    left = {
        w: c for w, c in held.items()
        if c >= 0.1 * len(reads) and len(set(w)) >= 3 and "N" not in w and seen[w] >= CONSTANT * sum(seen[w[:-1] + b] for b in "ACGT")
    }
    found: list[str] = []
    while left:
        adapter = max(left, key=lambda w: (left[w], w))
        del left[adapter]
        for ahead in (True, False):
            while True:
                edge = adapter[-k:] if ahead else adapter[:k]
                w = max((edge[1:] + b if ahead else b + edge[:-1] for b in "ACGT"), key=lambda w: (seen[w] if w in left else 0, w))
                if w not in left or seen[w] < CONSTANT * seen[edge]:
                    break
                del left[w]
                adapter = adapter + w[-1] if ahead else w[0] + adapter
        found.append(adapter)
    return found


def _behind(reads: Sequence[str], tail: str) -> tuple[list[str], list[str], int]:
    """What follows the copies of an adapter, 70 bases that may name a cell and 91 of cDNA, and how many reads hold it."""
    technical: list[str] = []
    cdna: list[str] = []
    held = 0
    for s in reads:
        at = s.find(tail)
        held += at >= 0
        while at >= 0:
            a = at + len(tail)
            if a + 161 <= len(s):
                technical.append(s[a : a + 70])
                cdna.append(s[a + 70 : a + 161])
            at = s.find(tail, a)
        if len(technical) >= 40000:
            break
    return technical, cdna, held


def _ends(technical: Sequence[str], held: int, k: int = 5, room: int = 6) -> bool:
    """Do most reads that hold an adapter go on, and with free bases?

    It goes on itself where a word that a tenth of them share begins before a barcode and an index, of three bases each, have
    room. Five bases are the shortest word that chance puts there in less than a hundredth of the reads, and that most noisy
    reads hold unharmed.
    """
    words = [{s[i : i + k] for i in range(room)} for s in technical]
    common = Counter(w for ws in words for w in ws)
    return 2 * sum(all(common[w] < 0.1 * len(words) for w in ws) for ws in words) >= max(held, len(words), 1)


def _long_read_layout(reads: Sequence[str]) -> ChemistrySpec:
    """Long reads (ONT, PacBio, concatenated or not): [adapter][barcode][index][poly(T) or spacer][cDNA], in either direction.

    What lies behind every adapter that has ended is read like the two mates of a short read. Between adapter and barcode lie
    constant bases only. Many places are asked, so a barcode must be sure: its bases are known from one another but for reading
    errors. The barcode's adapter is the one whose names save most bits over all reads.
    """
    # Both sides of every read. The order is the same whatever the file's order and the side a read was read from, and its first
    # few reads, which hold as many bases as 500 molecules, are spread over all of them.
    reads = [_canon_seq(s) for s in reads]
    sides = sorted((min(s, t), max(s, t)) for s in reads for t in [s.translate(_COMPLEMENT)[::-1]])
    step = max(1, sum(map(len, reads)) // (500 * MOLECULE))
    both = [s for k in range(step) for pair in sides[k::step] for s in pair]
    few = 2 * len(sides[::step])
    best: tuple[float, str, dict, float, list[str]] | None = None
    for adapter in _adapters(both[:few]):
        technical, _, held = _behind(both[:few], adapter[-10:])
        if not _ends(technical, held):
            continue
        technical, cdna, held = _behind(both, adapter[-10:])
        if len(technical) < 100:
            continue
        lay = read_layout_native([technical, cdna], cut=True)
        if not (lay["named"] and lay["confidence"] >= KNOWN and len(lay["name"]) == 1 and lay["index"]):
            continue
        # A base lost or gained in the barcode moves its last bases: those that the cell does not leave free are the barcode's too.
        (a, b), (c, _) = lay["name"][0], lay["index"]
        between, saved = lay["bases"][:a], lay["saved"] * len(technical)
        if b <= c and set(lay["bases"][b:c]) <= {"."} and set(between) <= set("ACGT") and (best is None or saved > best[0]):
            best = (saved, adapter + between, lay, len(technical) / held, technical[:2000])
    if best is None:
        return ChemistrySpec(mode="long_read_no_cb", cdna_stream=0, pilot_reads=len(reads))
    _, adapter, lay, copies, technical = best
    a, (b, u) = lay["name"][0][0], lay["index"]
    # What stands behind the index in more reads than poly(T) does.
    behind = [x[u : u + 16] for x in technical]
    spacer = next(iter(_adapters(behind)), "")
    if sum("T" * 6 in x for x in behind) >= sum(spacer[:8] in x for x in behind):
        spacer = ""
    concatemer = max(1, round(copies)) if copies >= 1.8 else 1
    return ChemistrySpec(
        mode="long_read_concatemer" if concatemer >= 2 else "long_read_single", cb_stream=0, cdna_stream=0, cb_len=b - a, umi_len=u - b,
        anchor_seq=adapter[-10:] + (f"|{spacer}" if spacer else ""), anchor_relative=True, concatemer=concatemer, pilot_reads=len(reads),
        evidence={k: lay[k] for k in ("confidence", "cells", "saved", "bases")},
    )
