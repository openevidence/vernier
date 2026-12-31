"""Fast, zero-tuning, streaming FASTQ preflight probe for VERNIER."""
from __future__ import annotations

from collections import Counter
import csv
import os
from pathlib import Path
import tempfile
from typing import Any, Sequence

from ._native_bridge import probe_fastqs_native
from .chemistry import MIN_INSERT, ChemistrySpec, UnresolvedChemistryError, detect_tso_concatemer, infer_chemistry_from_streams

EXIT_OK = 0
EXIT_CORRUPT = 2
EXIT_UNSUPPORTED = 3


def _normalize_probe_inputs(
    fastqs: str | Path | Sequence[str | Path] | tuple[Sequence[str | Path], Sequence[str | Path]],
) -> tuple[list[str], list[str] | None]:
    if isinstance(fastqs, (str, Path)):
        return [str(fastqs)], None
    if (
        isinstance(fastqs, (list, tuple))
        and len(fastqs) == 2
        and isinstance(fastqs[0], (list, tuple))
        and isinstance(fastqs[1], (list, tuple))
    ):
        return [str(p) for p in fastqs[0]], [str(p) for p in fastqs[1]]
    if (
        isinstance(fastqs, (list, tuple))
        and len(fastqs) == 1
        and isinstance(fastqs[0], (list, tuple))
    ):
        return [str(p) for p in fastqs[0]], None
    items = [str(p) for p in fastqs]
    if len(items) == 1:
        return [items[0]], None
    if len(items) == 2:
        return [items[0]], [items[1]]
    raise ValueError(f"Expected 1 or 2 FASTQ streams (or (r1_lanes, r2_lanes)), got {len(items)}")


def _extract_split_pool_linkers(seqs: Sequence[str], cb_spans: Sequence[tuple[int, int]]) -> list[dict[str, Any]]:
    """Extract constant inter-barcode linker spans and consensus sequences for combinatorial layouts."""
    if len(cb_spans) <= 1 or not seqs:
        return []
    linkers: list[dict[str, Any]] = []
    sample = seqs[:2000]
    for idx in range(len(cb_spans) - 1):
        l0 = cb_spans[idx][1]
        l1 = cb_spans[idx + 1][0]
        if l1 <= l0:
            continue
        cons_chars: list[str] = []
        for pos in range(l0, l1):
            c = Counter(s[pos] for s in sample if len(s) > pos and s[pos] in "ACGT")
            cons_chars.append(c.most_common(1)[0][0] if c else "N")
        linkers.append({"span": [int(l0), int(l1)], "consensus": "".join(cons_chars)})
    return linkers


def _run_optional_littoral_species(
    species_index: str | Path,
    bio_seqs: Sequence[str],
    threads: int = 1,
) -> dict[str, Any]:
    """Optional zero-flag species verification via LITTORAL on the already-sampled biological pilot reads."""
    try:
        import littoral  # type: ignore[import-not-found]
    except ImportError as exc:
        raise ImportError(
            "Optional --species-index requires the optional `littoral` package to be installed."
        ) from exc

    idx_path = Path(species_index)
    if not idx_path.exists():
        raise FileNotFoundError(f"Species index not found: {idx_path}")

    sample = [s for s in bio_seqs[:10000] if len(s) >= 31]
    if not sample:
        return {
            "top_species": None,
            "top_taxid": None,
            "fraction": 0.0,
            "second_species": None,
            "second_fraction": 0.0,
            "mixed_xenograft_flag": False,
            "reads_classified": 0,
        }

    with tempfile.TemporaryDirectory(prefix="vernier_probe_species_") as td:
        td_p = Path(td)
        fq_p = td_p / "probe_bio.fastq"
        out_dir = td_p / "littoral_out"
        with fq_p.open("w", encoding="utf-8") as f:
            for i, s in enumerate(sample):
                f.write(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n")
        summary = littoral.profile(
            index=idx_path,
            r1=fq_p,
            out_dir=out_dir,
            threads=max(1, int(threads)),
        )
        sp_tsv = out_dir / "species.tsv"
        called_rows: list[tuple[float, str, int, float]] = []
        if sp_tsv.exists():
            with sp_tsv.open("r", encoding="utf-8") as f:
                reader = csv.DictReader(f, delimiter="\t")
                for row in reader:
                    if str(row.get("called", "0")).strip() in ("1", "true", "True"):
                        est = float(row.get("estimated_reads", 0.0) or 0.0)
                        abund = float(row.get("sequence_abundance", 0.0) or 0.0)
                        name = str(row.get("organism_name", "")).strip()
                        taxid = int(float(row.get("species_taxid", 0) or 0))
                        called_rows.append((abund, name, taxid, est))
        called_rows.sort(reverse=True)
        tot_class = int(
            (summary.get("n_reads_microbial", 0) or 0) + (summary.get("n_reads_host", 0) or 0)
        )
        if not called_rows:
            return {
                "top_species": None,
                "top_taxid": None,
                "fraction": 0.0,
                "second_species": None,
                "second_fraction": 0.0,
                "mixed_xenograft_flag": False,
                "reads_classified": tot_class,
            }
        top_frac, top_name, top_taxid, _ = called_rows[0]
        sec_name = called_rows[1][1] if len(called_rows) >= 2 else None
        sec_frac = called_rows[1][0] if len(called_rows) >= 2 else 0.0
        mixed = bool(len(called_rows) >= 2 and sec_frac >= 0.05 and (sec_frac / max(1e-9, top_frac)) >= 0.05)
        return {
            "top_species": top_name,
            "top_taxid": top_taxid,
            "fraction": round(top_frac, 4),
            "second_species": sec_name,
            "second_fraction": round(sec_frac, 4),
            "mixed_xenograft_flag": mixed,
            "reads_classified": tot_class,
        }


def probe(
    fastqs: str | Path | Sequence[str | Path] | tuple[Sequence[str | Path], Sequence[str | Path]],
    *,
    max_reads: int = 100000,
    threads: int = 0,
    species_index: str | Path | None = None,
) -> dict[str, Any]:
    """Read layout and basic checks from the first reads, without an index. `threads=0` uses every core; the answer is the same."""
    threads = int(threads) if int(threads) > 0 else 0
    if not isinstance(max_reads, int) or isinstance(max_reads, bool) or max_reads <= 0 or max_reads >= (1 << 63):
        raise ValueError("max_reads must be a positive 64-bit signed integer")
    r1_paths, r2_paths = _normalize_probe_inputs(fastqs)
    stats, streams = probe_fastqs_native(r1_paths, r2_paths, max_reads=int(max_reads), n_threads=threads)

    is_paired = bool(stats.get("is_paired", False))
    reads_inspected = int(stats.get("reads_inspected", 0))
    header_ok = bool(stats.get("header_ok", False))
    gzip_eof_clean = stats.get("gzip_eof_clean", None)
    term_reason = str(stats.get("termination_reason", "truncated_or_corrupt"))
    err_msg = stats.get("error", None)
    st_list = stats.get("streams", [])

    def _fmt_len_summary(sd: dict[str, Any]) -> dict[str, Any]:
        return {
            "min": int(sd.get("min", 0)),
            "p10": int(sd.get("p10", 0)),
            "median": int(sd.get("median", 0)),
            "p90": int(sd.get("p90", 0)),
            "max": int(sd.get("max", 0)),
            "n_fraction": round(float(sd.get("n_fraction", 0.0)), 6),
        }

    read_length_summary: dict[str, Any] = {}
    dead_cycles: dict[str, list[int]] = {}
    if len(st_list) >= 1:
        read_length_summary["R1"] = _fmt_len_summary(st_list[0])
        dead_cycles["R1"] = [int(x) for x in st_list[0].get("dead_cycles", [])]
    if len(st_list) >= 2:
        read_length_summary["R2"] = _fmt_len_summary(st_list[1])
        dead_cycles["R2"] = [int(x) for x in st_list[1].get("dead_cycles", [])]

    base_out: dict[str, Any] = {
        "status": "truncated_or_corrupt",
        "exit_code": EXIT_CORRUPT,
        "barcode_mate": "none",
        "inferred_layout": None,
        "is_sra": bool(stats.get("is_sra", False)),
        "num_spots": stats.get("num_spots", None),
        "sra_has_quality": stats.get("sra_has_quality", None),
        "sra_segments": stats.get("sra_segments", None),
        "reads_inspected": reads_inspected,
        "max_reads_limit": int(max_reads),
        "gzip_eof_clean": gzip_eof_clean,
        "header_ok": header_ok,
        "read_length_summary": read_length_summary,
        "confidence": 1.0,
        "termination_reason": term_reason,
        "recommended_action": "quarantine_truncated",
        "species": None,
        "error": err_msg,
    }

    if not stats.get("ok", False):
        if term_reason == "missing_dependency":
            base_out["status"] = "missing_dependency"
            base_out["recommended_action"] = "install_ncbi_vdb"
        return base_out

    if reads_inspected == 0 or term_reason == "empty_input":
        base_out["status"] = "empty_input"
        base_out["exit_code"] = EXIT_CORRUPT
        base_out["recommended_action"] = "quarantine_empty"
        return base_out

    spec: ChemistrySpec | None = None
    refused: UnresolvedChemistryError | None = None
    try:
        spec = infer_chemistry_from_streams(streams, layout=stats.get("layout"), archive=bool(stats.get("is_sra", False)), n_threads=threads)
    except UnresolvedChemistryError as exc:
        refused = exc

    def _layout_dict(sp: ChemistrySpec | None) -> dict[str, Any]:
        if sp is None:
            return {
                "mode": "unresolved",
                "cb_stream": None,
                "cdna_stream": None,
                "cb_spans": [],
                "umi_span": None,
                "cb_len": 0,
                "umi_len": 0,
                "orientation": "unoriented",
                "anchor_seq": "",
                "anchor_spec": "",
                "anchor_relative": False,
                "concatemer": 1,
                "umi_tag_mate": None,
                "split_pool_linkers": [],
                "segments": "",
                "tags": bool((stats.get("layout") or {}).get("tags", False)),
                "dead_cycles": dead_cycles,
            }
        ori = "unoriented"
        if sp.cb_stream == 0:
            ori = "forward"
        elif sp.cb_stream == 1:
            ori = "swapped"
        umi_tag_mate = None
        if sp.mode == "smartseq3_umi":
            umi_tag_mate = "R2" if sp.cdna_stream == 1 else "R1"
            ori = "swapped" if sp.cdna_stream == 1 else "forward"
        linkers = (
            _extract_split_pool_linkers(streams[sp.cb_stream], sp.cb_spans)
            if (sp.cb_stream is not None and sp.cb_stream < len(streams) and len(sp.cb_spans) > 1)
            else []
        )
        return {
            "mode": sp.mode,
            "cb_stream": sp.cb_stream,
            "cdna_stream": sp.cdna_stream,
            "cb_spans": [[int(a), int(b)] for a, b in sp.cb_spans],
            "umi_span": ([int(sp.umi_span[0]), int(sp.umi_span[1])] if sp.umi_span else None),
            "cb_len": int(sp.cb_len),
            "umi_len": int(sp.umi_len),
            "orientation": ori,
            "anchor_seq": sp.anchor_seq,
            "anchor_spec": sp.anchor_spec,
            "anchor_relative": bool(sp.anchor_relative),
            "concatemer": int(sp.concatemer),
            "umi_tag_mate": umi_tag_mate,
            "split_pool_linkers": linkers,
            "segments": sp.segments,
            "tags": sp.tags,
            "evidence": sp.evidence,
            "dead_cycles": dead_cycles,
        }

    base_out["inferred_layout"] = _layout_dict(spec)
    median = [int(s.get("median", 0)) for s in st_list]
    bio = int(is_paired and median[1] >= median[0])                          # the read that a transcript would be in

    def _verdict(status: str, exit_code: int, mate: str, confidence: float, action: str) -> None:
        base_out.update(status=status, exit_code=exit_code, barcode_mate=mate, confidence=round(confidence, 4), recommended_action=action)

    sure = max(0.0, float(spec.evidence.get("confidence", 0.0))) if spec is not None else 0.0
    if spec is not None and spec.mode == "smartseq3_umi":
        bio = int(is_paired and spec.cdna_stream == 1)
        _verdict("smartseq3_ok", EXIT_OK, "none", min(0.99, max(0.70, 1.0 - 50.0 / max(200.0, float(spec.pilot_reads)))), "map_with_vernier")
    elif spec is not None and spec.cb_len > 0:
        bio = 1 - int(spec.cb_stream or 0) if is_paired else 0
        mate = "R2" if spec.cb_stream == 1 else "R1"
        if is_paired and (spec.umi_len == 0 or spec.tags or spec.cdna_median_len < MIN_INSERT):
            _verdict("atac_or_short_tag_only", EXIT_UNSUPPORTED, mate, max(0.80, sure), "route_to_intaglio_or_adt")
        else:
            archive_long = bool(stats.get("is_sra")) and spec.mode.startswith("long_read")
            _verdict("droplet_ok", EXIT_OK, mate, sure, "convert_to_fastq_and_map" if archive_long else "swap_r1_r2" if spec.cb_stream == 1 else "map_with_vernier")
    elif not is_paired and median[0] < 200:
        _verdict("single_mate_only", EXIT_UNSUPPORTED, "ambiguous" if median[0] <= 40 else "none", 0.95, "fetch_missing_mate_or_check_single_end")
    elif refused is not None and refused.status == "tso_concatemer_artifact":
        _verdict("tso_concatemer_artifact", EXIT_UNSUPPORTED, "ambiguous", float(refused.diagnostics["tso_diagnostics"]["concatemer_2plus_fraction"]), "quarantine_tso_concatemer")
    elif refused is not None and refused.status in ("atac_or_short_tag_only", "unresolved_chemistry"):
        _verdict("atac_or_short_tag_only", EXIT_UNSUPPORTED, "ambiguous", 0.90 if refused.status == "atac_or_short_tag_only" else 0.75, "route_to_intaglio_or_adt")
    else:
        _verdict("no_barcode_bulk_or_ss2", EXIT_UNSUPPORTED, "none", 0.90 if refused is None else 0.75, "check_smartseq2_per_cell")
    if refused is not None:
        base_out["error"] = str(refused)
    bio_seqs: Sequence[str] = streams[bio]

    base_out["tso_diagnostics"] = detect_tso_concatemer(bio_seqs)
    if species_index is not None:
        base_out["species"] = _run_optional_littoral_species(species_index, bio_seqs, threads=threads or os.cpu_count() or 1)

    return base_out
