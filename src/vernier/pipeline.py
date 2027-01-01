"""High-level VERNIER v0.3.0 API: Reference Indexing, Blind Chemistry Detection, Splice Alignment & Native C++20 Quantification."""
from __future__ import annotations

import stat
from pathlib import Path
from typing import Sequence

import json
from ._native_bridge import NativeIndex, import_output_libraries_early, is_sra_path
from .chemistry import LINKED_TAG, MIN_INSERT, ChemistrySpec, UnresolvedChemistryError, infer_chemistry
from . import __version__
from .provenance import build_provenance, hash_index_sources
from .seqspec_io import export_seqspec, load_seqspec

SIDECAR_MIN_UMIS = 10.0  # a barcode with fewer, and no cell, has no rows in a sidecar's tables by cell


def _flatten_input_paths(fastq_paths) -> list[str | Path]:
    if isinstance(fastq_paths, (str, Path)):
        return [fastq_paths]
    out: list[str | Path] = []
    for item in fastq_paths:
        if isinstance(item, (str, Path)):
            out.append(item)
        else:
            out.extend(item)
    return out


class Vernier:
    """Universal zero-flag single-cell read mapper and quantifier.

    Unifies blind chemistry/geometry auto-detection, zero-copy mmap compact whole-genome
    splice-aware short- and long-read alignment, native C++20/OpenMP whitelist-free barcode
    deconvolution and coupled per-cell EM quantification, and direct ambient-preserving
    AnnData handoff into Meniscus.
    """

    def __init__(self, index: NativeIndex, n_threads: int = 0, index_sha256: str = "") -> None:
        self.index = index
        self.n_threads = int(n_threads)
        self.index_sha256 = index_sha256

    @classmethod
    def from_reference(
        cls,
        fasta_path: str | Path,
        gtf_path: str | Path,
        n_threads: int = 0,
        save_index_path: str | Path | None = None,
    ) -> "Vernier":
        idx = NativeIndex()
        idx.build(fasta_path, gtf_path, n_threads=n_threads)
        if save_index_path is not None:
            idx.save(save_index_path)
            idx_sha = hash_index_sources(index_path=save_index_path)
        else:
            idx_sha = hash_index_sources(fasta_path=fasta_path, gtf_path=gtf_path)
        return cls(idx, n_threads=n_threads, index_sha256=idx_sha)

    @classmethod
    def load_index(cls, index_path: str | Path, n_threads: int = 0) -> "Vernier":
        idx = NativeIndex()
        idx.load(index_path, n_threads=n_threads)
        return cls(idx, n_threads=n_threads, index_sha256=hash_index_sources(index_path=index_path))

    def stats(self) -> dict:
        return self.index.stats()

    @staticmethod
    def detect_chemistry(fastq_paths: str | Path | Sequence[str | Path], max_reads: int = 160000, n_threads: int = 0) -> ChemistrySpec:
        """The layout of a library, see `infer_chemistry`. No index is needed for it."""
        return infer_chemistry([fastq_paths] if isinstance(fastq_paths, (str, Path)) else fastq_paths, max_reads=max_reads, n_threads=n_threads)

    @staticmethod
    def resolve_chemistry(
        fastq_paths,
        *,
        chemistry: ChemistrySpec | None = None,
        seqspec: str | Path | None = None,
        layout_from: str | Path | dict[str, Any] | None = None,
        allow_unbarcoded: bool = False,
        n_threads: int = 0,
        detect_fn=None,
    ) -> ChemistrySpec:
        if chemistry is not None:
            return chemistry
        if layout_from is not None:
            raw_probe = layout_from if isinstance(layout_from, dict) else json.loads(Path(layout_from).read_text())
            raw_rc = raw_probe.get("exit_code")
            if raw_rc is not None and int(raw_rc) == 3 and not allow_unbarcoded:
                raise UnresolvedChemistryError(
                    f"Saved probe layout recorded exit_code=3 (status={raw_probe.get('status', 'unresolved')!r}). "
                    "Pass allow_unbarcoded=True (--allow-unbarcoded) to override a non-droplet/single-mate probe rejection.",
                    status=str(raw_probe.get("status", "unresolved")),
                    exit_code=3,
                    diagnostics={"probe": raw_probe},
                )
            return ChemistrySpec.from_probe_json(raw_probe)
        if seqspec is not None:
            return load_seqspec(seqspec)
        is_sra = False
        sra_path = None
        r1_list: list[Path] = []
        if isinstance(fastq_paths, (str, Path)) and is_sra_path(fastq_paths):
            is_sra = True; sra_path = Path(fastq_paths); r1_list = [sra_path]; detect_pair = [sra_path]; is_paired = True
        elif (isinstance(fastq_paths, (list, tuple)) and len(fastq_paths) == 1
              and not isinstance(fastq_paths[0], (list, tuple)) and is_sra_path(fastq_paths[0])):
            is_sra = True; sra_path = Path(fastq_paths[0]); r1_list = [sra_path]; detect_pair = [sra_path]; is_paired = True
        elif isinstance(fastq_paths, (list, tuple)) and len(fastq_paths) == 2 and isinstance(fastq_paths[0], (list, tuple)):
            r1_list = [Path(p) for p in fastq_paths[0]]; r2_list = [Path(p) for p in fastq_paths[1]]
            detect_pair = [r1_list, r2_list]; is_paired = True
        elif isinstance(fastq_paths, (list, tuple)) and len(fastq_paths) == 2:
            r1_list = [Path(fastq_paths[0])]; r2_list = [Path(fastq_paths[1])]
            detect_pair = [r1_list[0], r2_list[0]]; is_paired = True
        else:
            fq_list = [Path(p) for p in (fastq_paths if isinstance(fastq_paths, (list, tuple)) else [fastq_paths])]
            detect_pair = [fq_list]; is_paired = False
        if not is_sra:
            for dp in [p for item in detect_pair for p in (item if isinstance(item, list) else [item])]:
                try:
                    if str(dp) == "-" or (dp.exists() and not stat.S_ISREG(dp.stat().st_mode)):
                        raise ValueError(
                            f"Cannot auto-detect chemistry from non-seekable stream {dp!r}; "
                            "pass chemistry=ChemistrySpec(...) or seqspec=... explicitly."
                        )
                except OSError:
                    pass
        inp_det = sra_path if is_sra else detect_pair
        if detect_fn is None:
            chem = Vernier.detect_chemistry(inp_det, n_threads=n_threads)
        else:
            import inspect as _inspect
            _params = _inspect.signature(detect_fn).parameters
            if "n_threads" in _params or any(p.kind == _inspect.Parameter.VAR_KEYWORD for p in _params.values()):
                chem = detect_fn(inp_det, n_threads=n_threads)
            else:
                chem = detect_fn(inp_det)
        if is_sra and chem.mode == "single_end_no_cb" and not allow_unbarcoded:
            raise UnresolvedChemistryError(
                "VERNIER detected only one biological read segment with no cell barcode in this .sra archive. "
                "Pass allow_unbarcoded=True (--allow-unbarcoded) to quantify single-mate plate/Smart-seq2 .sra runs.",
                status="single_mate_only", exit_code=3, diagnostics={"inferred_layout": chem.to_dict()},
            )
        if chem.mode == "long_read_no_cb" and not allow_unbarcoded:
            raise UnresolvedChemistryError(
                "VERNIER could not resolve a cell barcode in long-read input (mode=long_read_no_cb, cb_len=0). "
                "Refusing to write a 1-cell pseudobulk matrix; pass an explicit ChemistrySpec, --seqspec, --layout-from, "
                "or allow_unbarcoded=True (--allow-unbarcoded) if this run is intentionally bulk/unbarcoded.",
                status="no_barcode_long_read", exit_code=3, diagnostics={"inferred_layout": chem.to_dict()},
            )
        if is_sra and chem.mode in ("long_read_single", "long_read_concatemer"):
            raise UnresolvedChemistryError(
                f"VERNIER found long reads with cell barcodes in this .sra archive (cb_len={chem.cb_len}, umi_len={chem.umi_len}), and maps long reads from FASTQ only. "
                "Convert the archive first, for example with fasterq-dump, and map the FASTQ file.",
                status="long_reads_need_fastq", exit_code=3, diagnostics={"inferred_layout": chem.to_dict()},
            )
        if chem.mode == "paired_no_cb" and len(r1_list) == 1 and not allow_unbarcoded:
            raise UnresolvedChemistryError(
                "VERNIER found no cell barcode in either mate (mode=paired_no_cb, cb_len=0): bulk RNA, one cell of a plate, or "
                "chromatin. Pass allow_unbarcoded=True (--allow-unbarcoded) to count the reads of each file as one cell.",
                status="no_barcode_bulk_or_ss2", exit_code=3, diagnostics={"inferred_layout": chem.to_dict()},
            )
        if is_paired and not allow_unbarcoded and chem.cb_len > 0 and (chem.umi_len == 0 or chem.tags or chem.cdna_median_len < MIN_INSERT):
            what = (
                "the inserts are short oligos, antibody tags or guides" if chem.tags
                else f"the inserts are {chem.cdna_median_len} bases long" if chem.cdna_median_len < MIN_INSERT
                else "nothing beside the barcode counts molecules, as in chromatin libraries"
            )
            raise UnresolvedChemistryError(
                f"VERNIER found cell barcodes but no gene expression: {what} (umi_len={chem.umi_len}, cdna_median_len={chem.cdna_median_len}). "
                "Refusing to map phantom cells; pass an explicit ChemistrySpec, --seqspec, --layout-from, or allow_unbarcoded=True (--allow-unbarcoded) to override.",
                status="atac_or_short_tag_only", exit_code=3,
                diagnostics={"inferred_layout": chem.to_dict(), "cdna_median_len": chem.cdna_median_len},
            )
        return chem

    def map_and_quantify(
        self,
        fastq_paths: str | Path | Sequence[str | Path] | tuple[Sequence[str | Path], Sequence[str | Path]],
        chemistry: ChemistrySpec | None = None,
        protocol_strand: str = "auto",
        whitelist: set[str] | None = None,
        max_reads: int = 0,
        out_sam: str | Path = "",
        seqspec: str | Path | None = None,
        export_seqspec_path: str | Path | None = None,
        compute_isoforms: bool = False,
        spot_range: tuple[int, int] | None = None,
        emit_shards: str | Path | None = None,
        layout_from: str | Path | dict | None = None,
        allow_unbarcoded: bool = False,
        save_sidecar: str | Path | None = None,
        sidecar_min_umis: float = SIDECAR_MIN_UMIS,
    ):
        """End-to-end zero-flag native C++20/OpenMP mapping and quantification returning an ambient-preserving AnnData.

        save_sidecar: also write `<save_sidecar>.sidecar` (see `vernier.read_sidecar`): splice junctions and 3' ends by cell,
        counts of molecules that name one gene alone, and what lies outside of genes. The matrix is the same with and without
        it. Barcodes with fewer than `sidecar_min_umis` molecules that are no cells are left out of its tables by cell (0:
        keep all). With `emit_shards` any value asks for the lane's companion, always `<shard>.vsc` beside `<shard>.vsh`.
        """
        strand_map = {"auto": 99, "forward": 1, "reverse": -1, "unstranded": 0}
        if protocol_strand not in strand_map:
            raise ValueError(f"Unknown protocol_strand={protocol_strand!r}")
        p_strand = strand_map[protocol_strand]
        if emit_shards is not None and str(out_sam or "").strip():
            raise ValueError("emit_shards and out_sam cannot be combined in a single call; omit emit_shards when writing SAM/BAM.")

        is_sra = False
        sra_path: Path | None = None
        if isinstance(fastq_paths, (str, Path)) and is_sra_path(fastq_paths):
            is_sra = True
            sra_path = Path(fastq_paths)
            r1_list = [sra_path]
            r2_list = []
            detect_pair = [sra_path]
            is_paired = True
        elif (
            isinstance(fastq_paths, (list, tuple))
            and len(fastq_paths) == 1
            and not isinstance(fastq_paths[0], (list, tuple))
            and is_sra_path(fastq_paths[0])
        ):
            is_sra = True
            sra_path = Path(fastq_paths[0])
            r1_list = [sra_path]
            r2_list = []
            detect_pair = [sra_path]
            is_paired = True
        elif (isinstance(fastq_paths, (list, tuple)) and len(fastq_paths) == 2 and
                isinstance(fastq_paths[0], (list, tuple))):
            r1_list = [Path(p) for p in fastq_paths[0]]
            r2_list = [Path(p) for p in fastq_paths[1]]
            detect_pair = [r1_list, r2_list]
            is_paired = True
        elif isinstance(fastq_paths, (list, tuple)) and len(fastq_paths) == 2:
            r1_list = [Path(fastq_paths[0])]
            r2_list = [Path(fastq_paths[1])]
            detect_pair = [r1_list[0], r2_list[0]]
            is_paired = True
        else:
            fq_list = [Path(p) for p in (fastq_paths if isinstance(fastq_paths, (list, tuple)) else [fastq_paths])]
            detect_pair = [fq_list]
            is_paired = False

        if spot_range is not None:
            if not is_sra:
                raise ValueError("spot_range=(START, END) is only supported on local .sra inputs")
            if len(spot_range) != 2 or int(spot_range[0]) < 0 or int(spot_range[1]) <= int(spot_range[0]):
                raise ValueError(f"Invalid spot_range={spot_range!r}; require 0 <= START < END")

        chem = Vernier.resolve_chemistry(
            fastq_paths, chemistry=chemistry, seqspec=seqspec, layout_from=layout_from,
            allow_unbarcoded=allow_unbarcoded, n_threads=self.n_threads, detect_fn=self.detect_chemistry,
        )

        if export_seqspec_path is not None:
            exp_fqs = [sra_path] if is_sra else ([r1_list[0], r2_list[0]] if is_paired else [fq_list[0]])
            export_seqspec(chem, exp_fqs, export_seqspec_path)
        import_output_libraries_early()
        self.index.want_sidecar(save_sidecar is not None, sidecar_min_umis)
        genes_meta, txs_meta = None, None  # read from the index once mapping is done

        canonical_layout = json.dumps({
            "mode": chem.mode,
            "cb_stream": chem.cb_stream,
            "cdna_stream": chem.cdna_stream,
            "cb_spans": [[int(a), int(b)] for a, b in chem.cb_spans],
            "umi_span": ([int(chem.umi_span[0]), int(chem.umi_span[1])] if chem.umi_span else None),
            "anchor_seq": chem.anchor_seq,
            "anchor_spec": chem.anchor_spec,
            "segments": chem.segments,
            "protocol_strand": p_strand,
        }, sort_keys=True, separators=(",", ":"))

        if is_paired:
            anchor_spec = ""
            if chem.mode in ("paired_no_cb", "single_end_no_cb", "long_read_no_cb"):
                anchor_spec = "__PAIRED_NO_CB__"
            elif chem.mode == "smartseq3_umi":
                tag_s, _, sp_s = chem.anchor_seq.partition("|")
                anchor_spec = f"__SS3__:{tag_s}:{chem.umi_len}:{sp_s}:{int(chem.cdna_stream or 0)}"
            elif chem.anchor_spec.startswith(LINKED_TAG):
                # Shards of one library must share one layout; otherwise it is learned again from the whole file.
                shared = layout_from is not None or (emit_shards is not None and not is_sra)
                anchor_spec = chem.anchor_spec if not shared else "__LINKED_AS_GIVEN__ " + chem.anchor_spec[len(LINKED_TAG):]

            if is_sra or emit_shards is not None or spot_range is not None:
                src_id = (sra_path.name if is_sra and sra_path else r1_list[0].name)
                adata, map_stats = self.index.map_paired_or_sra_native(
                    r1_list,
                    None if is_sra else r2_list,
                    cb_stream=int(chem.cb_stream or 0),
                    cb_spans=chem.cb_spans,
                    umi_span=chem.umi_span,
                    genes_meta=genes_meta,
                    txs_meta=txs_meta,
                    anchor_spec=anchor_spec,
                    whitelist=whitelist,
                    protocol_strand=p_strand,
                    max_reads=max_reads,
                    n_threads=self.n_threads,
                    out_sam=out_sam,
                    compute_isoforms=compute_isoforms,
                    spot_range=spot_range,
                    emit_shard_path=emit_shards,
                    layout_json=canonical_layout,
                    source_id=src_id,
                    segments=chem.segments if is_sra else "",
                )
                if emit_shards is not None:
                    map_stats["vernier_chemistry"] = chem.to_dict()
                    if save_sidecar is not None:
                        map_stats["sidecar_shard_path"] = str(shard_companion(emit_shards))
                    return map_stats
            else:
                adata, map_stats = self.index.map_and_quantify_paired_native(
                    r1_list, r2_list,
                    cb_stream=int(chem.cb_stream or 0),
                    cb_spans=chem.cb_spans,
                    umi_span=chem.umi_span,
                    genes_meta=genes_meta,
                    txs_meta=txs_meta,
                    anchor_spec=anchor_spec,
                    whitelist=whitelist,
                    protocol_strand=p_strand,
                    max_reads=max_reads,
                    n_threads=self.n_threads,
                    out_sam=out_sam,
                    compute_isoforms=compute_isoforms,
                )
        else:
            if emit_shards is not None:
                raise ValueError("--emit-shards is currently supported on paired FASTQ and .sra inputs")
            lr_anchor = chem.anchor_seq
            if chem.mode == "smartseq3_umi":
                tag_s, _, sp_s = chem.anchor_seq.partition("|")
                lr_anchor = f"__SS3_SE__:{tag_s}:{chem.umi_len}:{sp_s}"
            adata, map_stats = self.index.map_and_quantify_long_native(
                fq_list,
                anchor_seq=lr_anchor,
                cb_len=chem.cb_len,
                umi_len=chem.umi_len,
                genes_meta=genes_meta,
                txs_meta=txs_meta,
                whitelist=whitelist,
                protocol_strand=p_strand,
                max_reads=max_reads,
                n_threads=self.n_threads,
                compute_isoforms=compute_isoforms,
                out_sam=out_sam,
            )

        chem_dict = chem.to_dict()
        chem_dict["protocol_strand"] = p_strand
        if isinstance(map_stats, dict) and map_stats.get("merged_linked_spec"):
            chem_dict["anchor_spec"] = LINKED_TAG + str(map_stats["merged_linked_spec"])
        adata.uns["vernier_chemistry"] = chem_dict
        if isinstance(map_stats, dict) and map_stats.get("linked_decode_rate", 1.0) < 0.70 and str(chem_dict.get("anchor_spec", "")).startswith(LINKED_TAG):
            import warnings
            warnings.warn(
                f"Linked barcode layout decoded only {100.0 * float(map_stats['linked_decode_rate']):.1f}% of reads; "
                "inspect `adata.uns['vernier_chemistry']` or pass `--seqspec` / `--layout-from` if an unmodeled barcode variant is present.",
                UserWarning,
                stacklevel=2,
            )
        if map_stats.get("umi_qual_uniform"):
            import warnings
            warnings.warn(
                "Uniform read quality scores detected (zero variance); skipping Phred UMI quality filter "
                "and filtering UMIs on non-ACGT bases only.",
                UserWarning,
                stacklevel=2,
            )
        adata.uns["vernier_mapping_stats"] = map_stats
        prov = build_provenance(
            adata,
            vernier_version=__version__,
            index_sha256=self.index_sha256,
            chem_dict=adata.uns.get("vernier_chemistry"),
            input_paths=_flatten_input_paths(fastq_paths),
        )
        adata.uns["vernier_provenance"] = prov
        adata.uns["vernier"] = {"provenance_sha256": prov["provenance_sha256"], "version": __version__}
        if save_sidecar is not None:
            self._write_sidecar(save_sidecar, adata)
        return adata

    def _write_sidecar(self, prefix: str | Path, adata) -> Path:
        from ._sidecar import _native_tables, write_sidecar
        info, tables = _native_tables(self.index)
        prov = adata.uns["vernier_provenance"]
        return write_sidecar(
            prefix, info, tables, barcodes=adata.obs_names, gene_ids=adata.var_names, n_threads=self.n_threads,
            extra={"vernier_version": __version__, "index_sha256": prov["index_sha256"], "counts_sha256": prov["counts_sha256"]},
        )

    def merge_shards(
        self,
        shard_paths: Sequence[str | Path],
        *,
        whitelist: set[str] | None = None,
        compute_isoforms: bool = False,
        save_sidecar: str | Path | None = None,
        sidecar_min_umis: float = SIDECAR_MIN_UMIS,
    ):
        """Merge raw unfiltered .vsh shards and run UMI dedup, EM quantification, and cell calling once globally.

        save_sidecar: also write `<save_sidecar>.sidecar`, as `map_and_quantify` does. Every `<shard>.vsh` needs its
        `<shard>.vsc` beside it. A molecule seen in several lanes counts once.
        """
        if save_sidecar is not None:
            missing = [str(shard_companion(s)) for s in shard_paths if not shard_companion(s).is_file()]
            if missing:
                raise FileNotFoundError(f"save_sidecar needs the companion of every lane; map each with --save-sidecar. Missing: {', '.join(missing)}")
        self.index.want_sidecar(save_sidecar is not None, sidecar_min_umis)
        genes_meta, txs_meta = self.index.load_gene_and_tx_metadata()
        adata, stats = self.index.merge_shards_native(
            shard_paths,
            genes_meta=genes_meta,
            txs_meta=txs_meta,
            whitelist=whitelist,
            n_threads=self.n_threads,
            compute_isoforms=compute_isoforms,
        )
        layout = stats.pop("layout_json", {})
        if isinstance(layout, dict) and layout:
            if stats.get("merged_linked_spec"):
                layout["anchor_spec"] = LINKED_TAG + str(stats["merged_linked_spec"])
            adata.uns["vernier_chemistry"] = layout
            if stats.get("linked_decode_rate", 1.0) < 0.70 and str(layout.get("anchor_spec", "")).startswith(LINKED_TAG):
                import warnings
                warnings.warn(
                    f"Linked barcode layout decoded only {100.0 * float(stats['linked_decode_rate']):.1f}% of reads; "
                    "inspect `adata.uns['vernier_chemistry']` or pass `--seqspec` / `--layout-from` if an unmodeled barcode variant is present.",
                    UserWarning,
                    stacklevel=2,
                )
        adata.uns["vernier_mapping_stats"] = stats
        prov = build_provenance(
            adata,
            vernier_version=__version__,
            index_sha256=self.index_sha256,
            chem_dict=adata.uns.get("vernier_chemistry"),
            input_paths=shard_paths,
            sort_inputs=True,
        )
        adata.uns["vernier_provenance"] = prov
        adata.uns["vernier"] = {"provenance_sha256": prov["provenance_sha256"], "version": __version__}
        if save_sidecar is not None:
            self._write_sidecar(save_sidecar, adata)
        return adata


def shard_companion(shard: str | Path) -> Path:
    """The sidecar of one lane, beside its .vsh."""
    p = str(shard)
    return Path((p[:-4] if p.endswith(".vsh") and len(p) > 4 else p) + ".vsc")


def map(
    fastqs: str | Path | Sequence[str | Path] | tuple[Sequence[str | Path], Sequence[str | Path]],
    *,
    index: str | Path | Vernier,
    threads: int = 0,
    chemistry: ChemistrySpec | None = None,
    protocol_strand: str = "auto",
    whitelist: set[str] | None = None,
    max_reads: int = 0,
    out_sam: str | Path = "",
    seqspec: str | Path | None = None,
    export_seqspec_path: str | Path | None = None,
    compute_isoforms: bool = False,
    spot_range: tuple[int, int] | None = None,
    emit_shards: str | Path | None = None,
    layout_from: str | Path | dict | None = None,
    allow_unbarcoded: bool = False,
    save_sidecar: str | Path | None = None,
    sidecar_min_umis: float = SIDECAR_MIN_UMIS,
):
    """Top-level convenience wrapper: map FASTQ(s) or local .sra directly with a loaded or path index."""
    v = index if isinstance(index, Vernier) else Vernier.load_index(index, n_threads=threads)
    return v.map_and_quantify(
        fastqs,
        chemistry=chemistry,
        protocol_strand=protocol_strand,
        whitelist=whitelist,
        max_reads=max_reads,
        out_sam=out_sam,
        seqspec=seqspec,
        export_seqspec_path=export_seqspec_path,
        compute_isoforms=compute_isoforms,
        spot_range=spot_range,
        emit_shards=emit_shards,
        layout_from=layout_from,
        allow_unbarcoded=allow_unbarcoded,
        save_sidecar=save_sidecar,
        sidecar_min_umis=sidecar_min_umis,
    )


def merge(
    shard_paths: Sequence[str | Path],
    *,
    index: str | Path | Vernier,
    output: str | Path | None = None,
    threads: int = 0,
    whitelist: set[str] | None = None,
    compute_isoforms: bool = False,
    save_sidecar: str | Path | None = None,
    sidecar_min_umis: float = SIDECAR_MIN_UMIS,
):
    """Merge raw unfiltered .vsh shards into a globally quantified AnnData (optionally saving to `output`)."""
    v = index if isinstance(index, Vernier) else Vernier.load_index(index, n_threads=threads)
    adata = v.merge_shards(shard_paths, whitelist=whitelist, compute_isoforms=compute_isoforms, save_sidecar=save_sidecar, sidecar_min_umis=sidecar_min_umis)
    if output is not None:
        iso_mat = adata.uns.pop("vernier_isoform_matrix", None)
        tx_ids = adata.uns.pop("vernier_tx_ids", None)
        adata.write_h5ad(output)
        if iso_mat is not None:
            adata.uns["vernier_isoform_matrix"] = iso_mat
            adata.uns["vernier_tx_ids"] = tx_ids
    return adata

