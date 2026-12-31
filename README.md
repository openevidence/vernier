# VERNIER (`vernier-sc`)

Part of [Panbiota](https://github.com/openevidence/panbiota) — OpenEvidence's open-source computational biology stack.

[Changelog](CHANGELOG.md) · [MIT License](LICENSE) · Python 3.10+

**VERNIER** is a single-cell RNA-seq read mapper and quantifier with no tuning knobs. You pass raw FASTQ, SRA, or `.pbx` files, and VERNIER returns an unfiltered, splice-aware count matrix that you can pass directly into [Meniscus](https://github.com/openevidence/meniscus) or any standard single-cell workflow.

https://github.com/user-attachments/assets/6743d3ae-928d-4ccf-8abc-e73a460cca18

*Explainer film (4:30, 1080p60). Full master MP4 is attached to the [releases page](https://github.com/openevidence/vernier/releases).*

## Why VERNIER?

- **No chemistry flags or barcode whitelists.** VERNIER infers cell-barcode and UMI positions, read orientation, stagger, split-pool linkers, and long-read adapters directly from the reads. It also leaves out primers that were read as barcodes and rejoins cells whose barcode was split by a missing base.
- **Whole-genome splice-aware mapping in about 2 GiB of RAM.** VERNIER maps short and long reads (50 bp to 15 kb) to full human or mouse genomes using 13 to 17 times less peak memory than `STARsolo`, so whole-genome mapping runs comfortably on a laptop.
- **Deterministic cell calling and `.pbx` support.** VERNIER separates real cells from ambient droplets with a deterministic joint size-and-expression model, and it reads and writes zero-dependency `.pbx` files alongside `.h5ad`.
- **Ambient-preserving output.** Every barcode stays in the unfiltered `AnnData` matrix with `p_cell` probabilities and separate `spliced`, `unspliced`, and `ambiguous` count layers that sum to the total count.

## Benchmarks

![VERNIER speed, memory, expression concordance, and negative-control benchmarks](figures/vernier_benchmarks.png)

* **A, B:** Seven public human and mouse libraries, mapped to the whole genome with GENCODE genes on the same machine with 16 threads (median of three runs). VERNIER ran with no flags. STARsolo 2.7.11b was given the chemistry and, for 10x libraries, the barcode list. For the same outputs (spliced and unspliced counts, multi-mapping reads, cell calls on 10x), STARsolo takes 1.6 times as long in total. Asked only for gene counts from unique reads, it is about as fast: 7% slower than VERNIER in total, but 9% faster on the Multiome library.
* **C:** Agreement with STARsolo, not accuracy. Counts per cell agree closely on six of seven libraries. On Drop-seq they differ because VERNIER joins barcodes that were split by a missing base, which STARsolo keeps as separate cells. Called cells agree well on 10x v2 and much less on the other protocols, where VERNIER looks at expression as well as depth.
* **D:** Barcodes called as cells in data that contain none. In the one exception, every barcode shares one expression profile and there are no empty droplets to compare with, so all are called. The reads below the line are simulated from GENCODE transcripts, with those transcripts then removed from the annotation.

## Install

```bash
pip install vernier-sc
```

Prebuilt wheels are published for Linux (`x86_64` and `aarch64`) and macOS (`x86_64` and Apple Silicon).

## Quick start

```python
from vernier import Vernier
from meniscus import Meniscus

# Build (or load with Vernier.load_index) a whole-genome index
v = Vernier.from_reference("genome.fa", "genes.gtf", n_threads=16, save_index_path="genome.vidx")

# Detect chemistry, align reads across splice junctions, and quantify molecules
adata = v.map_and_quantify(["sample_R1.fastq.gz", "sample_R2.fastq.gz"])

# Optional: hand the unfiltered matrix straight to Meniscus for ambient cleanup
adata = Meniscus().fit_transform(adata)
```

From the command line:

```bash
# Build a genome index once
vernier index --fasta genome.fa --gtf genes.gtf -o genome.vidx -t 16

# Map reads with automatic chemistry detection (outputs .h5ad or .pbx)
vernier map --index genome.vidx -o counts.h5ad -t 16 sample_R1.fastq.gz sample_R2.fastq.gz

# Re-call cells on an existing unfiltered .h5ad or .pbx matrix without remapping
vernier call-cells counts.h5ad -o called.h5ad

# Stream-check a FASTQ or .sra file before mapping
vernier probe sample_R1.fastq.gz sample_R2.fastq.gz
```

## How it works

VERNIER runs in one C++20 native engine with Python bindings. First, it samples the reads to infer the barcode and UMI layout, read strand, and any split-pool linkers or long-read adapters. Next, it builds or loads a compact whole-genome syncmer index with splice-junction annotations and aligns each read across both known and unannotated splice sites. It then corrects sequencing errors in cell barcodes and UMIs without a whitelist, resolves multi-mapping reads within each cell through expectation-maximization, and scores each barcode with a deterministic cell-versus-ambient mixture model.

Reproduce all self-contained null and invariance checks in under a minute (`python3 benchmarks/reproduce.py --quick`) or the full public open-dataset suite (`python3 benchmarks/reproduce.py --all --data-dir ./data`).

## Limitations

- **Pre-filtered matrices and single-line plates without empties:** The cell caller expects ambient empty droplets in the matrix. When a matrix has no empty droplets at all (such as pre-filtered cells or a homogeneous 384-well plate), use the unfiltered count matrix directly.
- **Small, low-UMI cell types:** The default `p_cell >= 0.5` cutoff is conservative on small cells such as neutrophils (400–800 UMIs). If your tissue contains low-UMI populations, you can filter `adata.obs["p_cell"] >= 0.1` on the returned unfiltered matrix.
- **Deep barcodes that are not called:** On some libraries a few barcodes with thousands of UMIs get a low `p_cell`. They stay in the matrix, so check `adata.obs` for deep uncalled barcodes if you expect very different cell sizes.
- **Long linkers before the UMI:** If nine or more fixed bases sit directly between the barcode and the UMI, VERNIER usually reports no UMI. Describe such a layout with `--seqspec`.
- **Rounding between runs:** Repeat runs give the same barcodes and cell calls. Fractional counts from multi-mapping reads can differ in the last digits.
- **Broader random negative controls:** Across a large bank of synthetic cell-free controls, 3 of 898 controls produced false calls.
- **No-UMI paired-end libraries:** By default, VERNIER refuses paired-end libraries with no UMI so that scATAC-seq files are not misrouted. Pass `--allow-unbarcoded` for no-UMI plate protocols such as Smart-seq2.
- **Audited internal constants:** VERNIER has no user tuning knobs, though fixed internal constants remain in the engine. Their full inventory and complete version history live in [CHANGELOG.md](CHANGELOG.md).

## Citation

```bibtex
@software{vernier2026,
  author  = {Tarashansky, Alexander and {OpenEvidence}},
  title   = {VERNIER: Universal zero-configuration single-cell read mapping and quantification},
  year    = {2026},
  version = {1.0.2},
  url     = {https://github.com/openevidence/vernier},
  note    = {Corresponding author: OpenEvidence}
}
```

## License

MIT License — see [LICENSE](LICENSE). Copyright (c) 2026 Alexander Tarashansky, OpenEvidence.
