# Changelog

All notable changes to VERNIER are documented in this file.

## [1.0.3] - 2026-12-31

### Fixes
- **UMI read too long in some 10x libraries.** Where read 1 goes on past the UMI into the kit's constant bases or a weak poly(T), these could be read as part of the UMI. In SRR20277909 and SRR20277910 (10x 5′ v2, read 1 of 150 bases), 1.0.2 read a UMI of 22 bases; it has 10. **Remap a library if `umi_span` is longer than the kit's UMI.**
- **Ensembl GFF3 files gave every gene twice**, as `WBGene...` and as `gene:WBGene...`, and counts were split between the two. Some gene names were taken from words in the description. The GFF3 and the GTF of *C. elegans* release 113 now give the same 46,926 genes, names and exons. **Rebuild indexes made from an Ensembl GFF3.** GTF files and NCBI GFF3 files are read as before.

### Cell calling
- **Matrices without empty droplets.** Barcodes that all share one expression profile are no longer called: 0 of 640 simulated sets have a call, against 479 with 1.0.2. Barcodes are called when they differ from one another, which is learned from half of their molecules and tested on the other half.
- **Shallow libraries.** More real cells are found when a library has few reads: 11,665 instead of 211 in the mouse pancreas E15.5 library cut to 10 million reads, and 11,029 instead of 0 when that is thinned to a third.
- Calls are unchanged in the seven benchmark libraries at full depth. In 23 further libraries they change in five, all upwards: from 1 to 25,284 in SRR37004333, from 2,734 to 3,845 in DRR1097400, from 2 to 38 in SRR37846301, and in the two named below.

### Index
- **An index opens in 0.4 s instead of 6 to 7 s and needs no scratch files.** The whole file is checked before the first read is mapped, and a damaged file is refused. Older indexes still load.
- **Genomes above 4.3 Gb** are supported.

### New
- `--save-sidecar` keeps what a count matrix leaves out: splice junctions and 3′ ends by cell, counts from reads that name one gene alone, and molecules outside of genes. Read it with `vernier.read_sidecar`.

### What got worse
- **Slightly slower and more memory.** 787 s instead of 773 s for the seven benchmark libraries on 16 threads, as mapping with the new index takes longer than loading saves; level at 10 million reads. Peak memory is 8 to 15% higher (2.5 GiB at most), and index files are 18% larger.
- **Small sets of very similar cells may not be called** when the matrix has no empty droplets. Of sets drawn from purified cell types, sets of 24 Jurkat cells, 24 293T cells, and 24 or 96 NK cells with many molecules were called by 1.0.2 and are not now. Over all 300 sets, 76% of the cells are called instead of 57%.
- **Some shallow libraries may now have too many calls.** SRR38044268 goes from 63 to 35,631 called barcodes, although the study aimed for at most 10,000 cells, and SRR21518636 goes from 455 to 9,298; many of the new calls do not differ clearly from ambient RNA.

### Known limits
- Insertions and deletions beside a splice site are often missed: 8 of 54 simulated ones of up to 60 bases were found.
- A poly(A) tail is sometimes spliced to an A-rich stretch behind the gene.
- In the B-cell Multiome library cut to 10 million reads and thinned to a third, no cells are called.

## [1.0.2] - 2026-12-31

This release follows 1.0.0 on PyPI and contains everything listed under 1.0.1, which was not published on its own.

### Mapping
- **Introns of any annotated length.** Reads are joined over introns up to 3 Mb, or the longest annotated one, with or without a GTF; the limit was 500 kb. Simulated reads over every GENCODE intron longer than 500 kb, with those transcripts removed from the annotation: human 0 of 461 to 356 of 461 placed over the intron, mouse 0 of 318 to 242 of 318. With the annotation: 415 to 447 and 284 to 314. Reads over 3,000 ordinary introns are unchanged.
- **GC-AG and AT-AC splice sites** are recognised, at a cost that reflects how rare they are.
- **Every equally good copy of a repeat is kept.** The limits of 16 chains, 24 alignments and 256 copies no longer drop loci. Reads longer than 256 bases are compared to their end.
- **Poly(A) tails are part of the alignment.** A read is scored as transcript followed by tail, so a processed pseudogene no longer wins because its genomic copy contains the tail. Share of *Rpl19* counts given to the pseudogene *Rpl19-ps11* in five mouse libraries: 6.6 to 19.0% before, 0.3 to 2.5% now.

### Barcodes
- **Primers and adapters read as barcodes are left out.** They are recognised by what follows them: a cell's UMIs are random, a primer's continue with its own next bases. No primer sequence is stored. A barcode that merely ends such a sequence is kept if it has more molecules than the primer explains.
- **Barcodes synthesised one base short are joined to their cell.** They appear as three or four barcodes that share all but the last base. The base that was read as part of the barcode is kept with the UMI, so no molecules are merged. In a Drop-seq library, these barcodes also show T at the last UMI base in 98% of molecules, against 19% in the rest of the library, as expected of a missing base.
- **A linker is told from a dominant cell.** Versions 0.9.12 to 1.0.1 could take a short linker behind the barcode for the UMI (seen in a DNBelab C4 library) and count about half of the molecules. **Remap libraries of this kind.**

### Interfaces
- `vernier probe` reports `missing_dependency` when an SRA archive cannot be read because `libncbi-vdb` is not installed, instead of calling the archive corrupt.
- `--export-seqspec` covers Smart-seq3.
- `-t` is honoured by `probe`, `detect-chemistry` and index building. `probe` uses every core unless told otherwise.
- BAM and SAM never carry a `CB` tag for a barcode that is not in the matrix.
- GFF3 V, D, J and C gene segments are attached to their parent gene.

### Documentation
- The benchmark library SRR16976508 is 10x Multiome data from B cells. Earlier versions called it 10x 5′ PBMC.
- Run times are now measured on this version, three times each, on all seven libraries.

### What got worse
- **Slower than 1.0.0:** 777 s instead of 606 s for the seven benchmark libraries on 16 threads (1.28 times as long). Most of this comes from keeping to the number of threads asked for; 1.0.0 started about three times as many. The new alignment steps add about a tenth.
- **Up to 10% more memory than 1.0.0** on the seven benchmark libraries (2.2 GiB at most).
- **Drop-seq agrees less with STARsolo.** Per-cell UMI correlation falls from 0.999 to 0.952 and called-cell overlap from 0.211 to 0.201, because STARsolo keeps the pieces of split barcodes as separate cells. Without the 27 cells whose counts rose by more than a fifth, the correlation is 0.999.
- **Mean overlap of called cells with STARsolo** falls from 0.7041 to 0.7022 over seven libraries.

### Known limits
- A linker of nine bases or more directly before the UMI is not recognised; usually no UMI is reported.
- The cell caller rejects some barcodes with many molecules. On one Visium library, 11 spots with 4,800 to 25,500 UMIs that 1.0.0 called are no longer called, and 8 others with more than 4,000 UMIs newly are. All remain in the matrix.
- Repeat runs give the same barcodes, calls and counts, except for rounding in the last digits of fractional counts (at most 0.0000001 of a molecule).

## [1.0.1] - 2026-12-29

### Workflow & Production Interoperability
- **README Quick Start, CLI Short Aliases & Public Reproduction Script:** Updated `README.md` Quick Start to verified working `Vernier.from_reference(...)` / `v.map_and_quantify(...)` Python and CLI snippets, added `-g`/`--fasta`, `-a`/`--gtf`, `-x`/`--index`, `-1`/`--r1`, `-2`/`--r2` short aliases, added `tests/test_readme_quickstart.py`, and added self-contained public `benchmarks/reproduce.py` (`--quick` & `--all`).
- **Cell Ranger / STARsolo-Compliant SAM + Native BGZF `.bam` + Long-Read `--sam` (`vernier_sam.hpp`):** Emit real Phred base qualities in `QUAL`, `@PG` header records, raw `CR:Z`/`UR:Z` and post-error-correction `CB:Z`/`UB:Z` tags, plus `GX:Z`/`GN:Z`/`NH:i`/`xf:i`/`RE:A`/`XS:A`; write native C++20 zlib BGZF `.bam` (verified with RFC-1952 framing, per-block CRC32/ISIZE, and 28-byte BGZF EOF marker) whenever `--sam` / `out_sam` ends with `.bam`; and wired `out_sam` into `map_and_quantify_long_native()`.
- **128-Shard O(1) Parallel Accumulation & Thread Budget Discipline:** Moved barcode/UMI packing, O(1) vector per-worker equivalence-class interning, and flat shard staging inside parallel worker threads (`N_SHARDS=128`), shared the OpenMP pool across pilot/projection/calibration/mapping `PacketTeam`s, kept full `nt` workers for `.sra` streaming (`p_nt`/`r_nt` bounded by `nt_work`), and bounded `ParallelGzip` workers so peak OS threads drop `2.92x` at 60 cores (`181 -> 62` threads; `47.16 s`, monotonic `8t -> 16t -> 32t -> 60t` with bit-identical `counts_sha256`).
- **FASTA/Annotation Contig Diagnostics & GFF3 Support (`vernier_core.hpp`):** Added unquoted GFF3 attribute parsing (`gene_id=`/`ID=`/`Parent=`) and explicit non-zero error diagnostics naming example FASTA vs annotation contigs whenever 0 genes overlap (forwarding native `vernier_last_error()` into Python `RuntimeError`).
- **AnnData Ergonomics & Citation Metadata:** Populated `obs['is_cell']`, added `uns['vernier']['provenance_sha256']`, verified `write_h5ad()` round-trip serialization, and synced CFF 1.2.0 `CITATION.cff` and `README.md` BibTeX.

### Quantification, Shard Compatibility & Linked-Barcode Parity
- **Scale-Matched UMI-Deduplicated `GenicPriorContext` & Explicit `SHARD_FLAG_HAS_GENIC_LOG2`:** Deduplicated per-shard `(cb_pk, umi_pk, gene)` counts for `GenicPriorContext`, scaled `intergenic_reads` by empirical library PCR duplication factor, added explicit `SHARD_FLAG_HAS_GENIC_LOG2 = 1u << 5` for lossless legacy linear-shard mixing, and achieved LIVE `VER7` Open-7 Mean Jaccard **`0.7041 -> 0.7053` (`+0.12 pp`)**, `cb_celseq2_5cl` `0.5893 -> 0.5949`, `0 / 429,640` 5-seed flips, and all 5 null classes clean.
- **Linked-Barcode & Parse `.sra` Verification:** Verified empirical `q_dup`, `vernier_pilot.hpp` primary-version `cb_spans` sync, `merged_linked_spec` serialization, thread-local `.sra` decode accounting, and live 680M-read `SRR31111778` Parse `.sra` (`linked_decode_rate = 0.986175`, `96/96` merged partners, `884,735` barcodes).

## [1.0.0] - 2026-12-29

### Direct Bounded-Memory Compact Reference Index (`VER7`)
- Added the direct streaming compact reference index constructor (`vernier_index_io.hpp`, `vernier_centre.hpp`, `vernier_reachable.hpp`, `vernier_index_stream.hpp`, `vernier_assembly.hpp`, `vernier_projection.hpp`) writing the compact `VER7` (`7REV`) format while preserving bit-exact 15-array + GTF parity with `VER6` (legacy `VER5`/`VER6` indexes remain directly loadable).
- **Human `GRCh38` (`GENCODE v46`, 16T same-VM paired vs `v0.9.14`):** Build peak RAM **5055.2 -> 1204.2 MiB (4.20x lower)**, `.vidx` disk size **3181.0 -> 841.4 MiB (3.78x smaller)**, build+save wall **51.67 -> 44.50 s (1.16x faster)**, 15-array + GTF `PARITY_OK=1`. Load-time materialization: `0.63 -> 6.14 s` (`795.8 -> 909.4 MiB`) using scratch space in `VERNIER_TMPDIR` / `TMPDIR`.
- **Mouse `GRCm39` (`GENCODE vM36`, 16T same-VM paired vs `v0.9.14`):** Build peak RAM **4550.7 -> 1130.9 MiB (4.02x lower)**, `.vidx` disk size **2795.3 -> 734.1 MiB (3.81x smaller)**, build+save wall **44.43 -> 39.16 s (1.13x faster)**, 15-array + GTF `PARITY_OK=1`. Load-time materialization: `0.59 -> 5.57 s` (`756.8 -> 879.3 MiB`).
- **Live `VER7` Open-7 Mapping Verification (16T same-VM paired vs `v0.9.14` `VER6`):** All 7/7 datasets mapped directly from `VER7` `.vidx` files with **`7/7` `counts_sha256_equal == True`**, **`max |dX| == 0.0`**, **`max |dp| == 0.0`**, Mean Jaccard **`0.7041 -> 0.7041`**, Mean Pearson `r` **`0.9980 -> 0.9980`**, total wall **`456.5 -> 485.8 s`**, max peak RSS **`2069.9 -> 2074.0 MB`**, **`0 / 429,639` 5-seed flips**, and all 5 null classes clean (`0` false positives).

### Hardening & Portability
- **C-API & POSIX Safety:** Materialize `dense()` inside `try/catch` across all 7 C-API entry points (including `vernier_merge_shards`), return explicit `int` error status from `vernier_get_gpu_ptrs` and `vernier_cpu_lookup_kmers` (raising `RuntimeError` in Python on materialization errors), map temporary materialized lookup tables with POSIX-coherent `MAP_SHARED`, and enforce strict `high_begin` monotonicity (`high_begin[j+1] > high_begin[j]` and copy count `> 256`), `hv` write bounds, 0-width `get()` guard, and pre-chunk OOM bounds in `Decoder`.
- **`.pbx` Pre-Allocation DoS Guards (`src/vernier/_pbx.py`):** Enforce file-bounds offset/size validation, known codec checks, strictly increasing non-empty shard ranges, exact matrix capacity (`nnz <= rows * other_dim`), exact wire-layout bounds, RFC-1951 `1,032:1` deflate and RFC-8878 `32,768:1` Zstandard ceilings, incremental Zstandard shard decoding, and empty-`counts` header validation before allocating output arrays.
- **Alignment & Read-Only Packaging:** Use `np.require(..., requirements=["C", "A"])` on native ctypes buffers and verified `0555` read-only `site-packages` execution.
- **Documentation:** Updated `README.md` with working Python/CLI Quick Start commands, single clean benchmark figure (`figures/vernier_benchmarks.png`), and transparent `VER7` load/scratch notes.

## [0.9.14] - 2026-12-28

### Added
- **Deterministic joint cell-vs-ambient mixture caller (`src/vernier/_native/vernier_cells.hpp`):** Replaces the Monte Carlo Dirichlet-multinomial G-test caller (`call_cells_dm_gtest_csr`) with an exact, order- and thread-count-invariant deterministic generative mixture model operating directly on molecule counts. Eliminates barcode-call variance across runs (`29 -> 0` flips across all `429,639` barcodes on `cb-10xv2-5cl`), raises 7-dataset mean barcode Jaccard from **`0.5860` to `0.7041` (`+11.81 pp`)**, cuts quantification time from **`78.1` to `66.7 s` (`-14.7%`)**, cuts total wall time from **`558.8` to `546.0 s` (`-2.3%`)**, keeps max peak RSS flat (**`2086.8 -> 2086.7 MB`**), and preserves byte-exact count matrices vs `v0.9.12` (**`max |dX| == 0.000000`**, `7/7` SHA-256 identical).
- **Zero-dependency PBX1 v1 (`.pbx`) ingestion and export (`src/vernier/_pbx.py`):** Native read/write support for local files, HTTP(S) Range URLs, and open `PbxReader` handles across `vernier.read_pbx()`, `vernier.load_pbx()`, `vernier.write_pbx()`, `vernier.call_cells()`, `vernier call-cells`, `vernier map -o out.pbx`, and `vernier merge -o out.pbx`, with zero new mandatory dependencies and optional delegation to `panbiota_pbx` / `panbiota_atlas` (skipped when `load_counts=False`).

### Fixed
- **Compositional inversion & transformed/overdispersed nulls:** Eliminates inverted cell-vs-empty rankings in multi-cell-type libraries (Regime A1 AUROC `0.2715 -> 1.0000`, `FP_empty 100.0% -> 0.0%`; Regime B AUROC `0.0292 -> 0.9998`, `TP_Type2 1.9% -> 97.4%`) and achieves `0/1,500` (`0.00%`) false positives on binary `0/1`, `normalize_total(1e4)`, `log1p(norm1e4)`, `scaled_10x`, and `DM(conc=200)` nulls.
- **High-depth scaling, fixed-point accumulator bounds, & OpenMP isolation:** Applies uniform library-wide `MOST / max_row_sum` rescaling (both before and after `how_often()`), guards all-zero (`nnz == 0`) matrices against `0/0` division, normalizes all fixed-point accumulators (`axis()`, `apart()`, `blend()`, and cell-evidence variance) against signed `int64_t` overflow/underflow, isolates `n_threads` per calling thread via `num_threads(...)` without mutating global OpenMP state, and guards null `out_p_cell` in `vernier_call_cells()`.
- **PBX & CLI hardening:** Enforces `math.prod(shape)` overflow protection, exact `int64` within-row index wraparound/duplicate validation across leading empty rows, `< 2^31` `int32` bounds, complete shard partitioning, immediate tail-truncation detection, newline/CR rejection in written identifiers, `svg_qval`/`svg_category` preservation, held-back legacy metadata stripping, and non-clobbering `--isoforms` output derivation alongside `-o out.pbx`.
- **Memory hygiene:** Removes unused pre-saturation count copies (`x_tot_presat` / `X_tot_presat`) from `vernier_quant.hpp` and `quantify.py`.

### Known Limitations
- **Single-composition zero-soup boundary (`soup == 0`):** When a matrix contains a single homogeneous composition with no low-UMI empty-droplet background (`soup == 0`), cell vs empty identity is non-identifiable from composition alone and falls back to the empirical depth prior (~1,460 UMIs): pre-filtered pure cell plates below ~1,460 UMIs under-call, whereas cell-free single-composition ramps above ~1,460 UMIs (e.g., `linspace(80, 4200, 250)`) call barcodes as cells.

## [0.9.12] - 2026-12-28

### Fixed
- **Equal-cluster-weight dominant-clone layout recovery (`vernier_layout.hpp`):** Replaced raw read-weighted column dominance on short barcode windows (`6..24` bp, `HALF <= top < 0.95`) with a single continuous equal-cluster-weight diversity check (`>= 8` repeated cell clusters, `>= 5%` mass outside top-4 error clouds, `>= 4` diverse cluster-0 columns outside the window, and `< 4` conditional co-occurring linker jumps). Recovers `24 / 24` exact `[[0, 16]]/[16, 28]` layouts on the dominant-clone 10x reproducer (`48%`, `50%`, `55%` across 8 seeds; up from `7 / 24` exact with `1` silent corruption and `16` rejections on `v0.9.11`) and `70 / 80` across a smooth `48%..75%` held-out sweep (up from `6 / 80` on `v0.9.11`, zero `0.70` cliff), while keeping `12 / 12` `55%..76%` TSO concatemer artifacts rejected as `tso_concatemer_artifact`, `outer_2ver_adapter` exact `[[6, 22]]/[22, 34]`, and full 20M-read `microSPLiT SRR11940662` bit-identical 24-bp `[[10, 18], [48, 56], [78, 86]]`.
- **Within-cell agreement rescue for low-cardinality & imbalanced split-pool blocks (`vernier_layout.hpp`):** Added exact `LINK_MIN = 0.15` within-cell Cohen's kappa rescue with `KNOWN (0.80)` 1..2-bp shared-column gap bridging (eliminating error dead-bands under `2%..4%` sequencing error), multi-part partial-block completion (`< 8 -> <= 10` bp), and detached left/middle/right block recovery (`6 / 6` exact cell counts on the split-pool reproducer, up from `2 / 6` on `v0.9.11`).
- **Strict `[0, read_len]` physical span bounds & degenerate linked-fit rejection (`vernier_pilot.hpp`):** Unconditionally clamps all exported barcode and UMI spans strictly within observed physical read length and rejects degenerate moved/linked fits with `placed < HALF` (falling back cleanly to unmoved fixed-position discovery; `0 / 5` out-of-bounds spans on `4dom_20x4`).
- **Python `quantify_molecules` seam parity (`src/vernier/quantify.py`):** Passes pre-saturation `X_tot_presat` counts into `call_cells_dm_gtest_native` (`0 / 250` false positives on saturated depth-gradient nulls) and aligns `_deconvolve_barcodes_whitelist_free` with C++20 empirical Renyi-2 `m_eff` (`>= 16.0`, fixing 5-bp UMI saturation), full sorted multi-gene equivalence tuples, and exact union collision probability `q1 = q_dup + (1 - q_dup) * pr`.

### Verified
- **Open-7 paired parity (`v0.9.11` vs `v0.9.12`, 16 threads):** Literal `max |dX| = 0.0`, `max |dp| = 0.0`, `7 / 7` SHA-256 identical count matrices; quantification wall `79.1 -> 78.7 s`, mapping wall `562.9 -> 564.7 s`, max peak RSS `2085.4 -> 2084.9 MB`, probe wall `15.38 -> 16.30 s`, live 5-seed flip share `0.00006750 == 0.00006750`, and `0` false calls across all 5 mandatory null classes.

## v0.9.11

- **1.31x faster exact molecule-graph quantification:** Replaced per-cell UMI graph setup with pure standard C++20 `vernier_incidence.hpp`, fused raw-shard scans, and parallel per-cell source filtering, reducing Open-7 quantification wall time from 104.4 s to 79.5 s and total Open-7 wall time from 585.9 s to 563.4 s (-22.6 s faster across all 7 datasets).
- **First-principles mapper accuracy laws (strand, repeat/intergenic, 3' poly(A) retrocopies):**
  - Restored barcoded `one_way` gene-by-gene exon-vs-intron strand calibration on `PacketTeam` (resolving low-amplitude barcoded nuclear libraries cleanly while keeping unbarcoded Smart-seq2/3 protected and exact reverse-complement symmetry).
  - Restored symmetric `>256`-copy repeat suppression and added continuous posterior genic weighting `p_gen = z_gen / (z_gen + z_inter)` wired bit-for-bit identically across `ReadCache`, `.vsh` shards (`SHARD_FLAG_HAS_GENIC_Q8`), and UMI-mode `compute_isoforms=True` matrices, preserving 99.8% of human B-cell IgV counts.
  - Restored strand-specific `>= 3`-bp untemplated 3' poly(A) retrocopy neutralization, cutting mouse `Rpl19-ps11 / Rpl19` retrocopy leakage by 6.1x-6.4x while lifting parent `Rpl19` counts +9% to +29%.
- **Statistical & numerical hardening:**
  - Zero-leakage EM: restricted `usual[g]` strictly to pure-tie component initialization `(1 + lib_uniq_cells[g]) * usual[g]` (never iterated inside per-read E-step weights) and restricted unnormalized same-locus `PositionModel` weights to pure-tie components, eliminating 55.7%-99.6% phantom leakage onto unexpressed genes (0.0% across all three stress cases; explicit design tradeoff: identifiable cells with unique reads follow strict zero-leakage MLE rather than shielding single-SNP retrocopy variants via unnormalized `usual[g]`).
  - Zero-tuning-knob per-gene barcode deconvolution: replaced the uniform-gene collision assumption and hardcoded `-1.5` penalty with exact per-gene union collision probabilities `q1(g) = q_dup + (1 - q_dup) * p_r(g)` (`p_r(g) = 1 - exp(-n_(p,g) / M_eff)`), guaranteeing strictly non-negative match LLRs and strictly non-positive non-match LLRs at all UMI saturation levels (0.0 chimeric marker UMIs leaked; Open-7 mean per-cell UMI Pearson r 0.9958 -> 0.9981, `cb-celseq2-5cl` 0.9788 -> 0.9945).
  - Species-general foreign-genome filter: calibrated `SourceTest` conspecific allele/strain divergence to the universal ~95% ANI boundary (`CONSPECIFIC = 0.005`) and replaced the top-2 locus ceiling with a continuous gene-fraction concentration test (100.0% retention across 1-4 hypermutated genes and 0.0% loss on 3%-4%-divergent single-species strains).
  - Promoted all cell-caller depth/grid/simulation accumulators (including `A_sim`) to `int64_t` with safe asymptotic draws above `1e7` (0.11 s and 50/50 calls at 2.2e9 and 1.58e10, zero Clang UBSan implicit-truncation traps at depth 1e8) and enabled circular-origin wrapping for prokaryotic/mitochondrial `exon` GTF features.

All notable changes to VERNIER. Historical v0.4.x–v0.5.1 numbers come from [`benchmarks/numbers.json`](benchmarks/numbers.json); v0.5.2+ deltas come from the release verification tables and release notes.

## v0.9.10 (2026-12-27)

- **Reactive content-hashed stack provenance (`adata.uns["vernier_provenance"]`):** Added `src/vernier/provenance.py` wired into `map_and_quantify()` and `merge_shards()` with order-invariant shard fingerprinting, unified `hash_chemistry_spec()` normalization across live and `.vsh` layouts, recursive NumPy/HDF5 coercion, and canonical non-mutating CSR hashing (`sum_duplicates()` + `float32` cast before `eliminate_zeros()`).
- **Split-pool multi-version linker, filler, middle-UMI, and `sci-RNA-seq3` recovery:** Restored K=1..4 MDL mixture Profile-HMM decoding alongside the Bet B layout solver (with `V2` partner sync, `Frame::is_v2` refit support, whole-library `V2` coverage guard in `refit_linked()`, and K=1 per-column-absent fallback) plus between-parts UMI span discovery in `vernier_layout.hpp`.
- **Production `.sra` & split-pool hardening:** Protected discrete well blocks (`N >= 3`) from weak transcript correlation eviction in `place_leaves()` (fixing `SRR31111778` 974M-read full-`.sra` Block 3 recovery), unified reciprocal mutual-best + full-library count survivor + `O(N)` saturated-level skip + dense/hash partner merging across `vernier_linked.hpp` and `vernier_linked_mix.hpp` (85x faster on `DNBelab C4` `SRR39879322`, zero BD Rhapsody ghost-well overwrites), and moved `.sra` pilot and reader loops onto `PacketTeam workers(nt)` (eliminating `2x` thread oversubscription on high-core `.sra` runs).
- **Verified parity & sub-2.0 GiB footprint:** Bit-exact `0.0` `max_dX` and `0.0` `max_dp` vs v0.9.9 across all 7 Open-7 mammalian libraries (`2059.3 MB` max peak RSS, 7/7 sub-2.0 GiB), exact live 5-seed parity (`0.00009278`), 0 FP across all 5 mandatory null classes, 42/42 pytest files, 10/10 pattern-init ASan+UBSan native checks, and 4/4 strict compilers (Clang `-Wall -Wextra -Werror` 0 warnings).

## v0.9.9 (2026-12-27)

### Unified Short-Read and Long-Read Blind Layout, All-Three-Domains Prokaryotic GTF Support, and Sub-2 GiB Runtime
- **One-law blind layout inference (`vernier_layout.hpp`, `vernier_pilot.hpp`):** Replaced legacy protocol-specific heuristics with a single unified statistical layout solver covering both short-read and long-read single-cell libraries (net -389 lines in `src/` relative to v0.9.7: +3,442 / -3,831), raising exact published-kit recovery from 255/299 to 284/299 (290/299 within 1 bp), fixing 34/35 previously misread 10x runs (vs 28/35 exact-CB / 27/35 exact CB+UMI on v0.9.4), cutting plate-to-droplet miscalls from 21/150 to 1/150, recalling 7/8 pre-registered blind long-read 10x scRNA libraries (9/10 including two Visium spatial runs) with 0/303 false positives, and achieving 0/240 no-cell probe false positives, 0/216 synthetic inline scATAC false positives, and 0/21 real 10x scATAC false positives.
- **40.6x faster worst-case layout probing and exact Open-7 parity:** Reduced worst-case short-read probe time from 1136.7 s to 28.1 s (median 7.57 s to 2.38 s) and peak probe memory from 2379.0 MB to 1140.0 MB (long-read 1237.0 MB to 367.0 MB). On Open-7 (16 threads), v0.9.9 speeds up probing 1.8x (24.63 s -> 13.72 s) and cuts mapping wall time (510.3 s -> 492.8 s) and peak RSS (2044.2 MB -> 2040.9 MB, 7/7 below 2.0 GiB) while matching v0.9.7 with literal 0.0 entrywise count and cell-probability difference (`max_dX = 0.0`, `max_dp = 0.0`) and exact 5-seed parity on real `cb-10xv2-5cl`.
- **All-three-domains prokaryotic GTF support (`vernier_core.hpp`):** Added zero-tuning per-gene `CDS` (then `gene`) fallback strictly for genes absent from `exon` features (with empty `transcript_id` and `gene` symbol fallbacks), data-driven `p99_intron = 0` non-intronic chaining windows, and VER6-compatible `is_ori_wrap` circular origin-wrap guards preventing intergenic/antisense contamination across the circular break. On official NCBI RefSeq *E. coli* K-12 MG1655 (`GCF_000005845.2`), indexed genes rise from 215 to 4,651 (21.6x) and quantified UMIs from 35.0 to 1,869.0 (53.4x) with literal 0.0 difference on eukaryotic GENCODE references.
- **Deterministic twin-primer barcode canonicalization & multi-segment safety (`vernier_linked.hpp`, `vernier_pilot.hpp`, `vernier_sra.hpp`, `chemistry.py`):** Lexicographic tie-breaking in split-pool twin-primer partner merging guarantees identical barcode IDs between whole-library refit and explicit `--layout-from` runs (1.000000 Jaccard on Parse WT v2 `SRR31111778`); guarded multi-segment double-stagger layouts, normalized lowercase/RNA-U long reads in `_long_read_layout()`, guarded `T==1` in `LinkedLayout::fit()`, and tightened `SraLayout::choose()` trailing-token validation.
- **Open fixed internal constants & test hygiene:** Twelve audited sensitive internal constants remain open for future canonicalization in `vernier_layout.hpp`/`vernier_pilot.hpp`/`chemistry.py` (zero user tuning knobs). Retired `tests/native/check_linked_asan.cpp` (superseded by `tests/native/check_layout_asan.cpp`).

## v0.9.7 (2026-12-27)

### Split-Pool Linked Barcode Decoding & Partner Merging
- **Unified MDL profile-HMM linked decoder (`src/vernier/_native/vernier_linked.hpp`):** Rebuilt split-pool linked barcode discovery and alignment around a simplex profile-HMM with a unified `K = 1..4` MDL version loop, exact backward-suffix early-break fast-path bounds, fixed/variable structure alignment for multi-version linkers, path-compressed acyclic `same_as` parsing, and full strict Clang `-Wall -Wextra -Werror` cleanliness.
- **Full-library twin-primer partner merging (`src/vernier/_native/vernier_quant.hpp`, `vernier_capi.cpp`, `vernier_shard.hpp`, `chemistry.py`):** Added variance-stabilized excess-corrected Bhattacharyya partner-well merging across full libraries and `merge`, transitive `cb_remap` collapse across whitelist and LBF correction, and striped-mutex synchronization (`std::array<std::mutex, 64>`) during parallel partner-mapped LBF shard scans.
- **Direct vs. `merge` parity:** Bit-exact (`max |dX| = 0.0`, `0/12` split twins) under fixed alignment calibration; `obs_jac = 0.9995`–`0.9999` (`bc_umi r = 0.99997`–`0.99999`) on live Illumina human Parse WT v2/v3 SRA runs (`--layout-from`) where each shard calibrates its 1,000-read null pilot independently.
- **Verification:** Added `tests/native/check_linked_asan.cpp`, `tests/native/check_partner_lbf_race.cpp`, `tests/test_v094_linked_hmm_oracle.py`, `tests/test_v094_r2_audit_fixes.py`, and `tests/test_v094_r3_audit_fixes.py`.

## v0.9.6 (2026-12-27)

### Quantification & Paralog Resolution
- **Zero-extra-leakage pure-tie paralog EM (`src/vernier/_native/vernier_quant.hpp`):** In `solve_cell_em_squarem`, connected equivalence components that contain any cell-intrinsic unique read retain uniform initialization so pure EM converges without adding leakage onto unexpressed paralogs. Unidentifiable pure-tie components spanning distinct genomic loci initialize proportionally to whole-library unique-cell prevalence (`1 + lib_uniq_cells[g]`), normalized per connected component to its own read mass.
- **Bounded per-shard transient memory:** Added `on_end` shard callback to `MolAccumulator::for_each_raw_shard` to deduplicate, accumulate into `lib_uniq_cells`, and immediately free each shard's unique `(cell, gene)` vector upon shard completion.
- **Smart-seq3 diagnostic dedup (`src/vernier/_native/vernier_capi.cpp`):** Deduplicated `unlike_genome_cells` in `merge_ss3_quant_results` using `std::max` instead of double-counting across UMI and internal passes.
- **Verification:** Added `tests/test_v096_zero_leak_paralog_em.py` and `tests/test_v096_audit_fixes.py` covering pure-tie paralog tie-breaking, spill/shuffle/`merge_shards` parity, multi-component SQUAREM independence, Smart-seq3 `unlike_genome_cells` deduplication, same-locus neutrality, and opposing-prior invariance.

## v0.9.5 (2026-12-27)

### Performance & Memory
- **Persistent non-spinning `PacketTeam` executor (`src/vernier/_native/vernier_team.hpp`):** Replaced OpenMP busy-spinning inside mapping and projection loops with a portable C++20 worker team (`std::thread`, `std::mutex`, `std::condition_variable`, zero OS-specific syscalls, zero numeric literals). Speeds up aggregate 16-thread Open-7 mapping from 808.0 s to 580.8 s (1.39x faster; faster on 7/7 libraries) with exact bit-for-bit parity (`max |dX| = 0.0`, `max |dp| = 0.0` across all 7 Open-7 datasets).
- **Glibc `M_MMAP_THRESHOLD` pinning (`src/vernier/_native/vernier_capi.cpp`):** Pinned glibc `M_MMAP_THRESHOLD` to 128 KiB on Linux at probe and index-load entry so large transient probe and worker buffers return immediately to the OS via `munmap()`. Reduces Open-7 peak RSS from 2496.7 MB to 2062.3 MB (-434.4 MB; lower by 317-539 MB on all 7 libraries, 6/7 below 2.0 GiB).

### Reliability & Diagnostics
- **Relative `.sra` path canonicalization (`src/vernier/_native/vernier_sra.hpp`):** Canonicalizes local `.sra` paths with POSIX `realpath()` before calling `libncbi-vdb` and reports numeric `rc_db`/`rc_tbl` codes with a `/etc/ncbi/default.kfg` / `VDB_CONFIG` hint for reference-compressed alignment-sorted cSRA archives.
- **Build & verification:** Added `vernier_team.hpp` to `setup.py` extension dependencies, added native ASan+UBSan+TSan test `tests/native/check_packet_team.cpp`, added `tests/test_v095_packet_team_parity.py`, and added `test_sra_relative_path_canonicalized_and_diagnostic_hint` in `tests/test_sra_and_shards.py`.

## v0.9.1 (2026-12-25)

### Memory, Portability & Backward Compatibility
- **Streaming seed projection (-37.9% peak RAM):** Projects only the seed buckets observed in the current library into a compact resident hash table (`vernier_projection.hpp`), dropping Open-7 peak RSS from 4,202.4 MB to 2,611.6 MB on full human GRCh38 / mouse GRCm39 without rebuilding indexes.
- **Zero-sidecar `VER5` backward compatibility:** Existing `v0.7.x` `VER5` (`5REV`) indexes load directly and reconstruct high-copy repeat postings on load with bit-exact parity (`0.0` max count and `p_cell` difference vs native `VER6` on GRCh38 and GRCm39).
- **Portable SIMD & exact arithmetic:** Runtime-dispatched AVX2/VBMI kernels (`vernier_fast.hpp`, portable `-march=x86-64` builds cleanly with zero unguarded vector instructions), bounds-guarded `Word6::scan`, batch-disjoint `ReadSchedule` (`2*BATCH` defer gap, `<20 bp` tag-0 exclusion), and exact big-integer `WeightProduct` multi-gene UMI weighting (`0/96` permutation failures).

### Chemistry Probing, SRA Split-Segments & Source Filtering
- **Symmetric two-pass chemistry probe:** Fixes 9-bp half-barcode truncations across long/equal-length mates (`28/28` G11 + stratified SRA libraries, `28/28` exact R1/R2 swap symmetry including `<45 bp` equal-length mates), replaces hardcoded Tn5 sequences with sequence-agnostic constant-linker detection (`0/21` real 10x scATAC libraries, `0/126` 12k windows, `0/32` canonical/mutated inline scATAC), and skips homopolymer-only reads during `.sra` pilot sampling.
- **Position-agnostic SRA split-segment joining:** Cleanly joins split-barcode segments across `8/8` real NCBI `inDrops v3` libraries and Nextera readthrough runs without joining pooled sample indexes (`SI-TT` hopping) and selects the cDNA mate cleanly on equal-length PE150 3-segment archives.
- **Continuous per-cell somatic hypermutation rescue (`vernier_source.hpp`):** Smooth leave-top-2-single-gene-loci-out posterior weight recovers +59% to +61% B-cell immunoglobulin variable-region UMIs (`SRR24319001`: `95,311.6 -> 152,965.7`, `SRR24301818`: `117,230.6 -> 186,770.3`) while excluding multi-gene sentinels (`UINT32_MAX`), keeping wrong-species rejection at 0 false cells, and reporting `unlike_genome_frac` and `unlike_genome_cells` telemetry (preserved across Smart-seq3 merges).
- **Protocol-agnostic gene-level strand calibration & quantification parity:** Replaces the fixed 0.80 read-vote strand threshold with gene-level exon-vs-intron strand calibration, restores `gene_forms` spliced/unspliced priors across long-read, Smart-seq3, and `merge_shards` paths, and restores whole-file `MinHashPilot` linked-layout refitting (`__LINKED__`) for exact read-order shuffle invariance.

## v0.8.0 (2026-12-24)

### Breaking / Format Changes
- **Index format upgraded to `VER6`:** High-copy seeds (`> 256` occurrences) are retained in suffix-sorted order at index build (query retains up to 256 equally good hits at `vernier_core.hpp:3486`). Rebuild existing `VER5` indexes (GRCh38 index builds in 83.6 s on 16 threads into 3.34 GB SI / 3,181.0 MiB, +5.95% vs VER5 3,002.3 MiB; GRCm39 +5.48%, 2,650.0 to 2,795.3 MiB).
- **Shard format upgraded to version 2:** Shards and `merge` must come from the same version.
- **Spliced / ambiguous layer convention change:** Exonic reads without an intron overlap are now assigned to the `spliced` layer (matching transcript-exact `splici` convention; intronless genes and retrocopies are 100% `spliced`, while `ambiguous` covers only reads compatible with both spliced and unspliced isoforms). Previously (v0.4.0–v0.7.0), exonic non-junction reads were placed in `ambiguous`.

### Added & Improved
- **Suffix-sorted high-copy repeat placement (`vernier_core.hpp`, `VER6`):** On 66.6M-read 10x v3 PBMC, `PNLIPRP1` drops 352x (18654.3 to 53.0 UMIs; STARsolo EM 0.0) and `MED11` drops 142x (45904.1 to 322.5 UMIs; STARsolo EM 141.5). Mapped reads rise +458,589 and gene-assigned reads rise +297,946 while total UMIs shift -5.84% (18361352 to 17289856; called-cell UMIs -6.29%), accounted for by lncRNA (-707.5k), protein-coding (-240.9k net), and processed-pseudogene (-123.0k) reductions.
- **Transcript-exact splicing, read-through disambiguation, and retrocopy EM (`vernier_core.hpp`, `vernier_position.hpp`, `vernier_quant.hpp`, `vernier_capi.cpp`):** Zero-cost known splice junctions, library-learned transcript position profiles, 24-bp transcript-end merging (`cleavage_window = 24` in `vernier_core.hpp:1251`), and shared-locus one-exon handling cut PBMC processed-pseudogene UMIs by 65.6% (188061.9 to 64786.0) while lifting `EEF1G` (6474.8 to 13428.5; STARsolo EM 4152.2) and `IGLC1` (202.8 to 621.8; STARsolo EM 136.3). On mouse Pancreas E15.5, `Rpl19` recovers 24.2x (3354.9 to 81305.9), `Rpl19-ps11` drops 34.7x (78013.2 to 2247.0), and spliced velocity Pearson r vs STARsolo rises 0.8343 to 0.9457 (unspliced TVD 0.1433 to 0.1261).
- **Empirical quality-calibrated & constant-Q site-recurrence foreign-read filtering (`vernier_source.hpp`, `vernier_capi.cpp`):** Learns per-gene allele frequencies, library-wide base-quality calibration, and per-site recurrence for constant-quality (SRA Lite) files from an order- and strand-invariant calibration sample (`QualityContrast`, canonical RC-invariant quality storage in `MinHashPilot` and `.sra` row reload). On human GRCh38 (100k reads each), foreign UMIs drop 6.4x (cow: 45019 to 6980) to 48.3x (SRA Lite mouse: 43684 to 905), rat and chicken drop to 0, mouse drops 43.4x (1007), and baboon drops 33.0% (80222 to 53709), three human positive controls stay intact (89800, 91646, 92843), and heavily somatically mutated V genes retain ~32% of reads at 15% divergence (72% at 10%, vs 73% / 91% in v0.7.0).
- **Transcript-aware Nanopore long-read alignment (`vernier_transcript.hpp`, `vernier_core.hpp`):** Aligns ambiguous gapped long reads directly along annotated transcripts with separate poly(A) tail scoring. On real Nanopore (`ERR12185721`), processed-pseudogene UMIs drop 82.4% (16700.4 to 2932.2) while retaining 99.1% of total UMIs (604726 to 599230), with wall time moving from 80.57 s to 191.78 s.
- **Blind multi-part split-pool detection and poly(T)-safe chemistry detection (`vernier_linked.hpp`, `chemistry.py`):** Excess-agreement barcode detection eliminates poly(T)/poly(A) mis-slicing (lifting blind PE150 10x GSA exact 16-bp detection from 22/24 to 24/24; the 25th cohort run `CRR1001256` is unbarcoded bulk in both versions) and refuses failed all-T/all-A Read 1 libraries with exit 3. Blind split-pool mapping resolves full multi-part layouts on Parse (937 to 6742 cells, 39.89 to 35.19 s, -11.8%), SPLiT-seq (614 to 1797 cells, 40.27 to 33.91 s, -15.8%), ScaleBio (916 to 1810 cells, 39.60 to 36.95 s, -6.7%), and 24M human+mouse split-pool mix (adding missing 3rd barcode part `[86, 94]`, lifting median cell UMIs 10.6x from 1029.1 to 10867.6 while consolidating 689 to 389 cells and 286900 to 61390 obs, 92.02 to 84.96 s, -7.7%). Restores 21/21 real 10x scATAC refusal (126/126 12k windows, exit 3) via same-molecule cDNA k-mer overlap verification, and gates the ambiguous `paired_no_cb` fallback behind `allow_unbarcoded=True` (refusing 16/16 16-bp PE100/PE150 inline-barcode scATAC libraries by default; PE50 inline scATAC carries over from v0.7.0 and is queued for v0.9.0; 2 of 5 yeast Smart-seq libraries now require `--allow-unbarcoded`).
- **Invariance & sanitizer hardening:** Fixed `__LINKED_AS_GIVEN__` tag matching for merged split-pool shards; moved quality-variance detection to the order-free calibration sample for exact 0.0 mixed-quality lane-order invariance; stored canonical-orientation qualities inside `MinHashPilot` (and oriented `.sra` row-reloaded qualities) for exact 0.0 read-order, thread-count, and reverse-complement invariance on both droplet and full-length no-UMI libraries (1.0000 RC Jaccard and 0.0 max count diff on 1M real human reads; full-GRCh38 genome mirroring can still leave minor exact-tie residuals); canonicalized constant-quality representative sorting across both strands (`min(s, rc(s))`); ensured exact 0.0 `.sra`-vs-FASTQ parity across droplet, paired full-length, AND single-end reads (`need_meta=true`, all-copy canonical min quality, unified `1,000`-read `>=20`-bp single-end pilot, and matching `cal.threshold_for_len` floor — verified 0.0 max diff on 3 real single-end yeast runs totaling 1.02M reads); added exhaustive rate/probability/bounds/ACGT/rollback validation to `LinkedLayout::parse` (0 crashes across 22-field ASan+UBSan fuzzing); and guarded empty-read `memcpy` and `sc[c]` indexing under GCC `-O3 -Wall -Wextra -Werror` and ASan/UBSan.

### Open Audited Constants Inventory (v0.8.0)
- **New in v0.8.0:** `ORDINARY = 0.001` (`vernier_source.hpp`); `cleavage_window = 24` (`vernier_core.hpp:1251`); query-time cap of `256` equally good places (`vernier_core.hpp:3486`); linked split-pool tolerances in `vernier_linked.hpp` (`PILOT = 40,000`, `OLIGO_DT = 12`, `Z = 3.0`, shift band `J <= 60`, `piece < 4`); 6 swept sensitive detector constants (`sigma = 4`, `longest = 36`, `fewest = 5`, `edge = 0.5`, `halfway = 0.5`, `copies = 0.8125`) and 2 mild detector constants (`per_cell = 6`, `linked_half = 0.5`) in `chemistry.py` (sensitivity-swept across 215 real SRA libraries + 8 null classes), plus 2 unswept UMI-free scATAC overlap constants (`overlap = 0.005`, `z = 3.29`; queued for v0.9.0 C3 sweep).
- **Carried unchanged from v0.7.0 (13 constants):** strand majority `0.80` (`vernier_capi.cpp`), `u_med 0.5`, `hi_start 0.95`, `it < 2`, `pseudo 1.0`, shrinkage constant, conformal gate `n_ref * alpha >= 1` (`vernier_quant.hpp`), `n_const_gaps >= 2`, `4` live UMI cycles, chemistry entropy `1.2/1.35`, coverage `0.92` (`chemistry.py`), `mm_window = 0.8 * (match - mismatch)` (`vernier_core.hpp`), and unchanged v0.7.0 cell-caller / EM tolerances.

## v0.7.0 (2026-12-23)

### Fixed
- **Complete tied-locus retention for high-copy reads (`vernier_core.hpp`):** Ordered the candidate locus list before checking for ties extending past slot 64 and added deterministic genome-position tie-breaking so equally scoring loci on late-sorting chromosomes are never dropped.
- **Complete RNA `U`/`u` -> `T` canonicalization (`vernier_gz.hpp`, `vernier_capi.cpp`, building on PR #12 by `@kvnloo`):** Extended `U`/`u` -> `T` canonicalization to the parallel gzip block reader and `load_whitelist_file` (covering `<= 28 bp` 1-N rescue and `> 28 bp` string whitelists).
- **Hardened v0.6.2 regression tests:** Added a tied-fractional sorted-index column-shuffle test and an empty-stream (`raw_n == 0 -> -1`) scanner guard test; moved `_make_native_const_run_cb` docstring to function start.

### Faster
- **Provable fast-path mapping (`vernier_fast.hpp`, `vernier_core.hpp`):** Added exact fast-path proofs for dynamic programming, local exon search, and null-gate code lengths (falling back to the reference kernels whenever a proof does not apply), skipped loci that provably cannot affect a read's result, batched seeding in groups of 16, and added a 64 MB repeated-read cache.
- **Parallel single-member gzip decompression (`vernier_gz.hpp`):** Decompresses regular gzip files (including single-member archives) across multiple threads with block-based FASTQ parsing, while preserving exact error handling on truncated streams.
- **32-shard parallel quantification and start-up (`vernier_quant.hpp`, `chemistry.py`, `_native_bridge.py`, `pipeline.py`):** Parallelized barcode correction, regrouping, and matrix assembly across 32 shards; precomputed Monte Carlo draw constants once (identical draws verified by `check_draws.cpp`); vectorized chemistry cross-locus grouping; and overlapped pandas/anndata imports with native mapping.
- **Verified same-host 16-core speedups:**
  - Full CLI (output written to disk): 10M 10x v3 PBMC 76.37 s to 30.75 s (2.48x vs v0.6.2, 1.44x faster than STARsolo 2.7.11b at 44.23 s; 3.79 vs 31.36 GiB RAM); 10M 10x v2 5-cell-line 90.21 s to 36.38 s (2.48x vs v0.6.2, 1.66x faster than STARsolo at 60.22 s; 3.79 vs 29.90 GiB RAM).
  - Open 7-dataset pack: 2.38x–2.86x faster on every dataset (1338.6 s to 517.8 s; 1699.0 s to 735.5 s with nulls), suite peak RSS 4.57 to 3.84 GiB, mean barcode Jaccard 0.5996 to 0.6000.
  - Everyday runs (in-Python, 3-run median): PBMC 2M 20.34 s to 9.56 s (2.13x), 10x Flex .sra 69.11 s to 39.92 s (1.73x, identical counts and calls), feature-barcode refusal 4.90 / 4.46 s to 2.76 / 2.62 s (1.70x–1.78x).
  - Native verification: added `tests/native/fuzz_kernels.cpp`, `tests/native/fuzz_gzip.cpp`, `tests/native/check_draws.cpp`, `tests/test_fast_kernels.py`, and `tests/test_tied_loci.py`; 13 open constants unchanged from v0.6.2.

## v0.6.2 (2026-12-22)

### Summary
- **13.1x–13.8x faster native non-RNA refusal (`src/vernier/_native/vernier_capi.cpp`, `src/vernier/_probe.py`, `src/vernier/chemistry.py`, `src/vernier/_native_bridge.py`):** Adds C++20 `vernier_min_window_const_run` (matching Python `_bio_min_block_constant_run` across file sizes, mixed-case bases, `+0.25` `'N'`-base scoring, `>20%`-N read filtering, and equal per-lane read quotas on multi-lane inputs) wired into both `probe` and `detect_chemistry`/`map`, dropping 10x 5' Feature Barcode refusal from 67.34 s / 59.46 s to 4.87 s / 4.52 s while preserving all v0.6.1 prefix-biased RNA rescues (open `null_coordsorted_prefix_bias` + 90%-duplicate `12k`/`40k`/`100k`/`150k` prefixes all return exit 0 in both `probe` and `detect_chemistry`, while `170k` returns exit 3).
- **Single-mate `.sra` exit-3 guard and `--layout-from` enforcement (`src/vernier/pipeline.py`):** Single-mate `.sra` archives (`ERR13381697`) and saved exit-3 `--layout-from` probe JSONs raise `UnresolvedChemistryError` (exit code 3, `single_mate_only`, vs. exit 1 in v0.6.1) unless `--allow-unbarcoded` is explicitly passed (recovering 357,618 counts in `1 x 63,140`). Handles `"exit_code": null` safely (note: passing a saved exit-3 probe JSON for paired unbarcoded files also requires `--allow-unbarcoded`).
- **File-wide dead interior UMI cycle recovery (`src/vernier/_native/vernier_capi.cpp`):** During the full-file pilot pass on seekable FASTQ and `.sra` inputs, tracks observed ACGT bases per UMI cycle (`uint64_t umi_acgt_seen`); if an interior cycle has zero ACGT bases across the entire file and at least 4 live cycles remain, masks only that dead cycle before `umi_is_valid` (sporadic `'N'` bases on live cycles and tile-local dead cycles remain strictly rejected; non-seekable pipes/FIFOs stay unmasked; for both FASTQ and `.sra` `--emit-shards`, any non-zero `umi_dead_mask` is recorded in the shard layout JSON so `merge` refuses mixed clean/dead-cycle shards while matching dead-cycle shards including `--spot-range` splits merge cleanly).
- **Exact majority-zero-row, sorted-index column-shuffle, and non-canonical CSR invariance (`src/vernier/_native/vernier_quant.hpp`, incl. PR #10 by `@kvnloo`):** Accumulates row totals in `int64_t` fixed-point (`scale = 2^20`, with double fallback above `1e10`) and computes `u_med`, small-sample `n_pos < 20` handling, fold stratification, and BH denominators strictly over positive-count (`u > 0`) rows, eliminating 2x-zero-row collapse (Flex & 2M PBMC max diff 0.9901 to 0.0; 20%-thinned 2M PBMC with zeros kept 0 to 370) and sorted-index 5-column-shuffle drift (Flex 0.0051 / 2 flips to 0.0 / 0 flips; 2M PBMC 0.0209 to 0.0), while preserving PR #10's canonicalization of unsorted/duplicate CSR, `+Inf` filtering, and `n_genes == 0` zero-fill.
- **100% `VER5` binary index compatibility & open constant inventory (`13 open`):** `src/vernier/_native/vernier_core.hpp` has 0 bytes diff vs. `3b7f02d9`; loading a v0.6.1 `VER5` index in v0.6.2 emits 0 warnings and produces 0.0 max `dX` / 0.0 max `dp` (0 flips). Open non-derived constants stand at 13 (12 carried from v0.6.1 + `>= 4` live UMI cycles guard for dead-cycle masking).

### Verified Benchmarks (live paired `3b7f02d9` vs `v0.6.2`, 16 CPU threads)
- Open pack `eval/vernier --mode full`: 7/7 blind exact layouts, 12/12 nulls pass, mean Jaccard 0.6000 to 0.5996, UMI Pearson 7/7 identical, peak RSS 4.58 to 4.58 GiB.
- 2M PBMC end-to-end (3-run median): 19.98 to 20.00 s, peak RSS 3.48 to 3.48 GiB, 5-seed flips 2.43% to 2.24%.
- 10x Flex end-to-end (3-run median): 70.60 to 70.17 s, peak RSS 4.79 to 4.79 GiB, 5-seed flips 2.94% to 2.34%, 10-seed flips 3.44% to 3.42%.
- Ambient-only empty droplets (`91,047` rows `<50` UMI from 2M PBMC): 196 to 195 calls.

## v0.6.1 (2026-12-21)

### Fixed & Improved
- **Multi-tier combinatorial leave-one-block-out cross-fitting (`chemistry.py`, `_probe.py`):** When `>= 2` genuine constant linkers (`H < 0.80`) separate `>= 3` variable barcode blocks, leave-one-block-out cross-locus agreement across all other variable blocks blindly recovers full multi-tier split-pool layouts (verified live with staged receipt on 4-tier PIP-seq `SRR24482193`: `cb_spans=[[0,8],[11,17],[20,26],[31,39]]` `28 bp`, `umi=[39,51]` `12 bp`, `probe` `droplet_ok` `exit 0` `conf=0.8681` vs. 1-tier `[[31,39]]` `8 bp` `conf=0.027` in `v0.6.0`), paired with `alt_cb` combinatorial fallback when the primary stream returns `None`.
- **Windowed non-RNA guard & unified `probe()`/`map()` pilot (`chemistry.py`, `_probe.py`, `pipeline.py`):** Computes the constant-handle run across contiguous `2,000`-read windows and escalates the pilot (`10k -> 64k -> 160k`) whenever `const_run >= 10`. Monotonically rescues coordinate-sorted prefix-biased RNA up to `158,000`-read prefixes (`9.6k`, `19k`, `62k`, `150k`, `158k` all exit `0`, `170k` exits `3`; real `null_coordsorted_prefix_bias` exits `0` in both `probe` and `map` with `32,380` barcodes recovered and `confidence = 0.0`) while continuing to reject fixed-handle ADT, TotalSeq-B/C, CMO, and CRISPR sgRNA libraries (`exit 3`). Note: `grow_paired_cb` escalation in standalone `probe()` currently applies to paired FASTQ files (`not is_sra`).
- **Non-conserved 1-bp interior barcode gap bridge (`chemistry.py`):** Bridges single noisy high-entropy interior barcode cycles (`H >= 1.0` bits) cleanly back into contiguous cell barcodes while leaving conserved constant-base linkers split.
- **100% `VER5` binary compatibility & bit-exact cell-calling parity (`0` bytes C++ diff vs. `v0.6.0`):** Both `vernier_core.hpp` and `vernier_quant.hpp` are unchanged vs. `v0.6.0` (`22a81ef1`). Existing `v0.5.2`/`v0.6.0` `VER5` indexes load with `0` warnings and `0.0` `max |dX|` / `0.0` `max |dp_cell|` / `0` called-cell flips on 2M PBMC and 10x Flex. Preserves community YAML-fallback enhancements from PR #7.
- **Open constant inventory:** 12 open non-derived constants (`11` carried from `v0.6.0` plus `n_const_gaps >= 2` constant linkers for multi-tier combinatorial LOBO in `chemistry.py`).

## v0.6.0 (2026-12-20)

### Added
- **Zero-knee compositional cell caller (`call_cells_dm_gtest_csr`):** Replaces the 0.5.x depth-threshold caller with a two-component compositional test (Kiefer-Wolfowitz NPMLE 2-sample G-test with `n_mc = 2048` plus a 31-split 5-fold cross-fitted saddlepoint LRT with a depth-matched split-conformal guard at `n_ref * fdr_alpha >= 1.0`, BH FDR 0.01) running directly on continuous EM molecule counts.
- **Exact ONT direct-RNA uracil (`U`/`u`) support:** Native `U`/`u` encoding identical to `T`/`t` across alignment, `MinHashPilot::canon_seq_hash`, poly-T/U scanning, quantification, and chemistry inference (0 alignment diffs and 0.0 max count diff across 15,000 real `ERR12185721` reads).
- **Derived Smart-seq3 5'-prefix length:** Replaces the hardcoded 8-bp 5'-prefix window with `k_p5 = ceil(log4(N))` (open non-derived constant inventory is now 11: 4 from 0.5.2 plus 7 caller constants (`u_med` 0.5, `hi_start` 0.95, `it < 2`, `pseudo` 1.0, shrinkage `z2/(z2+1.0)`, conformal gate `n_ref*alpha>=1`, and `K_FOLDS=5`); `w_amb` and the 8-bp prefix window removed).
- **Direct Python caller warning & clean-venv test hygiene:** `call_cells_dm_gtest_native(..., obs_names=None)` emits a `UserWarning` when barcode names are omitted (the pipeline always supplies barcode hashes); fixed `PYTHONPATH` shadowing in `tests/test_probe.py` and `tests/test_sra_and_shards.py`.

### Verified Benchmarks (0.5.2 -> 0.6.0)
- **VER5 binary compatibility (zero rebuild required):** `v0.6.0` loads `v0.5.2`-built GRCh38 `VER5` `.vidx` files (3,148,102,132 bytes) with zero warnings and yields 0.0 `max_abs_diff_X`, 0.0 `max_abs_diff_p_cell`, and 0 called-cell symmetric difference on 2M PBMC (1,055 vs. 1,055).
- **Frozen open + null suite (`eval/vernier --mode full`, 13 of 13 nulls clean):**
  - Depth-gradient null: 4,846 -> 0 (of 4,996); shuffled real-depth Poisson: 211 -> 0 (of 4,355); constant-density Poisson disk-spill (500 / 2,000 / 6,000): 488 / 2,000 / 6,000 -> 0 / 0 / 0 (`max_diff = 0.0`).
  - 10x open barcode Jaccard vs. STARsolo: mouse pancreas E14.5 0.8979 -> 0.9278, E15.5 0.9079 -> 0.9234, Multiome GEX `SRR16976508` 0.6963 -> 0.7107, `cb_10xv2_5cl` 0.9417 -> 0.9332.
  - Non-10x recall vs. Jaccard trade (mean 7-dataset Jaccard 0.6825 -> 0.5997): 100.0% STARsolo recall on `cb_dropseq_mix` (1,305 of 1,305, plus 16,835 lower-UMI cellular-profile beads with median 184 UMI, median per-UMI cellular log-likelihood +0.1635 vs. +0.0314 ambient, median spliced fraction 0.4054 vs. 0.4280 STARsolo, Jaccard 0.1992 -> 0.0719), `cb_celseq2_5cl` (196 of 196, Jaccard 0.5833 -> 0.3475), and `cb_sortseq_mix` (179 of 179, Jaccard 0.5508 -> 0.2832).
- **Full multi-lane 10x, thinning, plates, and adversarial nulls (all measured on both 0.5.2 and 0.6.0):**
  - Multi-lane `pbmc_1k_v2`: 1,021 -> 1,260 (100% kept; 13 at <=10 UMI, 5 at <=5 UMI); multi-lane `pbmc_1k_v3`: 1,218 -> 1,337 (100% kept; 10 at <=10 UMI, 8 at <=5 UMI); single-lane `pbmcv2_full`: 2 at <=5 UMI; `pbmc5p_full` & `pbmc5p_500k`: 0 at <=10 UMI; `flex_full`: 4,096 -> 8,479 (3,584 of 4,096 kept, 512 dropped with median 675 UMI, 2,203 calls <100 UMI, 39 at <=10 UMI / 31 at <=5 UMI on single-seed pipeline run, 40–99 (median 68) / 35–94 (median 62) across 5 seeds; split-conformal guard has no effect on Flex).
  - Pure compositional trade on low-depth PBMC & pre-filtered matrices: 2M PBMC drops 174 of 1,228 real small lymphocytes (1,054 kept + 1 new = 1,055); binomial thinning at 60/40/20/10/5% recalls 787 / 476 / 326 / 91 (range 9–228 across thinning draws) / 8 of 1,228 (0.5.2: 1,224 / 1,205 / 1,206 / 1,188 / 1,182); cells-only calls 781 of 1,228 (0.5.2: 1,157); homogeneous 1-cell-line 384-well plate calls 0 of 384 (0.5.2: 384).
  - Adversarial nulls: 13 dominant-plus-flat & crossed depth-by-dominant families (260 draws) drop from 260 of 260 failing in 0.5.2 (54,907 FPs) to 0 of 260 in 0.6.0; constant-density Poisson (n = 20,000) drops from 20,000 to 0; rare 100-UMI cells beside 5,000-UMI cells jump from 0.0% to 100.0% recall; 5-seed union flip share is 1.96% (2M PBMC), 2.68% (Flex), 0.41% (500k 5'), 3.40% (800k), 5.42% (1.2M), and 29.6% (400k).
- **Timing & memory (3x interleaved, 32 threads):** 2M PBMC quant 1.018 -> 1.958 s, map 5.25 -> 5.25 s, e2e 11.81 -> 12.98 s, peak RSS 3.485 -> 3.586 GiB; Flex `SRR35596074` quant 2.211 -> 3.221 s, map 24.60 -> 24.61 s, e2e 48.67 -> 51.85 s, peak RSS 6.265 -> 6.257 GiB (`max |dX| == 0.0` across all 18 real libraries).

## 0.5.2 (2026-12-20)

- **Breaking change — index format bump (`VER5`, rebuild required from v0.5.1) & exact reference-order invariance (`vernier_core.hpp`, `vernier_capi.cpp`):** Bumps binary index magic from `VER4` to `VER5` (loudly rejecting pre-v0.5.2 `VER3`/`VER4` files with an actionable rebuild message). Sorts FASTA contigs canonically by name, sorts splice edges deterministically by `(donor, acceptor, strand)`, switches syncmers and repeat/junction/L2 postings to strand-pooled order-independent drop-all (pooled posting cap 256, junction 32, L2 48, including O(N) two-pointer pooling on long reads), applies single-path bidirectional mirrored chaining DP, canonicalizes exon/splice tie-breaks, guards all 2-bit `'N' == 'A'` sites, removes the 6.0 linear-collapse cutoff, and fixes the Kraft-mixture sign in `mdl_null_adjustment_bits`. Full 194-contig GRCh38 reversed-contig permutation drops from 191,787 diffs (max 10.00) in v0.5.1 to 0 of 1,088,884 diffs (max 0.0); `chr21+22` shuffle pseudobulk r rises from 0.8553 to 1.0000 (max diff 6.000 to 0.0); `chr22` 7,387-read mirror drops from 119 to 0 (on a 101,348-read whole-genome off-target chr22 stress set, 931 of 77,500 entries still differ); known-origin majority-repeat `chr1 < 20 Mb` bias drops 6.9× (3,734 to 539; overall survey wrong placements 14,833 to 13,759).
- **Blind chemistry & probe fixes (`chemistry.py`, `pipeline.py`, `cli.py`):** Adds 2-strided 8-bp conditioning windows, 4-fold out-of-sample cross-fit, median `cb_top`, dead-N UMI edge clipping, bounded single-block CB (<= 36 bp) and UMI (<= 24 bp) droplet validation, and clean exit code 3 (`UnresolvedChemistryError`, opt-in `--allow-unbarcoded`) when long reads lack detectable barcodes or when blind `vernier map` receives non-RNA fixed-oligo/short-tag (ADT/HTO/CMO/ATAC) libraries (`status=atac_or_short_tag_only`, preventing phantom cell calls). Frozen open pack rises from 3 of 7 to 7 of 7 exact blind layouts (`SRR16976508` UMI r = 0.9991, Drop-seq `SRR7706277` UMI r = 0.9993, CEL-Seq2 `SRR8606533` UMI r = 0.9796, SORT-seq `SRR7588671` UMI r = 0.9950; mean barcode Jaccard 0.3928 to 0.6825); PacBio MAS-Seq (`SRR33666354`) and ONT 10x cDNA (`SRR14739216`) exit cleanly with code 3; paired 500-run archive pilot A/B (454 paired runs; verified `SRR28026427` is a 10x V(D)J BCR library, not GEX) shows 0 exceptions and 100% negative-control quarantine. Two edge-case behavioral shifts on non-standard runs are noted honestly: plate Smart-seq2 `SRR15905905` (which v0.5.1 mapped as an unbarcoded paired-end library: 1 cell, 16,006 molecules on 10k pairs) now infers a 21-bp pseudo-CB with no UMI and exits 3 as non-RNA (`--allow-unbarcoded` writes that 21-bp pseudo-layout; four other plate Smart-seq2 runs map as unbarcoded in both versions), and `MSK0779` (TSO-heavy) infers `droplet_ok` (conf 0.36) in v0.5.2 where v0.5.1 quarantined it as `tso_concatemer_artifact`.
- **Exonic strand voting & deduplicated pilot (`vernier_capi.cpp`):** Deduplicates pilot sampling by `(cb, umi, canonical_seq)` and votes on spliced/exonic alignments first (`>= 0.80` majority and two-sided Binomial `alpha = 1e-3` over `>= 20` votes), eliminating unstranded fallback on high-intronic 10x libraries (`tenx_multiome_pbmc_3k_gex` and `tenx_pbmc_10k_v31` both call strand 1) while preserving unstranded calling (`0`) on 60–80% partly-stranded and unstranded libraries.
- **Uniform-quality safeguard, TSan-clean `.sra` & FIFO streaming, and speed recovery (`vernier_capi.cpp`, `vernier_core.hpp`):** Detects zero-variance technical-read quality streams single-threaded before parallel mapping on regular files, POSIX FIFOs (0 initial read drop), and `.sra` archives (zero OpenMP data race), emitting a `UserWarning` and `umi_qual_uniform: true` (`Q30 == Q10 == Q3`). Adds an 8-bp RC table, incremental syncmer RC tracking, 0-mismatch `banded_end_extend`, `n_present < 2` bridge early exit, symmetric equivalence-class de-novo cap (`<= 4` tied chains), and exception-safe 2-thread parallel R1/R2 gzip pilot pre-pass — cutting 2M PBMC same-host 3× median mapping time 10.4% (6.43 s to 5.76 s; end-to-end 10.62 s to 12.73 s; single-run gzipped open-pack wall times 173.7–219.6 s vs. 164.9–184.4 s across cloud hosts).
- **Disclosed tradeoffs & open constant count (6 open):** GRCh38 build median wall time 63.18 s to 74.17 s (+10.99 s), index disk 2.958 to 3.148 GB SI (+190 MB; 2.755 to 2.932 GiB), PBMC 2M peak RSS 3.31 to 3.49 GB (+180 MB), Multiome GEX `SRR16976508` peak RSS 3,655.9 to 4,241.0 MB (+585 MB); across 15 alternate Eulerian decoy-shuffle seed pairs on 2M PBMC, v0.5.1 has 0/1,088,884 flips and v0.5.2 has 0 on 14 pairs and 1/1,088,857 (9.18e-7, +1.0) on pair (17175, 309449); simulated ONT 5%/10% splice F1 96.86%/93.04% to 96.52%/92.50% (HiFi 1% rose 97.29% to 99.30%, real ONT spliced reads rose +6,049 to 461,773, real ONT wall 42.66 s to 53.40 s, novel short-read splice F1 rose +2.22 pp to 95.83%); simulated 15-bp overhang recall 100.0% to 99.0% (-1/100 read); strict intergenic Alu false gene capture 16.43% to 21.19% (total intergenic 5.05% to 5.52%, L1 halved 2.34% to 1.33%). Cell caller remains unchanged from v0.5.0–v0.5.1 (scheduled for v0.6.0). Open non-derived constants remaining: 6 (Stage-6b EM contrast, 8-bp 5'-prefix window, pooled repeat cap 256, UMI Phred cutoff 0.35, `unused_self < 0.5`, and `strand >= 0.80`).


- Remaining archive chemistries: blind PacBio MAS-Seq (`SRR33666354`) and ONT 10x cDNA (`SRR14739216`) exit cleanly with code 3; staggered sci-RNA-seq3 (1-bp stagger at bases 23–24) and multi-part PIP-seq (`SRR24482193`) remain unsupported in v0.5.2/v0.6.0.

### v0.5.2 vs. v0.5.1 Verification Summary

| Benchmark | v0.5.1 | v0.5.2 |
|---|---:|---:|
| Frozen open pack blind layouts exact | 3 / 7 | 7 / 7 |
| Frozen open pack mean barcode Jaccard | 0.3928 | 0.6825 |
| CellBench 10x v2 wall time (16t) | 164.9 s | 173.7 s |
| Soneson pancreas E15.5 wall time (16t) | 184.4 s | 219.5 s |
| Multiome GEX `SRR16976508` wall time / UMI r | 145.2 s / — | 176.0 s / 0.9991 |
| FASTA contig-order shuffle pseudobulk r / max diff | 0.8553 / 6.000 | 1.0000 / 0.000 |
| RC cDNA barcode Jaccard | 0.9972 | 1.0000 |
| GRCh38 chr22 mirror differing entries (7,387 reads) | 119 | 0 |
| Full GRCh38 reversed-contig perm diffs (2M PBMC) | 191,787 | 0 |
| GRCh38 build median wall / disk (32t) | 63.18 s / 2.958 GB | 74.17 s / 3.148 GB |
| 2M PBMC map median wall / gene-assigned (32t) | 6.43 s / 1,680,744 | 5.76 s / 1,699,826 |
| Short-read annotated / novel / microexon splice F1 | 97.81% / 93.61% / 98.18% | 98.57% / 95.83% / 99.50% |
| Long-read HiFi 1% / ONT 5% / ONT 10% splice F1 | 97.29% / 96.86% / 93.04% | 99.30% / 96.52% / 92.50% |
| Real ONT direct RNA mapped / spliced (656,225 reads) | 93.17% / 455,724 | 93.19% / 461,773 |
| Decoys / poly-A false positives | 0 / 0 | 0 / 0 |

## 0.5.1 (2026-12-20)

- **Strided 32-block `.sra` probing (`vernier_capi.cpp`):** Samples 32 evenly spaced contiguous blocks across `[0, num_spots)` when `num_spots > max_reads`, resolving coordinate-sorted BAM-derived `.sra` archives (such as 10x Chromium Flex `SRR35596074`) cleanly (`droplet_ok`, `93.8%` exact 16-bp barcode match to Cell Ranger 8.0.0) instead of quarantining on single-locus file prefixes.
- **Untrimmed 150x150 oligo-dT guard, stagger-IQR fix & disjoint-cluster cross-fit (`chemistry.py`):** Detects `>= 12 bp` (`>= 85%` T or A, case-insensitive) oligo-dT tails in untrimmed technical reads (`L >= 60`), requires `IQR >= 1.0` plus bounded right-flank slicing (`[:Lr]`) in `anchor_relative_stagger`, and evaluates disjoint coupled clusters after unbiased cross-fitting by top-`2*anchor_win` `kappa^2` — fixing untrimmed 10x 5' (`ERR13866560` across 50-151 bp, `SRR27956873`), untrimmed 10x 3' (`SRR31352731`), and STRT-seq (`DRR811656`) with zero regressions vs v0.5.0 on Parse Evercode split-pool layouts (44/74 vs 31/74 exact 3-block layouts across 86-150 cycles).
- **Native TSO concatemer status & structured CLI exit code 3 (`chemistry.py`, `_probe.py`, `cli.py`, `__init__.py`):** Exposes `tso_diagnostics` in `vernier probe --json`, classifies unresolved `>= 50%` tandem TSO concatemer libraries (`MSK0779`) as `tso_concatemer_artifact` (exit 3), raises `UnresolvedChemistryError` (subclass of `ValueError`), and exits cleanly with structured JSON and exit code 3 in `vernier map` and `vernier detect-chemistry`.
- **Bit-exact alignment & SAM-on/off parity (`vernier_core.hpp`, `vernier_capi.cpp`):** Adds explicit `lead_soft_clip`/`trail_soft_clip` on `AlignmentResult`, zero-backtrack scoring when SAM output is disabled (`need_cigar = write_sam`, keeping `need_cigar = true` in pilot error-rate calibration), exact prefix-max early-break in `chain_dp_comp_avx2`, dynamic `eff_min_keep` tightening, secondary `annotate_alignment` skipping, and paired C-API deduplication (`max |diff| = 0.0` vs v0.5.0 on full 2M PBMC and between SAM-on and SAM-off).
- **Cell caller unchanged from v0.5.0 (known limitation):** `src/vernier/_native/vernier_quant.hpp` is byte-identical to v0.5.0. On synthetic no-knee noise nulls, the v0.5.x caller still over-calls (`17,477 / 20,000` on 1-10 UMI rising-depth dust; `46,842 / 50,000` on flat Poisson `lambda=6`; `22,135 / 50,000` on flat Poisson `lambda=1.5`); treat the unfiltered barcode-by-gene matrix as authoritative until the rebuilt compositional ambient-profile caller ships in v0.6.0. Open `KEPT_CLIFFS.md` rows remaining: 2.
- **CLI conflict checks & permanent tests (`cli.py`, `tests/test_v051_cases_and_nulls.py`):** Rejects conflicting flag combinations (`--max-reads` with `--spot-range`, `-o` with `--emit-shards`, `--seqspec` with `--layout-from`) and adds permanent regression tests for all 6 real-archive layout/probe/TSO cases, Parse 126-bp hex75, 60-151 bp 10x 5' trims, SAM-on/off parity, empirical pilot error-rate calibration, 6%-error long-read splice fidelity, read-order shuffle invariance, and random decoy null.

## 0.5.0

- **Native in-process `.sra` reading (`libncbi-vdb` via `dlopen`):** `vernier probe input.sra --json`, `vernier map input.sra`, and Python `vernier.probe()` / `vernier.map()` read local `.sra` archives (standard `.sra` and SRA-lite; `vernier probe` supports 1/2/3/4-read layouts, `vernier map` supports 2/3/4-read paired layouts) directly in-process with zero temp FASTQs and zero compile-time or FASTQ-runtime dependency on `libncbi-vdb` (NCBI Public Domain; searches `VERNIER_VDB_LIB`, bundled library directory, `$CONDA_PREFIX/lib`, and system paths). Verified `100%` bit-identical (`max |diff| = 0.0`) to `fasterq-dump --split-files --include-technical` on a 34.76M-spot 1.4 GB 10x library (`115.3 s` / `0 GB` temp disk vs `197.4 s` / `22 GB` temp disk).
- **Spot-range sharding & order-invariant global merge:** Added `--spot-range START:END` (0-based half-open on `.sra`), `num_spots` / `sra_segments` in `vernier probe --json`, `--layout-from <probe.json>`, `--emit-shards <path>` (versioned `.vsh` binary shards carrying index SHA-256, layout JSON, source ID, spot range, and trailer guard), and `vernier merge` / `vernier.merge()`. Verified `max |diff| = 0.0` across 4-way reversed and 16-way shuffled merges on a full 3.95 GB (91.14M-spot) `.sra` archive.
- **Bug fix — automatic barcode detection (`v0.2.0`–`v0.4.5`):** In `v0.2.0` through `v0.4.5`, automatic chemistry detection used a contiguous 8-base cross-fit window (`src/vernier/chemistry.py`, with symmetric contiguous cross-fit added in `v0.4.2`–`v0.4.5`). On some 10x 3' v3 libraries with 28- to 29-base R1 reads (especially high-cell-count runs), this bug started the cell barcode at base 8 and dropped the first 7 bases; on some 34-base R1 dual-block combinatorial runs, the two barcode blocks were inverted. To check whether a past run was affected, inspect `inferred_layout.cb_spans` and `inferred_layout.cb_len` from `vernier probe <input> --json` (0-based half-open; standard 10x 3' v3 is `[[0, 16]]` with `cb_len` 16, whereas an affected run shows a start such as `[7, 16]` or `cb_len` under 16) or check the barcode lengths in `adata.obs_names`, and compare against `v0.5.0`. Any affected run should be re-mapped with `v0.5.0`. Fixed by replacing the contiguous window with disjoint interleaved even/odd cross-fit over binomial-significant (`z > 4.0`) positions.

## 0.4.5

- Added native `vernier probe` CLI subcommand and `vernier.probe()` Python API for fast (~0.3-2.3 s on 10+ GB .fastq.gz), zero-index, single-pass streaming FASTQ preflight triage (supports `.fastq.gz`, `.fastq`, FIFOs, and `stdin` `-`, strict gzip CRC32/ISIZE and 4-line FASTQ validation, swapped-mate detection, dead-cycle-N reporting, fixed-oligo ADT/CRISPR/ATAC routing, optional `--species-index` integration, and deterministic `1t == Nt` JSON output).

## v0.4.4 — 2026-12-18

- Normalized FASTQ sequence bases to uppercase in native `GzFastqReader` (leaving quality strings untouched; #2, @birnayt).
- Stripped only sequence/compression suffixes in `file_stem()` (case-insensitive `.gz`/`.bgz` + `.fastq`/`.fq`/`.fasta`/`.fa`, preserving dotfiles and dotted parent directories). **Compatibility note:** `obs_names` for dotted plate/sample filenames now preserve the full dotted stem (e.g., `plate1.A01_R1` instead of silently collapsing to `plate1`; #3, @birnayt).
- Added edit-1 deduplication and order-invariant tie-breaking for fallback UMIs (`>28 bp` or non-ACGT) via lazy hash lookups, leaving standard `<=28 bp` ACGT chemistries unchanged (#4, @birnayt).
- Skipped unobserved `tot[k] == 0` interior dead-cycle positions in `_trim_umi_span_pcr_dup()` while trimming leading/trailing `'N'` runs unconditionally (#5, @birnayt).

## v0.4.3 (2026-12-17)

- Dual-reference EM-unbiased Bhattacharyya ambient cell-caller refinement (Stage 6b, identical C++20/Python, zero UMI cutoff, zero RNG): eliminates 1D Zipf over-calling on deep high-ambient snRNA nuclear-soup plateaus (`489,498 -> 85,998` droplets across 6 SRA snRNA libraries at `97.8%` author recall, `93.0%–99.9%` per library; `2.25%` of author cells inside the soup UMI band pruned).
- Zero call flips across all `89/89` clean SRA-95 libraries (`96/96` extended), exact `1,228 == 1,228` on `PBMC 2M`, and `300,750 / 300,750` kept across `591` real thinned cell-type stress pairs.

## Release comparison

| Metric | v0.2.0–v0.2.3 | v0.3.0 / v0.3.1 | v0.4.0 | Notes |
|---|---:|---:|---:|---|
| 2M PBMC end-to-end (32 threads) | 20.15 s | 16.48 s | 16.94 s (14.02 s map, 0.87 s quant) | Mapping 14.19 → 14.02 s vs v0.3.1 |
| PBMC peak RAM: 2M / 20M / 500M records | 4.99 GB / OOM | 6.69 / 6.96 / 6.85 GB | **6.54 GB** (2M) | Same 2.96 GB index and 32-shard spill |
| PBMC all-expressed / STAR-expressed r | 0.9579 / 0.9760 | 0.9547 / 0.9715 | **0.9610 / 0.9752** | |
| Cell UMI r / pseudobulk Spearman | 0.9998 / 0.9426 | 0.99984 / 0.9428 | **0.99984 / 0.9513** | +0.85 pp Spearman over v0.3.0 |
| Unspliced intronic false junctions | 4.37% | 2.76% | **0.00%** | `STAR`: 0.0% |
| Short-read splice precision (annotated / novel) | 97.8% / 97.2% | 99.67% / 99.49% | **99.85% / 99.30%** | |
| Short-read splice F1 (annotated / novel / 8 bp overhang) | 85.5% / 68.2% / 88.7% | 83.54% / 58.82% / 59.6% | **88.33% / 75.10% / 81.68%** | `STAR`: 84.09% / 58.67% / 57.0% |
| ONT 4% / 10% junction F1 | 97.7% / 95.54% | 97.95% / 96.07% | **98.39% / 96.30%** | HiFi 0.3%: 96.33% |
| Decoys: poly-A / non-repeat / total | 0 / 0 / 12 | 0 / 0 / 35 | **0 / 0 / 0** (of 5k / 900 / 1,100) | |
| RPL21P16 / RPL9P7 exonic (spliced layer) | 125 / 271 | 1,593 / 889 (482.5 / 189.3, v0.3.1) | **1,414 / 895 (1.4 / 0.0)** | `STARsolo`: 104 / 72 |
| UMI error: inDrop L = 6, N = 1500 / Drop-seq L = 8, N = 8000 | −59.1% / −40.4% | −59.1% / −40.4% | **−1.72% / −0.65%** | 5-seed mean |
| Max splice-layer error | — | 1.53e-5 (v0.3.1) | **1.65e-9** | |

## v0.4.2 (2026-12-17)

- Whitelist 1-edit barcode rescue now requires a unique neighbor (`matches == 1`) instead of taking the first match across native packed, native string, and Python paths (#1, @Ruheng-W).
- Added conditional non-N agreement and squared Cohen's kappa with symmetric cross-fit for blind chemistry detection (fixing dead-cycle-1 N and 28-bp 10x 5' v1 layouts; 76/76 real detections exact).
- Added zero-flag Smart-seq3 / Smart-seq3xpress dual-read-class auto-detection and native C++20 quantification (5'-UMI reads deduplicated in `adata.X`; untagged internal reads in `adata.layers['internal_reads']` and combined in isoform matrix).

## v0.4.1 (2026-12-17)

- 2.9x–3.8x CPU inner-loop speedup (PBMC 2M plain 13.77 s -> 4.76 s / 420,602 pairs/s on 32T, 1.68x faster than STARsolo; PBMC 20M gz 150.52 s -> 48.95 s; real ONT 15k 3.11 s -> 0.82 s) via runtime-dispatched AVX2/FMA/BMI2 kernels with scalar fallback, SWAR overhang/microexon scans, flat `ChainArena`, and 32-shard parallel accumulation. 100% VER4/VER3 index-compatible, 6.60 GB peak RAM.
- Added single-pass paired `.fastq.gz` streaming over POSIX FIFOs/pipes/`-` with zero rewind (262,144-record buffered pilot; explicit error for non-seekable long-read inputs or omitted chemistry on streams).
- 0.00 pp accuracy change across all 30+ ground-truth metrics (equal-score gapped CIGAR ties and exact-score chain ties are not bit-exact vs. v0.4.0 or between AVX2/FMA float DP and scalar double DP).

## v0.4.0 — 2026-12-17

- **Starvation-free seeding:** annotated junction syncmers get their own anchor budget ahead of high-copy (17–128) genomic postings; word-packed k-mer extraction; deterministic tie-breaking by contig name (2,495/2,506 exact locus and 2,504/2,506 exact gene-set matches under a reversed-contig FASTA). No index change.
- **Per-gene splice masks and likelihood weights** inside multi-gene equivalence classes (`PackedRec` stays 32 bytes), keeping strict per-cell EM. False spliced-layer UMIs on PBMC 2M pseudogenes drop from 482.5 / 189.3 / 14.7 / 338.1 (RPL21P16 / RPL9P7 / RPS2P5 / RPS27P4) to 1.4 / 0.0 / 1.0 / 0.0.
- **Per-base Bayesian splice density, strand-aware PWMs, and a linear-extension check:** unspliced false junctions 2.76% → 0.00%; annotated splice F1 83.54% → 88.33% (`STAR` 84.09%); novel splice F1 58.82% → 75.10% (`STAR` 58.67%); 6/8 bp overhang recall 39.76% / 59.60% → 64.47% / 81.68%; ONT 4% F1 97.95% → 98.39%; ONT 10% F1 96.07% → 96.30%; microexon F1 96.73% (novel) and 95.95% (annotated).
- **Kraft-valid MDL null gate:** a sequential mixture of order 1–3 Krichevsky–Trofimov predictors and a period 1–12 tandem-repeat prior. Total decoy false positives 35/1,100 (3.18%) → 0/1,100, including 0/5,000 poly-A on mini and full GRCh38; PBMC 2M gains 5,250 mapped reads (1,918,551 → 1,923,801).
- **Cavity inversion for directional UMI saturation:** 5-seed mean saturation error on inDrop (L = 6) −18.89% → +0.37% (N = 200), −35.57% → −1.41% (N = 500), −59.12% → −1.72% (N = 1,500), −46.67% → +3.56% (N = 500, AT skew); on Drop-seq (L = 8) −16.40% → +0.02% (N = 2,000), −40.38% → −0.65% (N = 8,000), −40.21% → +0.64% (N = 4,000, AT skew).
- PBMC 2M: all-expressed r 0.9610, Spearman 0.9513, 6.54 GB peak RAM, 16.94 s. 27/27 tests pass.

## v0.3.1 — 2026-12-17

- Handles Illumina edge-tile N bursts at the head of untrimmed 151×151 10x 3' v2 FASTQs.
- Trims UMI boundaries by same-molecule PCR-duplicate agreement, so poly-T read-through no longer inflates UMI length and RAM on untrimmed 150×150 NovaSeq 10x 3' v3 libraries.

## v0.3.0 — 2026-12-17

- **Bounded-RAM external spill:** 32 barcode-hash spill shards (default threshold 4M mapped reads; automatic on 50M–2B-read runs). 500M records (300k barcodes, 104M nonzeros) quantify in 128 s at 6.85 GB peak RAM; 20M real PBMC pairs on GRCh38 peak at 6.96 GB. PBMC 2M quantification 3.95 s → 1.15 s. Bit-exact across thread counts and read shuffles.
- **Opt-in isoform matrix** (`vernier map --isoforms <out.h5ad>`) and incremental C++ buffer release.
- **Alignment core:** annotated exon-exon junction syncmers (VER4 memory-mapped index, VER3-compatible); GTF-calibrated bit-scale splice log-odds replacing an overhang mismatch step and a post-hoc junction bonus; CIGAR-counted error model and genome base composition; a single-α (1e-3) exponential-tail null calibration.
- **Splice results:** annotated precision 99.67%, novel precision 99.49%, annotated microexon F1 94.19% → 95.95%, unspliced false junctions 4.37% → 2.76%, ONT 10% junction F1 95.54% → 96.07%. Trade-offs at the time: annotated F1 85.5% → 83.54%, novel F1 68.2% → 58.82%, 8 bp overhang recall 88.7% → 59.6% (annotated and novel F1 recovered in v0.4.0).
- **Cell calling:** a scale-invariant Zipf log-rank knee caller (SRX18945634: 96,553 → 2,709 called with 1,797/1,797 author cells recovered; SRX15182493: 3,535 vs 3,484 author cells; PBMC 2M: 1,228).
- **Assays:** leave-half-out barcode detection for short barcodes (Drop-seq 12+8 bp), barcoded long-read strand calibration, 5' TSO cassettes, and two-way `seqspec` YAML (`--seqspec`, `--export-seqspec`; passes `seqspec check` 0.4.0).

## v0.2.3 — 2026-12-16

- Stricter macOS libc++ source builds, clearer docs on `adata.X` vs exonic layers, and native multi-lane paired-end input (`--r1` / `--r2`).

## v0.2.2 — 2026-12-16

- Compiler-free `py3-none` wheels for Linux x86_64/aarch64 (OpenMP) and macOS arm64/x86_64 (single-threaded), Python 3.10 to 3.14+.
- Noisy or unmappable reads short-circuit early: 6.98M-read mouse Drop-seq (SRR10480062, 16.4% mapped) went from 530.8 s to ~81 s.
- Unbarcoded long reads are protected: cassette inference requires ≥ 35% adapter-to-poly-T yield and IQR ≤ 6 bp, so ONT Smart-seq2 (SRR37405342) gives 0 fake barcodes.
- Ambiguous N bases are treated as a uniform prior; UMIs containing N or with mean Phred error ≥ 0.35 are rejected.

## v0.2.1 — 2026-12-16

- Restored the exact dinucleotide shuffle for bit-exact replay of the archived 2M PBMC matrix.

## v0.2.0 — 2026-12-16

- First release: blind zero-flag chemistry detection, a 39 s / 6.0 GB GRCh38 index build, 20.2 s / 5.0 GB 2M PBMC mapping and quantification, and 4.2× faster real Nanopore alignment than `minimap2`.

## Known limitations in detail

Measured on v0.4.0.

- **Throughput:** 16.94 s on 2M PBMC pairs (14.02 s map + 0.87 s quant, 32 threads): faster than `kallisto|bustools` (22.05 s), within 1.22× of `STARsolo` (13.87 s) at 5.1× lower RAM (6.54 GB vs 33.64 GB). Transcriptome-only `piscem|alevin-fry` is 5.1× faster (3.32 s) when splice junctions, novel exons, and long reads are not needed.
- **Retro-pseudogenes:** strict per-cell EM is kept because pooled-library EM priors lowered PBMC 2M all-expressed-gene r by 2.10–2.53 pp (collapsing read-through loci such as EEF1G). Exonic totals on exact-sequence retro-pseudogenes stay split: RPL21 / RPL21P16 1,875 / 1,414; RPL9 / RPL9P7 414 / 895; RPS2 / RPS2P5 3,799 / 935; RPS27 / RPS27P4 4,324 / 612 (`STARsolo` EM: 3,566 / 104, 2,924 / 72, 4,848 / 50, 5,128 / 41).
- **High-error short UMIs:** under extreme saturation with high per-base error (inDrop L = 6, N = 1,500, eps = 0.01), cavity inversion error rises to +7.32% (vs −58.43% with exact-collision inversion), because uncollapsed error singletons sit near the flat peak of the saturation curve.
- **Unanchored long reads** are counted in `adata.uns["vernier_mapping_stats"]["unanchored_reads"]` rather than given a fake barcode. R1 reads truncated before the UMI, and UMIs with N or mean Phred error ≥ 0.35, are rejected.
- **`seqspec` export:** variable-length stagger chemistries raise `NotImplementedError` in `export_seqspec` (pass `ChemistrySpec` directly).
- **Cell calling:** the Zipf knee caller uses total UMI counts only, so two real populations about 10× apart in depth can be split by the single knee; all unfiltered droplets stay in `adata` for expression-based callers such as Meniscus.
- **GPU:** `VernierGPUAccelerator` accelerates batch open-syncmer lookup on 32-bit (≤ 4.29 Gbp) indexes with bit-exact parity, but is not wired into chaining or alignment. On the 156 Mbp test genome an H100 runs at 0.87× of a 32-core CPU (30.1M vs 34.6M lookups/s).
- **macOS and huge genomes:** macOS wheels are single-threaded (no external `libomp`); Linux wheels and OpenMP source builds are multi-core. 64-bit coordinates support genomes above 4.29 Gbp, while 32-bit posting offsets cap stored postings at 2³² (~30 Gbp).

## Internal constants inventory

<details><summary>Fixed internal constants (v1.0.0 complete inventory)</summary>

VERNIER exposes zero dataset-specific tuning knobs. Substitution scores, base composition, splice PWMs, intron-length densities, transcript position profiles, per-gene allele frequencies, base-quality calibration, strandness, and the shuffle-null location are calibrated from the GTF and the reads. Principal fixed constants in `src/`:

| Subsystem | Fixed constants | Rationale / audit status |
|---|---|---|
| Index layout & streaming projection (`vernier_core.hpp`, `vernier_projection.hpp`, `vernier_replay.hpp`) | k = clamp(⌈log₄ G⌉, 12, 20), s = ⌈k/2⌉, t = ⌊(k − s)/2⌋; `B_CACHE` 16; suffix-sorted high-copy repeat postings above 256 (writes VER6; loads VER5 seamlessly with zero-sidecar reconstruction; query retains up to 256 equally good hits; junction cap 32, L2 cap 48); L2 pair span 8–48 bp (heavy range 17–256); junction syncmers with ≥ 3 distinct bases; 64 kb gene bins; 16 build shards; base-composition clamp [0.02, 0.48]; `ReadSchedule` batch-disjoint `defer_gap = 2 * BATCH` and `< 20 bp` tag-0 exclusion; 64-byte `ReadCache` line | Derived from genome length G and 64-byte cache line; streaming projection cuts peak RSS ~38% without index rebuild |
| Chaining, splicing, and transcript alignment (`vernier_core.hpp`, `vernier_transcript.hpp`) | Chaining penalties (0.12, 0.65, 0.04, 2.0, 0.06, 2.5, 0.8); abs(dd) ≤ 35; `gap_q > 4000`; `max_intron = max(500 kb, 3*p99)`; lookback 128; `ch_window = 0.20 * max_ch_sc`; `max_try` 24; `unused_self < 0.5`; known annotated splice junctions carry zero penalty; de novo splice score `log2_rho_novel (-2.0) + 0.5*PWM + (intron_logp[lb] - lb) - log2(n_shifts)` (17 overhang / 13 microexon shifts; PWM prefilter 14.0; symmetric de-novo cap <= 4 chains); `cleavage_window = 24` bp; transcript-aware aligner with separate 3' poly(A) tail scoring; junction-anchor budget `max(256, 4L)`; L2 budget 128; weight floor 2⁻³⁰; soft-clip 0.35/bp; `mm_window = 0.8 * (match - mismatch)`; band 14–160; 4096 bp DP chunks; X-drop 25; 8-mer bridge (180/70 kb, scores 22/14); overhang ≤ 45 bp; homopolymer 0.75; 80 kb scan (anchored exon ≥ k + 2 or ≥ 3 blocks); microexons 6–26 bp; gene overlap `in_ov <= 10`, `ex_ov >= 15`, ±3 bp | One alignment equation across short and long reads; `cleavage_window = 24` and `mm_window` tracked as audited constants |
| Source filtering, strand & null calibration (`vernier_source.hpp`, `vernier_capi.cpp`) | `ORDINARY = 0.001` base scale and `CONSPECIFIC = 0.005` (~95% ANI boundary) in `vernier_source.hpp`; continuous gene-fraction `cell_private_loci` test across expressed genes (replacing the fixed leave-top-2 ceiling, smooth posterior weight `w = (1 - r)/(1 - r + 4r)` excluding `UINT32_MAX` multi-gene sentinel); order- and strand-invariant min-hash pilot of 1,000 reads (unified across paired, single-end FASTQ, and `.sra`, 250 shuffles); barcoded `one_way` gene-level exon-vs-intron strand calibration (`n_exon_genes > 0`, two-sided `abs(z) >= 3.2905` at α = 10⁻³); single α = 10⁻³ (9.966 bits); Karlin–Altschul bound `log2(G * L)`; MDL mixture `Q_mix = (1/5)(Q_0 + Q_KT1 + Q_KT2 + Q_KT3 + Q_per)` (periods 1..12, KT α = 0.5) | Calibrated to universal ~95% ANI species boundary while retaining 1-4 hypermutated SHM genes and 3%-4% conspecific strains |
| Unified short- & long-read layout (`vernier_layout.hpp`, `vernier_pilot.hpp`, `chemistry.py`, `vernier_linked.hpp`) | `PILOT = 40000`, `MOLECULE = 1600`, `WIDTH = 160`, `ERROR = 0.01`, `LIST = 0.25`; 12 audited open sensitive constants (`HALF = 0.625`, `NEARLY = 0.9`, `KNOWN = 0.8`, `NEAR = 8`, `SEED = 16`, `LOW = 10`, `L1466_edge_half = 0.5`, `L1860_agree_thresh = 0.5`, `L1875_cover_end = 0.25`, `L1983_told_sure = 0.5`, `PILOT_TAG = 30`, `CHEM_TECH_WIN = 70`) | Tracked open sensitivity constants across droplet and split-pool layouts |
| Quantification & cell caller (`vernier_quant.hpp`, `vernier_incidence.hpp`) | 32 spill shards (`VERNIER_SPILL_RECORDS` = 4M, shard format v2 + `SHARD_FLAG_HAS_GENIC_Q8`); pure C++20 CSR molecule-graph incidence (`vernier_incidence.hpp`); exact big-integer `WeightProduct` multi-gene UMI weighting; per-gene union-probability barcode deconvolution `q1(g) = q_dup + (1 - q_dup) * p_r(g)` (`q_dup` in `[0.05, 0.95]`, `p_r` in `[1e-12, 0.999]`, `m_space` floor `16.0`, parent ≥ 10 reads, `20.0`x prior, zero-overlap cap `-4.0`/`-15.0`); strict zero-leakage per-cell EM with `usual[g]` and unnormalized same-locus `PositionModel` confined to pure-tie initialization `(1 + lib_uniq_cells) * usual[g]` (tol 1e-3, max 200 iters); cavity inversion (256-point geometric λ table, `MAX_C` 128, `C_max` ≤ 512); Joint cell-vs-ambient mixture caller (`vernier_cells.hpp`: empirical log-logistic depth priors `STRAY{1,0,0.35}`, `EMPTY{77,0.95,0.8}`, `CELL{8000,0.75,0.53}`, `DEBRIS{1,0,1.1}`, `EMPTIES{53000,0.9,0.4}`, `LARGE{8600,1,0.46}`; prior odds `RARE=ln(100)`, `NO_SOUP=ln(200)`, `HIDDEN=ln(20)`, `ANY=ln(8)`, `ONE=ln(5)`; debris/transition constants `EVEN=1000`, `SLOPE=5`, `FEW=0.05`, `LENT=30`, `UNSEEN=0.25`; library-wide depth cap `MOST=2^24`, `LEAST=2^-18`, dispersion cap `ALIKE=1e7`, fixed-point shifts `COUNT=18`/`LIKE=26`/`UNIT=34`, `error=0.01`, `p_cell>=0.5`) | Deterministic (`0` MC draws, `0` seed flips), eliminates `int32` overflow and transformed-null/DM false positives, and keeps count matrices bit-exact |
| Dominant-clone & split-pool rescue (`vernier_layout.hpp`, `vernier_pilot.hpp`, `quantify.py`) | `W in [6, 24]`, `Lc <= 16`, `top in [HALF, 0.95)`, `>= 8` repeated clusters, `>= 5%` non-top-4 mass, `>= 4` cluster-0 diverse outside cols (`< 0.60`), `< 4` co-occurring linker jumps (`>= 0.90`, `+0.12`), `>= 5` repeated told tuples; `LINK_MIN = 0.15`, `<= 2`-bp `KNOWN (0.80)` gap bridge, multi-part completion `< 8 -> <= 10` bp, detached block `>= 4` bp / `>= 3` agreeing; linked fit `placed >= HALF` + `[0, read_len]` clamp; Python `m_space = max(16.0, m_eff)` | Hardens clonal-cell and low-cardinality split-pool layout recovery |

</details>
