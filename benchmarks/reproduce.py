#!/usr/bin/env python3
"""Public one-command benchmark reproduction script for VERNIER.

Modes:
  --quick   Self-contained verification (< 60 s, no downloads):
            runs negative-control cell-calling checks (depth-gradient Poisson,
            binary 0/1, normalize_total float32, log1p float32, 10x scaled,
            Dirichlet-Multinomial ambient, and structureless N=500/2000/6000),
            invariance checks (row/column shuffle, zero-gene padding), and a
            mini synthetic FASTQ end-to-end VER7 index + map + 1t==4t + .pbx
            round-trip check.
  --all     Downloads public GENCODE references and all 7 public single-cell
            RNA-seq benchmark libraries from official ENA / GENCODE URLs into
            --data-dir, builds compact VER7 indices, runs VERNIER, compares
            against STARsolo when `STAR` is available on PATH (skipping cleanly
            with an install hint when absent), and writes a JSON summary.
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import random
import shutil
import subprocess
import tempfile
import time
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np
from scipy import sparse

PUBLIC_REFERENCES: dict[str, dict[str, str]] = {
    "grch38": {
        "fasta": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/GRCh38.primary_assembly.genome.fa.gz",
        "gtf": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/gencode.v46.primary_assembly.annotation.gtf.gz",
    },
    "grcm39": {
        "fasta": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M36/GRCm39.primary_assembly.genome.fa.gz",
        "gtf": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M36/gencode.vM36.primary_assembly.annotation.gtf.gz",
    },
}

# All 7 public single-cell RNA-seq benchmark runs verified against NCBI GEO & ENA APIs
# (CellBench GSE118767, Bastidas-Ponce Mouse Pancreas GSE132188, and 10x Multiome B cells GSE189141).
PUBLIC_DATASETS: list[dict[str, Any]] = [
    {
        "id": "cb_10xv2_5cl",
        "label": "Human 5-line 10x v2 (GSE118767 / SRR8606521)",
        "genome": "grch38",
        "accession": "SRR8606521",
        "r1_url": "http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR860/001/SRR8606521/SRR8606521_1.fastq.gz",
        "r2_url": "http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR860/001/SRR8606521/SRR8606521_2.fastq.gz",
        "starsolo_args": [
            "--soloType", "CB_UMI_Simple", "--soloCBstart", "1", "--soloCBlen", "16",
            "--soloUMIstart", "17", "--soloUMIlen", "10", "--soloStrand", "Forward",
        ],
    },
    {
        "id": "soneson_pancreas_e155",
        "label": "Mouse pancreas E15.5 10x v2 (GSE132188 / SRR9201794)",
        "genome": "grcm39",
        "accession": "SRR9201794",
        "r1_url": "http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR920/004/SRR9201794/SRR9201794_1.fastq.gz",
        "r2_url": "http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR920/004/SRR9201794/SRR9201794_2.fastq.gz",
        "starsolo_args": [
            "--soloType", "CB_UMI_Simple", "--soloCBstart", "1", "--soloCBlen", "16",
            "--soloUMIstart", "17", "--soloUMIlen", "10", "--soloStrand", "Forward",
        ],
    },
    {
        "id": "soneson_pancreas_e145",
        "label": "Mouse pancreas E14.5 10x v2 (GSE132188 / SRR9201793)",
        "genome": "grcm39",
        "accession": "SRR9201793",
        "r1_url": "http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR920/003/SRR9201793/SRR9201793_1.fastq.gz",
        "r2_url": "http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR920/003/SRR9201793/SRR9201793_2.fastq.gz",
        "starsolo_args": [
            "--soloType", "CB_UMI_Simple", "--soloCBstart", "1", "--soloCBlen", "16",
            "--soloUMIstart", "17", "--soloUMIlen", "10", "--soloStrand", "Forward",
        ],
    },
    {
        "id": "tenx_5p_v2_pbmc",
        "label": "Human B cells, 10x Multiome GEX (GSE189141 / SRR16976508 4-segment SRA)",
        "genome": "grch38",
        "accession": "SRR16976508",
        "sra_url": "https://sra-pub-run-odp.s3.amazonaws.com/sra/SRR16976508/SRR16976508",
        "starsolo_args": [
            "--soloType", "CB_UMI_Simple", "--soloCBstart", "1", "--soloCBlen", "16",
            "--soloUMIstart", "17", "--soloUMIlen", "12", "--soloStrand", "Forward",
        ],
    },
    {
        "id": "cb_celseq2_5cl",
        "label": "Human 5-line CEL-Seq2 (GSE118767 / SRR8606532)",
        "genome": "grch38",
        "accession": "SRR8606532",
        "r1_url": "http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR860/002/SRR8606532/SRR8606532_1.fastq.gz",
        "r2_url": "http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR860/002/SRR8606532/SRR8606532_2.fastq.gz",
        "starsolo_args": [
            "--soloType", "CB_UMI_Simple", "--soloUMIstart", "1", "--soloUMIlen", "6",
            "--soloCBstart", "7", "--soloCBlen", "8", "--soloStrand", "Forward",
        ],
    },
    {
        "id": "cb_sortseq_mix",
        "label": "Human 3-line SORT-seq (GSE118767 / SRR7588671)",
        "genome": "grch38",
        "accession": "SRR7588671",
        "r1_url": "http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR758/001/SRR7588671/SRR7588671_1.fastq.gz",
        "r2_url": "http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR758/001/SRR7588671/SRR7588671_2.fastq.gz",
        "starsolo_args": [
            "--soloType", "CB_UMI_Simple", "--soloUMIstart", "1", "--soloUMIlen", "6",
            "--soloCBstart", "7", "--soloCBlen", "8", "--soloStrand", "Forward",
        ],
    },
    {
        "id": "cb_dropseq_mix",
        "label": "Human 3-line Drop-seq (GSE118767 / SRR7706277)",
        "genome": "grch38",
        "accession": "SRR7706277",
        "r1_url": "http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR770/007/SRR7706277/SRR7706277_1.fastq.gz",
        "r2_url": "http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR770/007/SRR7706277/SRR7706277_2.fastq.gz",
        "starsolo_args": [
            "--soloType", "CB_UMI_Simple", "--soloCBstart", "1", "--soloCBlen", "12",
            "--soloUMIstart", "13", "--soloUMIlen", "8", "--soloStrand", "Forward",
        ],
    },
]


def _download(url: str, dst: Path, retries: int = 4) -> Path:
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.exists() and dst.stat().st_size > 0:
        return dst
    tmp = dst.with_suffix(dst.suffix + ".part")
    print(f"Downloading {url} -> {dst}", flush=True)
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "vernier-reproduce/1.0.2"})
            with urllib.request.urlopen(req, timeout=60) as resp, open(tmp, "wb") as out_f:
                shutil.copyfileobj(resp, out_f, length=1 << 20)
            tmp.replace(dst)
            return dst
        except Exception as exc:
            last_err = exc
            if tmp.exists():
                tmp.unlink()
            if attempt + 1 < retries:
                time.sleep(2 ** attempt)
    raise RuntimeError(f"Failed to download {url} after {retries} attempts: {last_err}")


def _ambient_profile(rng: np.random.Generator, n_genes: int) -> np.ndarray:
    w = np.exp(-np.linspace(0.0, 5.5, n_genes))
    rng.shuffle(w)
    return w / w.sum()


def _make_poisson_matrix(rng: np.random.Generator, depths: np.ndarray, profile: np.ndarray) -> sparse.csr_matrix:
    n_cells, n_genes = len(depths), len(profile)
    rows, cols, vals = [], [], []
    for i, d in enumerate(depths):
        c = rng.multinomial(int(d), profile)
        nz = np.flatnonzero(c)
        if nz.size:
            rows.append(np.full(nz.size, i, dtype=np.int32))
            cols.append(nz.astype(np.int32))
            vals.append(c[nz].astype(np.float32))
    if not rows:
        return sparse.csr_matrix((n_cells, n_genes), dtype=np.float32)
    return sparse.csr_matrix(
        (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
        shape=(n_cells, n_genes),
        dtype=np.float32,
    )


def _call_p(X: sparse.csr_matrix) -> np.ndarray:
    from vernier import call_cells

    _is_cell, p_cell = call_cells(X.tocsr())
    return np.asarray(p_cell, dtype=np.float64)


def run_quick(out_json: Path, n_threads: int) -> dict[str, Any]:
    from vernier import ChemistrySpec, Vernier, read_pbx, write_pbx

    t0 = time.monotonic()
    rng = np.random.default_rng(20260401)
    n_genes = 200
    prof = _ambient_profile(rng, n_genes)

    checks: list[dict[str, Any]] = []

    def record(name: str, ok: bool, detail: str, **extra: Any) -> None:
        checks.append({"name": name, "passed": bool(ok), "detail": detail, **extra})
        status = "PASS" if ok else "FAIL"
        print(f"  [{status}] {name:38s} {detail}", flush=True)

    depths_grad = np.concatenate([
        rng.integers(5, 30, size=1200),
        rng.integers(40, 300, size=300),
    ])
    X_grad = _make_poisson_matrix(rng, depths_grad, prof)
    p_grad = _call_p(X_grad)
    record("null_depth_gradient_poisson", int((p_grad >= 0.5).sum()) == 0, f"false_calls={int((p_grad >= 0.5).sum())}/{len(p_grad)}")

    X_bin = X_grad.copy()
    X_bin.data[:] = 1.0
    p_bin = _call_p(X_bin)
    record("null_binary_01", int((p_bin >= 0.5).sum()) == 0, f"false_calls={int((p_bin >= 0.5).sum())}/{len(p_bin)}")

    row_sums = np.maximum(np.asarray(X_grad.sum(axis=1)).ravel(), 1.0)
    X_norm = sparse.diags(1e4 / row_sums) @ X_grad
    X_norm = X_norm.astype(np.float32).tocsr()
    p_norm = _call_p(X_norm)
    record("null_norm1e4_float32", int((p_norm >= 0.5).sum()) == 0, f"false_calls={int((p_norm >= 0.5).sum())}/{len(p_norm)}")

    X_log = X_norm.copy()
    X_log.data = np.log1p(X_log.data).astype(np.float32)
    p_log = _call_p(X_log)
    record("null_log1p_float32", int((p_log >= 0.5).sum()) == 0, f"false_calls={int((p_log >= 0.5).sum())}/{len(p_log)}")

    X_10x = (X_grad * 10.0).astype(np.float32).tocsr()
    p_10x = _call_p(X_10x)
    record("null_scaled_10x", int((p_10x >= 0.5).sum()) == 0, f"false_calls={int((p_10x >= 0.5).sum())}/{len(p_10x)}")

    dm_rows, dm_cols, dm_vals = [], [], []
    alpha = np.maximum(prof * 200.0, 1e-4)
    for i, d in enumerate(depths_grad):
        q = rng.dirichlet(alpha)
        c = rng.multinomial(int(d), q)
        nz = np.flatnonzero(c)
        if nz.size:
            dm_rows.append(np.full(nz.size, i, dtype=np.int32))
            dm_cols.append(nz.astype(np.int32))
            dm_vals.append(c[nz].astype(np.float32))
    X_dm = sparse.csr_matrix(
        (np.concatenate(dm_vals), (np.concatenate(dm_rows), np.concatenate(dm_cols))),
        shape=(len(depths_grad), n_genes),
        dtype=np.float32,
    )
    p_dm = _call_p(X_dm)
    record("null_dirichlet_multinomial_200", int((p_dm >= 0.5).sum()) == 0, f"false_calls={int((p_dm >= 0.5).sum())}/{len(p_dm)}")

    for n_sz in (500, 2000, 6000):
        X_st = _make_poisson_matrix(rng, rng.integers(10, 40, size=n_sz), prof)
        p_st = _call_p(X_st)
        record(f"null_structureless_N{n_sz}", int((p_st >= 0.5).sum()) == 0, f"false_calls={int((p_st >= 0.5).sum())}/{n_sz}")

    cell_prof = _ambient_profile(rng, n_genes)
    X_mix = sparse.vstack([
        _make_poisson_matrix(rng, rng.integers(600, 1800, size=180), cell_prof),
        _make_poisson_matrix(rng, rng.integers(8, 35, size=1200), prof),
    ]).tocsr()
    p_ref = _call_p(X_mix)
    rperm = rng.permutation(X_mix.shape[0])
    cperm = rng.permutation(X_mix.shape[1])
    p_shuf = _call_p(X_mix[rperm][:, cperm].tocsr())
    inv_r = np.argsort(rperm)
    shuf_diff = float(np.max(np.abs(p_ref - p_shuf[inv_r])))
    record("invariance_row_col_shuffle", shuf_diff < 1e-6, f"max|dp|={shuf_diff:.2e} called={int((p_ref >= 0.5).sum())}")

    X_pad = sparse.hstack([X_mix, sparse.csr_matrix((X_mix.shape[0], 100), dtype=np.float32)]).tocsr()
    p_pad = _call_p(X_pad)
    pad_diff = float(np.max(np.abs(p_ref - p_pad)))
    record("invariance_zero_gene_padding", pad_diff < 1e-6, f"max|dp|={pad_diff:.2e}")

    py_rng = random.Random(2026)
    rseq = lambda n: "".join(py_rng.choices("ACGT", k=n))
    with tempfile.TemporaryDirectory() as td_str:
        td = Path(td_str)
        chrom = rseq(300)
        gtf_lines = []
        exons = []
        for gi in range(6):
            e1s = len(chrom) + 1; e1 = rseq(180); chrom += e1; e1e = len(chrom)
            chrom += "GT" + rseq(120) + "AG"
            e2s = len(chrom) + 1; e2 = rseq(180); chrom += e2; e2e = len(chrom)
            chrom += rseq(250)
            gid = f"G{gi+1}"
            gtf_lines.append(f'chr1\tsrc\texon\t{e1s}\t{e1e}\t.\t+\t.\tgene_id "{gid}"; transcript_id "T{gi+1}"; gene_name "GENE{gi+1}";\n')
            gtf_lines.append(f'chr1\tsrc\texon\t{e2s}\t{e2e}\t.\t+\t.\tgene_id "{gid}"; transcript_id "T{gi+1}"; gene_name "GENE{gi+1}";\n')
            exons.append(e1 + e2)
        fa, gtf, vidx = td / "mini.fa", td / "mini.gtf", td / "mini.vidx"
        fa.write_text(f">chr1\n{chrom}\n")
        gtf.write_text("".join(gtf_lines))
        r1, r2 = td / "R1.fq.gz", td / "R2.fq.gz"
        cbs = [rseq(16) for _ in range(30)]
        with gzip.open(r1, "wt") as f1, gzip.open(r2, "wt") as f2:
            for ri in range(1500):
                cb = cbs[ri % len(cbs)]
                umi = rseq(12)
                tx = exons[ri % len(exons)]
                cdna = tx[120:210]
                f1.write(f"@r{ri}\n{cb}{umi}\n+\n{'I'*28}\n")
                f2.write(f"@r{ri}\n{cdna}\n+\n{'I'*len(cdna)}\n")
        v1 = Vernier.from_reference(str(fa), str(gtf), n_threads=1)
        v1.index.save(str(vidx))
        magic = vidx.read_bytes()[:4].decode("ascii", errors="replace")
        chem = ChemistrySpec(mode="paired", cb_stream=0, cb_spans=((0, 16),), umi_span=(16, 28), strand="forward")
        ad1 = Vernier.load_index(str(vidx), n_threads=1).map_and_quantify([str(r1), str(r2)], chemistry=chem)
        pbx_p = td / "out.pbx"
        ad4 = Vernier.load_index(str(vidx), n_threads=max(1, min(4, n_threads))).map_and_quantify(
            [str(r1), str(r2)], chemistry=chem
        )
        write_pbx(ad4, str(pbx_p))
        m_diff = float(np.max(np.abs(ad1.X.toarray() - ad4.X.toarray())))
        record(
            "end_to_end_ver7_1t_vs_4t",
            magic in ("6REV", "7REV") and m_diff == 0.0 and float(ad1.X.sum()) > 1000.0,
            f"magic={magic} total_umi={float(ad1.X.sum()):.0f} max|dX|={m_diff:.1f}",
        )
        ad_pbx = read_pbx(str(pbx_p))
        pbx_diff = float(np.max(np.abs(ad4.X.toarray() - ad_pbx["X"].toarray())))
        record("pbx_roundtrip_bit_exact", pbx_diff == 0.0, f"max|dX|={pbx_diff:.1f}")

    elapsed = round(time.monotonic() - t0, 2)
    n_pass = sum(1 for c in checks if c["passed"])
    summary = {
        "mode": "quick",
        "elapsed_sec": elapsed,
        "passed": n_pass,
        "total": len(checks),
        "all_passed": n_pass == len(checks),
        "checks": checks,
    }
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(summary, indent=2) + "\n")
    print(f"\nQuick suite: {n_pass}/{len(checks)} PASS in {elapsed:.2f}s -> {out_json}", flush=True)
    if n_pass != len(checks):
        raise SystemExit(1)
    return summary


def run_all(data_dir: Path, out_json: Path, n_threads: int) -> dict[str, Any]:
    from vernier import Vernier

    quick_res = run_quick(out_json.with_name(out_json.stem + "_quick.json"), n_threads)
    data_dir.mkdir(parents=True, exist_ok=True)
    ref_dir = data_dir / "references"
    fq_dir = data_dir / "fastqs"
    res_dir = data_dir / "results"
    res_dir.mkdir(parents=True, exist_ok=True)

    star_bin = shutil.which("STAR")
    if star_bin:
        print(f"Found STAR on PATH: {star_bin} (will run matched STARsolo comparisons).", flush=True)
    else:
        print(
            "Note: STAR not found on PATH; skipping STARsolo baseline. "
            "Install STAR 2.7.11b (e.g. `conda install -c bioconda star=2.7.11b`) to run side-by-side.",
            flush=True,
        )

    vidx_map: dict[str, Path] = {}
    star_idx_map: dict[str, Path] = {}
    for gname, urls in PUBLIC_REFERENCES.items():
        fa_gz = _download(urls["fasta"], ref_dir / f"{gname}.fa.gz")
        gtf_gz = _download(urls["gtf"], ref_dir / f"{gname}.gtf.gz")
        vidx = ref_dir / f"{gname}.vidx"
        if not vidx.exists():
            t0 = time.monotonic()
            v = Vernier.from_reference(str(fa_gz), str(gtf_gz), n_threads=n_threads)
            v.index.save(str(vidx))
            print(f"Built {vidx} ({vidx.stat().st_size / 1048576:.1f} MiB) in {time.monotonic() - t0:.1f}s", flush=True)
        vidx_map[gname] = vidx
        if star_bin:
            s_dir = ref_dir / f"star_{gname}"
            if not (s_dir / "SA").exists():
                s_dir.mkdir(parents=True, exist_ok=True)
                fa_raw = ref_dir / f"{gname}.fa"
                gtf_raw = ref_dir / f"{gname}.gtf"
                if not fa_raw.exists():
                    with gzip.open(fa_gz, "rb") as src, open(fa_raw, "wb") as dst:
                        shutil.copyfileobj(src, dst)
                if not gtf_raw.exists():
                    with gzip.open(gtf_gz, "rb") as src, open(gtf_raw, "wb") as dst:
                        shutil.copyfileobj(src, dst)
                subprocess.run([
                    star_bin, "--runMode", "genomeGenerate", "--runThreadN", str(n_threads),
                    "--genomeDir", str(s_dir), "--genomeFastaFiles", str(fa_raw),
                    "--sjdbGTFfile", str(gtf_raw),
                ], check=True)
            star_idx_map[gname] = s_dir

    rows: list[dict[str, Any]] = []
    for ds in PUBLIC_DATASETS:
        sra_file: Path | None = None
        r1: Path | None = None
        r2: Path | None = None
        if "sra_url" in ds:
            sra_file = _download(ds["sra_url"], fq_dir / f"{ds['accession']}.sra")
            inputs = [str(sra_file)]
        else:
            r1 = _download(ds["r1_url"], fq_dir / f"{ds['id']}_R1.fastq.gz")
            r2 = _download(ds["r2_url"], fq_dir / f"{ds['id']}_R2.fastq.gz")
            inputs = [str(r1), str(r2)]
        t0 = time.monotonic()
        v = Vernier.load_index(str(vidx_map[ds["genome"]]), n_threads=n_threads)
        ad = v.map_and_quantify(inputs)
        dt = round(time.monotonic() - t0, 2)
        h5 = res_dir / f"{ds['id']}.h5ad"
        ad.write_h5ad(str(h5))
        n_called = int((ad.obs["p_cell"] >= 0.5).sum()) if "p_cell" in ad.obs else int(ad.n_obs)
        row: dict[str, Any] = {
            "id": ds["id"],
            "accession": ds["accession"],
            "n_obs": int(ad.n_obs),
            "n_called": n_called,
            "total_umis": round(float(ad.X.sum()), 1),
            "vernier_wall_sec": dt,
        }
        if star_bin:
            star_r1, star_r2, read_cmd = r1, r2, ["zcat"]
            if sra_file is not None:
                fqd = shutil.which("fasterq-dump")
                if fqd:
                    fq_out = fq_dir / ds["accession"]
                    fq_out.mkdir(parents=True, exist_ok=True)
                    subprocess.run([fqd, "--split-files", "--include-technical", "-e", str(n_threads), "-O", str(fq_out), str(sra_file)], check=True)
                    star_r1, star_r2, read_cmd = fq_out / f"{ds['accession']}_3.fastq", fq_out / f"{ds['accession']}_4.fastq", []
                else:
                    row["starsolo_skipped"] = "fasterq-dump not on PATH to unpack 4-segment .sra"
            if star_r1 is not None and star_r2 is not None:
                star_out = res_dir / f"star_{ds['id']}/"
                star_out.mkdir(parents=True, exist_ok=True)
                ts0 = time.monotonic()
                subprocess.run([
                    star_bin, "--runThreadN", str(n_threads),
                    "--genomeDir", str(star_idx_map[ds["genome"]]),
                    "--readFilesIn", str(star_r2), str(star_r1),
                    *(["--readFilesCommand", *read_cmd] if read_cmd else []),
                    "--soloCBwhitelist", "None", "--soloFeatures", "Gene",
                    "--soloBarcodeReadLength", "0",
                    "--outSAMtype", "None", "--outFileNamePrefix", str(star_out),
                    *ds["starsolo_args"],
                ], check=True)
                row["starsolo_wall_sec"] = round(time.monotonic() - ts0, 2)
        rows.append(row)
        print(f"  {ds['id']:24s} ({ds['accession']}) called={n_called:6d} umis={row['total_umis']:12.1f} vernier={dt:.1f}s", flush=True)

    summary = {"mode": "all", "n_threads": n_threads, "star_available": bool(star_bin), "quick": quick_res, "datasets": rows}
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(summary, indent=2) + "\n")
    print(f"\nFull public reproduction finished -> {out_json}", flush=True)
    return summary


def main() -> None:
    ap = argparse.ArgumentParser(description="Reproduce VERNIER public benchmarks and negative controls.")
    grp = ap.add_mutually_exclusive_group(required=True)
    grp.add_argument("--quick", action="store_true", help="Run self-contained negative controls, invariance, and mini FASTQ checks (< 60 s).")
    grp.add_argument("--all", action="store_true", help="Download public ENA/GENCODE datasets and run the full benchmark suite.")
    ap.add_argument("--data-dir", type=Path, default=Path("./data"), help="Directory for downloaded public references/FASTQs (--all mode).")
    ap.add_argument("--out", type=Path, default=Path("./vernier_reproduce_summary.json"), help="Output JSON summary path.")
    ap.add_argument("-t", "--threads", type=int, default=min(16, os.cpu_count() or 4), help="Number of CPU threads.")
    args = ap.parse_args()

    if args.quick:
        run_quick(args.out, args.threads)
    else:
        run_all(args.data_dir, args.out, args.threads)


if __name__ == "__main__":
    main()
