"""Regression tests: introns, splice sites, repeats and paralogs without fixed caps; barcodes that are no cells.

  1. No-GTF 25 kb spliced intron read recovered (eliminates 1,024 bp no-GTF wall).
  2. Giant 2.2 Mb (DMD-scale) spliced intron recovered with GTF (eliminates 500 kb component wall).
  3. Unannotated GC-AG and U12 AT-AC 12 bp-overhang spliced reads recovered with exact RC symmetry & 0 FPs on 10,000 random reads.
  4. 32-copy paralog family (17 decoy copies with 1-SNP mismatch + 16 perfect copies): all 16/16 perfect copies recovered (eliminates max_chains=16 truncation).
  5. 10-copy identical paralog family with novel unannotated 12 bp-overhang splice junction: template collapse rescues all 10/10 copies (eliminates >=5-copy rescue_floor suppression).
  6. 300-copy repeat with unique distinguishing sequence past 256 bp: dynamic full-read suffix bisection rescues the unique locus (eliminates MAX_COPIES=256 drop).
"""
from __future__ import annotations

import gzip
import random
from pathlib import Path

import numpy as np

from vernier import ChemistrySpec, Vernier, probe


def _rc(s: str) -> str:
    return s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def _rseq(rng: random.Random, n: int) -> str:
    return "".join(rng.choices("ACGT", k=n))


def _write_paired(r1: Path, r2: Path, reads: list[tuple[str, str, str]]) -> None:
    with gzip.open(r1, "wt") as f1, gzip.open(r2, "wt") as f2:
        for idx, (cb, umi, cdna) in enumerate(reads):
            q1 = ("GHIJ" * ((len(cb) + len(umi)) // 4 + 1))[: len(cb) + len(umi)]
            q2 = ("GHIJ" * (len(cdna) // 4 + 1))[: len(cdna)]
            f1.write(f"@r{idx}\n{cb}{umi}\n+\n{q1}\n")
            f2.write(f"@r{idx}\n{cdna}\n+\n{q2}\n")


def test_v102_no_gtf_25kb_intron_recovered(tmp_path: Path) -> None:
    """When GTF has no introns (p99_intron == 0), a 25 kb spliced intron must still chain & align cleanly."""
    rng = random.Random(10201)
    flank1 = _rseq(rng, 2000)
    ex1 = _rseq(rng, 100)
    intron = "GT" + _rseq(rng, 24996) + "AG"
    ex2 = _rseq(rng, 100)
    flank2 = _rseq(rng, 2000)
    chrom = flank1 + ex1 + intron + ex2 + flank2
    fa, gtf = tmp_path / "no_intron.fa", tmp_path / "single_exon_only.gtf"
    fa.write_text(f">chr1\n{chrom}\n")
    gtf.write_text(
        f'chr1\tsrc\texon\t{len(flank1) + 1}\t{len(flank1) + len(ex1) + len(intron) + len(ex2)}\t.\t+\t.\t'
        'gene_id "G_NOINT"; transcript_id "T_NOINT"; gene_name "NOINT";\n'
    )
    v = Vernier.from_reference(str(fa), str(gtf), n_threads=2)
    spliced_read = ex1[50:] + ex2[:50]
    r1, r2, sam_p = tmp_path / "R1.fq.gz", tmp_path / "R2.fq.gz", tmp_path / "out.sam"
    cb = _rseq(rng, 16)
    _write_paired(r1, r2, [(cb, _rseq(rng, 12), spliced_read) for _ in range(40)])
    chem = ChemistrySpec(mode="paired", cb_stream=0, cb_spans=((0, 16),), umi_span=(16, 28), strand="forward")
    ad = v.map_and_quantify([str(r1), str(r2)], chemistry=chem, out_sam=str(sam_p))
    assert float(ad.X.sum()) >= 35.0
    cigars = [l.split("\t")[5] for l in sam_p.read_text().splitlines() if not l.startswith("@")]
    assert any("25000N" in c for c in cigars), f"Expected 25000N splice CIGAR, got {cigars[:5]}"


def test_v102_giant_2_2mb_dmd_intron_recovered(tmp_path: Path) -> None:
    """Giant 2.2 Mb (DMD-scale) intron must chain and align cleanly without hitting a 500 kb component wall."""
    rng = random.Random(10202)
    flank1 = _rseq(rng, 5000)
    ex1 = _rseq(rng, 120)
    chunk = _rseq(rng, 11000)
    intron_mid = "".join(chunk[(i * 97) % 1000 :] + chunk[: (i * 97) % 1000] for i in range(200))[: 2_200_000 - 4]
    intron = "GT" + intron_mid + "AG"
    ex2 = _rseq(rng, 120)
    spacer = _rseq(rng, 2000)
    se1 = _rseq(rng, 150)
    sint = "GT" + _rseq(rng, 996) + "AG"
    se2 = _rseq(rng, 150)
    flank2 = _rseq(rng, 2000)
    chrom = flank1 + ex1 + intron + ex2 + spacer + se1 + sint + se2 + flank2

    e1_s, e1_e = len(flank1) + 1, len(flank1) + len(ex1)
    e2_s, e2_e = e1_e + len(intron) + 1, e1_e + len(intron) + len(ex2)
    se1_s, se1_e = e2_e + len(spacer) + 1, e2_e + len(spacer) + len(se1)
    se2_s, se2_e = se1_e + len(sint) + 1, se1_e + len(sint) + len(se2)

    fa, gtf = tmp_path / "dmd.fa", tmp_path / "dmd.gtf"
    fa.write_text(f">chrX\n{chrom}\n")
    gtf.write_text(
        f'chrX\tsrc\texon\t{se1_s}\t{se1_e}\t.\t+\t.\tgene_id "G_SMALL"; transcript_id "T_SMALL"; gene_name "SMALL";\n'
        f'chrX\tsrc\texon\t{se2_s}\t{se2_e}\t.\t+\t.\tgene_id "G_SMALL"; transcript_id "T_SMALL"; gene_name "SMALL";\n'
        f'chrX\tsrc\texon\t{e1_s}\t{e1_e}\t.\t+\t.\tgene_id "DMD_EX1"; transcript_id "T_DMD1"; gene_name "DMD1";\n'
        f'chrX\tsrc\texon\t{e2_s}\t{e2_e}\t.\t+\t.\tgene_id "DMD_EX2"; transcript_id "T_DMD2"; gene_name "DMD2";\n'
    )
    v = Vernier.from_reference(str(fa), str(gtf), n_threads=2)
    spliced_2m = ex1[60:] + ex2[:60]
    r1, r2, sam_p = tmp_path / "R1.fq.gz", tmp_path / "R2.fq.gz", tmp_path / "dmd.sam"
    cb = _rseq(rng, 16)
    _write_paired(r1, r2, [(cb, _rseq(rng, 12), spliced_2m) for _ in range(40)])
    chem = ChemistrySpec(mode="paired", cb_stream=0, cb_spans=((0, 16),), umi_span=(16, 28), strand="forward")
    v.map_and_quantify([str(r1), str(r2)], chemistry=chem, out_sam=str(sam_p))
    cigars = [l.split("\t")[5] for l in sam_p.read_text().splitlines() if not l.startswith("@")]
    assert any("2200000N" in c for c in cigars), f"Expected 2200000N giant-intron splice CIGAR, got {cigars[:5]}"


def test_v102_gcag_and_u12_atac_splice_rc_symmetric_and_zero_random_fp(tmp_path: Path) -> None:
    """Unannotated GC-AG and U12 AT-AC 12 bp-overhang introns must be recovered with exact RC symmetry & 0 FPs on 10k random reads."""
    rng = random.Random(10203)
    chrom = _rseq(rng, 1500)
    gtf_lines = []
    for i in range(15):
        e1_s = len(chrom) + 1; chrom += _rseq(rng, 180); e1_e = len(chrom)
        chrom += "GTAAGT" + _rseq(rng, 280) + "TTTTTTTTTTCCAG"
        e2_s = len(chrom) + 1; chrom += _rseq(rng, 180); e2_e = len(chrom)
        chrom += _rseq(rng, 300)
        gtf_lines.append(f'chr1\tsrc\texon\t{e1_s}\t{e1_e}\t.\t+\t.\tgene_id "STD{i}"; transcript_id "TSTD{i}"; gene_name "STD{i}";\n')
        gtf_lines.append(f'chr1\tsrc\texon\t{e2_s}\t{e2_e}\t.\t+\t.\tgene_id "STD{i}"; transcript_id "TSTD{i}"; gene_name "STD{i}";\n')

    gc_e1_s = len(chrom) + 1; gc_e1 = _rseq(rng, 150); chrom += gc_e1
    chrom += "GCAAGT" + _rseq(rng, 1980) + "TTTTTTTTTTCCAG"
    gc_e2 = _rseq(rng, 150); chrom += gc_e2; gc_e2_e = len(chrom)
    gtf_lines.append(f'chr1\tsrc\texon\t{gc_e1_s}\t{gc_e2_e}\t.\t+\t.\tgene_id "G_GCAG"; transcript_id "T_GCAG"; gene_name "GCAG";\n')
    chrom += _rseq(rng, 500)

    at_e1_s = len(chrom) + 1; at_e1 = _rseq(rng, 150); chrom += at_e1
    chrom += "ATAAGT" + _rseq(rng, 1980) + "TTTTTTTTTTCCAC"
    at_e2 = _rseq(rng, 150); chrom += at_e2; at_e2_e = len(chrom)
    gtf_lines.append(f'chr1\tsrc\texon\t{at_e1_s}\t{at_e2_e}\t.\t+\t.\tgene_id "G_ATAC"; transcript_id "T_ATAC"; gene_name "ATAC";\n')
    chrom += _rseq(rng, 1500)

    fa, gtf = tmp_path / "nc.fa", tmp_path / "nc.gtf"
    fa.write_text(f">chr1\n{chrom}\n")
    gtf.write_text("".join(gtf_lines))
    v = Vernier.from_reference(str(fa), str(gtf), n_threads=2)

    # 12 bp exon-2 overhang: strictly requires de-novo overhang splice scan (cannot hit k=23 syncmer or 16 bp terminal rescue!)
    cb = _rseq(rng, 16)
    gc_read = gc_e1[-88:] + gc_e2[:12]
    at_read = at_e1[-88:] + at_e2[:12]
    fwd_reads = [(cb, _rseq(rng, 12), gc_read) for _ in range(30)] + [(cb, _rseq(rng, 12), at_read) for _ in range(30)]
    rc_reads = [(cb, u, _rc(s)) for cb, u, s in fwd_reads]

    r1f, r2f, sam_f = tmp_path / "f1.fq.gz", tmp_path / "f2.fq.gz", tmp_path / "f.sam"
    r1r, r2r, sam_r = tmp_path / "r1.fq.gz", tmp_path / "r2.fq.gz", tmp_path / "r.sam"
    _write_paired(r1f, r2f, fwd_reads)
    _write_paired(r1r, r2r, rc_reads)
    chem_u = ChemistrySpec(mode="paired", cb_stream=0, cb_spans=((0, 16),), umi_span=(16, 28), strand="unstranded")
    ad_f = v.map_and_quantify([str(r1f), str(r2f)], chemistry=chem_u, out_sam=str(sam_f))
    ad_r = v.map_and_quantify([str(r1r), str(r2r)], chemistry=chem_u, out_sam=str(sam_r))

    assert float(np.max(np.abs(ad_f.X.toarray() - ad_r.X.toarray()))) == 0.0
    cig_f = [l.split("\t")[5] for l in sam_f.read_text().splitlines() if not l.startswith("@")]
    cig_r = [l.split("\t")[5] for l in sam_r.read_text().splitlines() if not l.startswith("@")]
    assert sum("2000N" in c for c in cig_f) >= 55, f"GC-AG/AT-AC 12bp-oh fwd spliced count too low: {cig_f[:6]}"
    assert sum("2000N" in c for c in cig_r) >= 55, f"GC-AG/AT-AC 12bp-oh rc spliced count too low: {cig_r[:6]}"

    rnd_reads = [(_rseq(rng, 16), _rseq(rng, 12), _rseq(rng, 100)) for _ in range(10000)]
    r1n, r2n, sam_n = tmp_path / "n1.fq.gz", tmp_path / "n2.fq.gz", tmp_path / "n.sam"
    _write_paired(r1n, r2n, rnd_reads)
    ad_n = v.map_and_quantify([str(r1n), str(r2n)], chemistry=chem_u, out_sam=str(sam_n))
    n_spliced_fp = sum("N" in l.split("\t")[5] for l in sam_n.read_text().splitlines() if not l.startswith("@"))
    assert n_spliced_fp == 0 and float(ad_n.X.sum()) == 0.0


def test_v102_32_copy_paralog_family_no_16_chain_drop(tmp_path: Path) -> None:
    """In a 34-copy paralog family (18 pseudogene copies on chrP sharing a 90 bp prefix + 10 bp mismatch tail vs 16
    true unannotated spliced paralogs on chrT with 80 bp exon1 + 20 bp exon2 exact match), max_chains=16 truncates
    after the 18 higher-chaining-score pseudogenes and drops all 16 true paralogs on v1.0.1; v1.0.2 recovers all 16/16."""
    rng = random.Random(10204)
    ex1 = _rseq(rng, 80)
    ex2 = _rseq(rng, 100)
    intron = "GTAAGT" + _rseq(rng, 1980) + "TTTTTTTTTTCCAG"
    pseudo_tail = ex2[:10] + _rseq(rng, 30)
    flank = _rseq(rng, 80)
    chr_p = _rseq(rng, 500)
    chr_t = _rseq(rng, 500)
    gtf_lines = []
    for i in range(18):
        chr_p += flank
        s = len(chr_p) + 1
        chr_p += ex1 + pseudo_tail
        e = len(chr_p)
        chr_p += flank + _rseq(rng, 800)
        gtf_lines.append(f'chrP\tsrc\texon\t{s}\t{e}\t.\t+\t.\tgene_id "PSEUDO_{i:02d}"; transcript_id "TPS_{i:02d}"; gene_name "PSEUDO_{i:02d}";\n')
    for i in range(16):
        chr_t += flank
        s = len(chr_t) + 1
        chr_t += ex1 + intron + ex2
        e = len(chr_t)
        chr_t += flank + _rseq(rng, 800)
        gtf_lines.append(f'chrT\tsrc\texon\t{s}\t{e}\t.\t+\t.\tgene_id "TRUE_{i:02d}"; transcript_id "TTR_{i:02d}"; gene_name "TRUE_{i:02d}";\n')

    fa, gtf = tmp_path / "par34.fa", tmp_path / "par34.gtf"
    fa.write_text(f">chrP\n{chr_p}\n>chrT\n{chr_t}\n")
    gtf.write_text("".join(gtf_lines))
    v = Vernier.from_reference(str(fa), str(gtf), n_threads=2)
    cb = _rseq(rng, 16)
    read_100 = ex1 + ex2[:20]
    r1, r2 = tmp_path / "R1.fq.gz", tmp_path / "R2.fq.gz"
    _write_paired(r1, r2, [(cb, _rseq(rng, 12), read_100) for _ in range(64)])
    chem = ChemistrySpec(mode="paired", cb_stream=0, cb_spans=((0, 16),), umi_span=(16, 28), strand="forward")
    ad = v.map_and_quantify([str(r1), str(r2)], chemistry=chem)
    true_mask = [str(g).startswith("TRUE_") for g in ad.var_names]
    true_counts = np.asarray(ad.X[:, true_mask].sum(axis=0)).ravel()
    assert int((true_counts > 0.5).sum()) == 16, f"Expected all 16/16 TRUE spliced paralogs recovered past 18 pseudogenes, got {true_counts}"


def test_v102_10_copy_paralog_novel_splice_rescue_all_10(tmp_path: Path) -> None:
    """In a 10-copy identical paralog family with a novel unannotated 12 bp-overhang splice junction, template collapse
    must rescue all 10/10 copies (eliminating >=5-copy rescue_floor suppression)."""
    rng = random.Random(10205)
    ex1 = _rseq(rng, 120)
    intron = "GTAAGT" + _rseq(rng, 1980) + "TTTTTTTTTTCCAG"
    ex2 = _rseq(rng, 120)
    flank = _rseq(rng, 80)
    chrom = _rseq(rng, 1000)
    gtf_lines = []
    for i in range(10):
        e1_s = len(chrom) + 1; chrom += _rseq(rng, 160); e1_e = len(chrom)
        chrom += "GTAAGT" + _rseq(rng, 250) + "TTTTTTTTTTCCAG"
        e2_s = len(chrom) + 1; chrom += _rseq(rng, 160); e2_e = len(chrom)
        chrom += _rseq(rng, 300)
        gtf_lines.append(f'chr1\tsrc\texon\t{e1_s}\t{e1_e}\t.\t+\t.\tgene_id "TR{i}"; transcript_id "TTR{i}"; gene_name "TR{i}";\n')
        gtf_lines.append(f'chr1\tsrc\texon\t{e2_s}\t{e2_e}\t.\t+\t.\tgene_id "TR{i}"; transcript_id "TTR{i}"; gene_name "TR{i}";\n')
    for i in range(10):
        chrom += flank
        s = len(chrom) + 1
        chrom += ex1 + intron + ex2
        e = len(chrom)
        chrom += flank + _rseq(rng, 1000)
        gtf_lines.append(f'chr1\tsrc\texon\t{s}\t{e}\t.\t+\t.\tgene_id "PAR_{i:02d}"; transcript_id "TP_{i:02d}"; gene_name "PAR_{i:02d}";\n')
    fa, gtf = tmp_path / "par10.fa", tmp_path / "par10.gtf"
    fa.write_text(f">chr1\n{chrom}\n")
    gtf.write_text("".join(gtf_lines))

    v = Vernier.from_reference(str(fa), str(gtf), n_threads=2)
    cb = _rseq(rng, 16)
    # 88 bp exon1 + 12 bp exon2 overhang: strictly requires de-novo overhang scan on all 10 tied paralogs!
    spliced_oh = ex1[-88:] + ex2[:12]
    r1, r2, sam_p = tmp_path / "R1.fq.gz", tmp_path / "R2.fq.gz", tmp_path / "par10.sam"
    _write_paired(r1, r2, [(cb, _rseq(rng, 12), spliced_oh) for _ in range(40)])
    chem = ChemistrySpec(mode="paired", cb_stream=0, cb_spans=((0, 16),), umi_span=(16, 28), strand="forward")
    ad = v.map_and_quantify([str(r1), str(r2)], chemistry=chem, out_sam=str(sam_p))
    cigars = [l.split("\t")[5] for l in sam_p.read_text().splitlines() if not l.startswith("@")]
    assert sum("2000N" in c for c in cigars) >= 35, f"Novel splice on 10-copy paralog suppressed: {cigars[:5]}"
    par_mask = [str(g).startswith("PAR_") for g in ad.var_names]
    par_counts = np.asarray(ad.X[:, par_mask].sum(axis=0)).ravel()
    assert int((par_counts > 0.5).sum()) == 10, f"Expected all 10/10 paralogs to receive rescued EM counts, got {par_counts}"


def test_v102_300_copy_repeat_suffix_bisection_past_256bp(tmp_path: Path) -> None:
    """When 300 copies share an identical >256 bp prefix and the read's only unique distinguishing bases lie
    at the very 3' end past 256 bp without forming any ordinary syncmer, v1.0.1 drops the read (MAX_COPIES=256)
    whereas v1.0.2 dynamic full-read suffix bisection rescues the unique locus."""
    rng = random.Random(10206)
    lead_seed = _rseq(rng, 35)
    tandem = "CATG" * 68  # 272 bp periodic repeat -> every internal k=23-mer occurs >=300x!
    shared_prefix = lead_seed + tandem  # 307 bp (> 256 bp HV_BLOCKS*32)
    # 300 copies share 307 bp prefix; ONLY copy 173 ends with a unique 2-bp tag ("AA" vs "GG") at pos 307..309!
    # Pick "AA" vs "GG" so the single boundary k-mer at pos 286..309 has 0 syncmers on the read!
    chrom = _rseq(rng, 500)
    gtf_lines = []
    target_idx = 173
    for i in range(300):
        s = len(chrom) + 1
        tag = "AAAA" if i == target_idx else "GGGG"
        chrom += shared_prefix + tag + "CATG" * 10
        e = len(chrom)
        chrom += _rseq(rng, 80)
        if i == target_idx:
            gtf_lines.append(f'chr1\tsrc\texon\t{s}\t{e}\t.\t+\t.\tgene_id "UNIQUE_300"; transcript_id "TU300"; gene_name "UNIQUE_300";\n')
    fa, gtf = tmp_path / "rep300.fa", tmp_path / "rep300.gtf"
    fa.write_text(f">chr1\n{chrom}\n")
    gtf.write_text("".join(gtf_lines))

    v = Vernier.from_reference(str(fa), str(gtf), n_threads=2)
    read_311 = shared_prefix + "AAAA"
    cb = _rseq(rng, 16)
    r1, r2 = tmp_path / "R1.fq.gz", tmp_path / "R2.fq.gz"
    _write_paired(r1, r2, [(cb, _rseq(rng, 12), read_311) for _ in range(30)])
    chem = ChemistrySpec(mode="paired", cb_stream=0, cb_spans=((0, 16),), umi_span=(16, 28), strand="forward")
    ad = v.map_and_quantify([str(r1), str(r2)], chemistry=chem)
    assert float(ad.X.sum()) >= 25.0, f"Dynamic suffix bisection failed to rescue 300-copy repeat past 256 bp: sum={float(ad.X.sum())}"


def test_v102_smartseq3_export_seqspec_and_clean_cli_unsupported(tmp_path: Path):
    """Smart-seq3 export_seqspec emits valid seqspec 0.3.0 YAML and CLI handles unsupported multi-segment specs cleanly."""
    import json as _json
    import os as _os
    import subprocess as _sp
    import sys as _sys
    import yaml as _yaml
    from vernier.seqspec_io import export_seqspec

    # 1. Direct export_seqspec on smartseq3_umi (paired, ATTGCGCAATG|GGG)
    ss3_spec = ChemistrySpec(
        mode="smartseq3_umi",
        cb_stream=None,
        cdna_stream=0,
        cb_spans=[],
        umi_span=(11, 19),
        cb_len=0,
        umi_len=8,
        strand="forward",
        anchor_seq="ATTGCGCAATG|GGG",
    )
    out_yaml = tmp_path / "ss3_seqspec.yaml"
    export_seqspec(ss3_spec, ["SRR30770091_1.fastq.gz", "SRR30770091_2.fastq.gz"], out_yaml)
    raw = out_yaml.read_text(encoding="utf-8")
    assert 'seqspec_version: "0.3.0"' in raw
    assert 'sequence: "ATTGCGCAATG"' in raw
    assert 'region_type: "umi"' in raw
    assert 'sequence: "GGG"' in raw
    assert 'region_type: "cdna"' in raw
    assert 'read_id: "R1"' in raw and 'read_id: "R2"' in raw
    assert "internal cDNA" in raw

    # Validate clean YAML parse (stripping custom seqspec tags !Assay/!Read/!Region)
    class _Loader(_yaml.SafeLoader):
        pass
    for tag in ("!Assay", "!Read", "!Region"):
        _Loader.add_constructor(tag, lambda loader, node: loader.construct_mapping(node))
    doc = _yaml.load(raw, Loader=_Loader)
    assert doc["seqspec_version"] == "0.3.0"
    assert len(doc["sequence_spec"]) == 2
    rtypes = [r["region_type"] for r in doc["library_spec"][0]["regions"]]
    assert ["custom_primer", "umi", "linker", "cdna"] == rtypes[:4]

    # 2. End-to-end CLI detect-chemistry --export-seqspec on synthetic paired Smart-seq3 FASTQs
    rng = random.Random(3077)
    r1_fq, r2_fq = tmp_path / "ss3_1.fastq.gz", tmp_path / "ss3_2.fastq.gz"
    with gzip.open(r1_fq, "wt") as f1, gzip.open(r2_fq, "wt") as f2:
        for i in range(600):
            body1 = _rseq(rng, 70)
            body2 = _rseq(rng, 92)
            if i % 2 == 0:
                umi = _rseq(rng, 8)
                s1 = "ATTGCGCAATG" + umi + "GGG" + body1
            else:
                s1 = _rseq(rng, 92)
            f1.write(f"@s{i}\n{s1}\n+\n{'I'*len(s1)}\n")
            f2.write(f"@s{i}\n{body2}\n+\n{'I'*len(body2)}\n")
    cli_yaml = tmp_path / "cli_ss3.yaml"
    env = dict(_os.environ)
    env["PYTHONPATH"] = str(Path(__file__).resolve().parents[1] / "src")
    p_ok = _sp.run(
        [_sys.executable, "-m", "vernier.cli", "detect-chemistry", "--export-seqspec", str(cli_yaml), str(r1_fq), str(r2_fq)],
        env=env, capture_output=True, text=True,
    )
    assert p_ok.returncode == 0, p_ok.stdout + p_ok.stderr
    assert cli_yaml.exists() and 'sequence: "ATTGCGCAATG"' in cli_yaml.read_text()

    # 3. CLI clean JSON error (no Python traceback!) when export_seqspec raises NotImplementedError (multi-segment archive)
    sc_bad = (
        "import sys; from unittest.mock import patch; "
        "from vernier.chemistry import ChemistrySpec; from vernier import cli; "
        "sp = ChemistrySpec(mode='standard_droplet', cb_stream=0, cdna_stream=1, cb_spans=[(0,16)], umi_span=(16,28), cb_len=16, umi_len=12, segments='0,1'); "
        "sys.argv = ['vernier', 'detect-chemistry', '--export-seqspec', sys.argv[1], 'a.fq.gz', 'b.fq.gz']; "
        "p = patch('vernier.chemistry.infer_chemistry', return_value=sp); p.start(); rc = cli.main(); p.stop(); sys.exit(rc)"
    )
    p_bad = _sp.run([_sys.executable, "-c", sc_bad, str(tmp_path / "bad.yaml")], env=env, capture_output=True, text=True)
    assert p_bad.returncode == 2
    assert "Traceback" not in p_bad.stderr and "Traceback" not in p_bad.stdout
    payload = _json.loads(p_bad.stdout)
    assert payload["status"] == "seqspec_export_unsupported" and payload["exit_code"] == 2


def _ten_gene_reference(tmp_path: Path, rng: random.Random):
    exons = [_rseq(rng, 220) for _ in range(12)]
    chrom, gtf_lines = _rseq(rng, 2000), []
    for gi, ex in enumerate(exons):
        s, e = len(chrom) + 1, len(chrom) + len(ex)
        chrom += ex + _rseq(rng, 1500)
        gtf_lines.append(f'chr1\ttest\texon\t{s}\t{e}\t.\t+\t.\tgene_id "G{gi}"; transcript_id "T{gi}"; gene_name "G{gi}";\n')
    fa, gtf = tmp_path / "g.fa", tmp_path / "g.gtf"
    fa.write_text(f">chr1\n{chrom}\n")
    gtf.write_text("".join(gtf_lines))
    return str(fa), str(gtf), exons


def _spec(cb_len: int, umi_len: int) -> ChemistrySpec:
    return ChemistrySpec(mode="paired", cb_stream=0, cdna_stream=1, cb_spans=[(0, cb_len)], umi_span=(cb_len, cb_len + umi_len),
                         cb_len=cb_len, umi_len=umi_len, strand="forward")


def _distinct(rng: random.Random, n: int, length: int) -> list[str]:
    out: dict[str, None] = {}
    while len(out) < n:
        out[_rseq(rng, length)] = None
    return list(out)


def test_primer_and_tso_windows_are_not_cells(tmp_path: Path) -> None:
    """Windows of a read-1 primer or template-switch oligo read as barcodes leave the matrix; the last window, followed by
    random bases, goes with them; every real cell stays, also one with reads that start early; 1 and 4 threads agree."""
    rng = random.Random(20261230)
    fa, gtf, exons = _ten_gene_reference(tmp_path, rng)
    real = _distinct(rng, 30, 16)
    primer, tso = "CTACACGACGCTCTTCCGATCT", "AAGCAGTGGTATCAACGCAGAGTACATGGG"
    windows = [(o, s) for o in (primer, tso) for s in range(len(o) - 16 + 1)]
    reads = [(cb, _rseq(rng, 12), exons[rng.randrange(12)][20:110]) for cb in real for _ in range(80)]
    for oligo, s in windows:
        for k in range(120):
            tail = (oligo[s + 16 :] + _rseq(rng, 12))[:12]
            reads.append((oligo[s : s + 16], tail, exons[k % 12][20 + k // 12 : 110 + k // 12]))
    # Reads of a cell that start one to six bases early: primer end + start of its barcode, and the rest of it as the UMI.
    for s in range(1, 7):
        for _ in range(30):
            umi = _rseq(rng, 12)
            read = primer[-s:] + real[0] + umi
            reads.append((read[:16], read[16:28], exons[rng.randrange(12)][20:110]))
    r1, r2 = tmp_path / "R1.fq.gz", tmp_path / "R2.fq.gz"
    _write_paired(r1, r2, reads)
    out = [Vernier.from_reference(fa, gtf, n_threads=nt).map_and_quantify([str(r1), str(r2)], chemistry=_spec(16, 12)) for nt in (1, 4)]
    fakes = {o[s : s + 16] for o, s in windows}
    early = {(primer[-1:] + real[0])[:16]}                     # one base early: a single fixed UMI base proves nothing
    assert set(out[0].obs_names) - early == set(real), (fakes & set(out[0].obs_names), set(real) - set(out[0].obs_names))
    assert list(out[0].obs_names) == list(out[1].obs_names) and abs(out[0].X - out[1].X).max() == 0
    assert int(out[0].uns["vernier_mapping_stats"]["n_oligo_barcodes_filtered"]) >= 7


def test_real_cells_keep_their_rows_at_every_umi_length(tmp_path: Path) -> None:
    """No real barcode is dropped or merged with 6, 8, 10 and 12-base UMIs: uneven base composition, a constant base that the
    whole library shares, and the constant T that a barcode short by one to three bases leaves at the end of its UMIs."""
    rng = random.Random(77)
    fa, gtf, exons = _ten_gene_reference(tmp_path, rng)
    v = Vernier.from_reference(fa, gtf, n_threads=4)
    for umi_len, cb_len in ((6, 12), (8, 12), (10, 16), (12, 16)):
        for kind in ("random", "skewed", "library_constant", "short_by_three"):
            real = _distinct(rng, 60, cb_len)
            reads = []
            for ci, cb in enumerate(real):
                for _ in range(90):
                    umi = "".join(rng.choices("ACGT", weights=(4, 1, 1, 2) if kind == "skewed" else None, k=umi_len))
                    if kind == "library_constant":
                        umi = "GG" + umi[2:]
                    if kind == "short_by_three" and ci < 10:
                        umi = umi[:-3] + "TTT"
                    reads.append((cb, umi, exons[rng.randrange(12)][20:110]))
            r1, r2 = tmp_path / f"R1_{umi_len}_{kind}.fq.gz", tmp_path / f"R2_{umi_len}_{kind}.fq.gz"
            _write_paired(r1, r2, reads)
            ad = v.map_and_quantify([str(r1), str(r2)], chemistry=_spec(cb_len, umi_len))
            info = ad.uns["vernier_mapping_stats"]
            assert set(ad.obs_names) == set(real), (umi_len, kind, set(real) - set(ad.obs_names))
            assert int(info["n_oligo_barcodes_filtered"]) == 0 and int(info["n_short_barcodes_merged"]) == 0, (umi_len, kind)


def test_barcodes_one_base_short_become_one_cell_and_keep_every_molecule(tmp_path: Path) -> None:
    """Four barcodes that differ in the last base only are one cell; molecules that differ only in the shifted base stay
    distinct; the full-length barcode takes them if present; matrix and BAM tags agree; 1 and 4 threads agree."""
    rng = random.Random(20261231)
    fa, gtf, exons = _ten_gene_reference(tmp_path, rng)
    alone = [f"GGGTCTGGTATCGAG{b}" for b in "ACGT"]
    full, short = "TCACTATCCCTTCGGT", [f"TCACTATCCCTTCGT{b}" for b in "ACGT"]
    real = _distinct(rng, 20, 16)
    # A real cell with the errors of its last base: one parent and small satellites, not a family.
    parent, errors = "CAGTTGACCATGGACA", [f"CAGTTGACCATGGAC{b}" for b in "CGT"]
    cdna = [e[20:110] for e in exons]
    reads = [(cb, _rseq(rng, 12), cdna[k % 12]) for cb in real for k in range(60)]
    shared = _distinct(rng, 30, 12)
    reads += [(cb, u, cdna[0]) for cb in alone for u in shared for _ in range(2)]
    reads += [(full, _rseq(rng, 12), cdna[1]) for _ in range(60)]
    reads += [(cb, u, cdna[1]) for cb in short for u in shared[:20]]
    reads += [(parent, _rseq(rng, 12), cdna[k % 12]) for k in range(600)]
    reads += [(cb, _rseq(rng, 12), cdna[k % 12]) for cb in errors for k in range(12)]
    rng.shuffle(reads)
    r1, r2, sam = tmp_path / "R1.fq.gz", tmp_path / "R2.fq.gz", tmp_path / "out.sam"
    _write_paired(r1, r2, reads)
    a1, a4 = (Vernier.from_reference(fa, gtf, n_threads=nt).map_and_quantify([str(r1), str(r2)], chemistry=_spec(16, 12), out_sam=str(sam)) for nt in (1, 4))
    assert list(a1.obs_names) == list(a4.obs_names) and abs(a1.X - a4.X).max() == 0
    obs = set(a1.obs_names)
    kept = [cb for cb in alone if cb in obs]
    assert len(kept) == 1 and abs(float(a1[kept[0]].X.sum()) - 120.0) < 0.5
    assert not obs & set(short) and abs(float(a1[full].X.sum()) - 140.0) < 0.5
    assert int(a1.uns["vernier_mapping_stats"]["n_short_barcodes_merged"]) == 7
    assert parent in obs and set(real) <= obs
    molecules: dict[str, set[str]] = {}
    for line in sam.read_text().splitlines():
        if not line.startswith("@"):
            tags = dict((x[:2], x[5:]) for x in line.split("\t")[11:])
            if "CB" in tags:
                molecules.setdefault(tags["CB"], set()).add(tags["UB"])
    assert len(molecules[kept[0]]) == 120 and len(molecules[full]) == 140 and not set(short) & set(molecules)


def test_short_linker_before_the_umi_is_no_umi(tmp_path: Path) -> None:
    """Two barcode parts, a five-base linker, then the UMI. A few reads have a shorter second part, another adapter or no
    linker, and one linker base is often unread: the linker is still no part of the UMI or the barcode."""
    rng = random.Random(1)
    first, second = [[_rseq(rng, 10) for _ in range(96)] for _ in range(2)]
    cells = [(rng.choice(first), rng.choice(second)) for _ in range(300)]
    genes = [_rseq(rng, 200) for _ in range(50)]
    r1, r2 = tmp_path / "R1.fq", tmp_path / "R2.fq"
    with r1.open("w") as f1, r2.open("w") as f2:
        for i in range(6000):
            (one, two), umi, gene, at, kind = rng.choice(cells), _rseq(rng, 10), rng.choice(genes), rng.randrange(100), rng.random()
            tail = "CGATG" + umi + "T" * 30
            if kind < 0.02:
                tail = "TCGTCGGCAGCGTC" + _rseq(rng, 40)
            elif kind < 0.06:
                tail = _rseq(rng, 50)
            elif kind < 0.09:
                two = two[: rng.randrange(7, 10)]
            for copy in range(2):
                bases = [rng.choice("ACGT") if rng.random() < 0.01 else b for b in "TCTGCG" + one + "CCTTCC" + two + tail]
                if rng.random() < 0.27:
                    bases[34] = "N"
                f1.write(f"@r{i}.{copy}\n{''.join(bases)[:75]}\n+\n{'I' * len(bases[:75])}\n")
                f2.write(f"@r{i}.{copy}\n{gene[at : at + 90]}\n+\n{'I' * 90}\n")
    found = probe([str(r1), str(r2)])["inferred_layout"]
    assert found["cb_spans"] == [[6, 16], [22, 32]] and found["umi_span"] == [37, 47], found
