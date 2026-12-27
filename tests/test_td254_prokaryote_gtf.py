import random
import subprocess
from pathlib import Path
import numpy as np
from vernier.chemistry import ChemistrySpec
from vernier.pipeline import Vernier


def _rand_seq(rng: random.Random, n: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(n))


def _write_fq_pair(p1: Path, p2: Path, recs: list[tuple[str, str]]) -> None:
    with open(p1, "w") as o1, open(p2, "w") as o2:
        for i, (r1, r2) in enumerate(recs):
            o1.write(f"@r{i}\n{r1}\n+\n{'I' * len(r1)}\n")
            o2.write(f"@r{i}\n{r2}\n+\n{'I' * len(r2)}\n")


def test_td254_ncbi_bacterial_cds_empty_tid_and_origin_wrap(tmp_path):
    """NCBI bacterial GTF with CDS-only protein-coding genes (transcript_id ""), rRNA exon,
    gene-symbol attribute, and circular origin-wrapping genes must index 100% of genes with
    p99_intron == 0 (no 100 kb default or fake chromosome-length intron) and quantify UMIs."""
    rng = random.Random(25401)
    chrom_len = 20000
    chrom_seq = _rand_seq(rng, chrom_len)
    fa = tmp_path / "bact.fa"
    gtf = tmp_path / "bact.gtf"
    chrom2 = _rand_seq(rng, chrom_len)
    fa.write_text(f">NC_000913.3\n{chrom_seq}\n>NC_000913.3_p\n{chrom2}\n")
    # 1 rRNA exon gene, 3 NCBI CDS-only genes with empty transcript_id "", 1 origin-wrap >chrom_len,
    # and 1 split two-segment origin-wrap gene [1..300] + [19701..20000].
    gtf.write_text(
        'NC_000913.3\tRefSeq\texon\t500\t1200\t.\t+\t.\tgene_id "b_rrsA"; transcript_id "rna-b_rrsA"; gene "rrsA";\n'
        'NC_000913.3\tRefSeq\tCDS\t2000\t3200\t.\t+\t0\tgene_id "b0001"; transcript_id ""; gene "thrA";\n'
        'NC_000913.3\tRefSeq\tCDS\t5000\t6400\t.\t+\t0\tgene_id "b0002"; transcript_id ""; gene "dnaA";\n'
        'NC_000913.3\tRefSeq\tCDS\t9000\t10500\t.\t-\t0\tgene_id "b0003"; transcript_id ""; gene "gyrB";\n'
        'NC_000913.3\tRefSeq\tCDS\t19801\t20150\t.\t+\t0\tgene_id "b_ori1"; transcript_id ""; gene "rpmH";\n'
        'NC_000913.3_p\tRefSeq\tCDS\t1\t250\t.\t+\t0\tgene_id "b_ori2"; transcript_id ""; gene "dnaN";\n'
        'NC_000913.3_p\tRefSeq\tCDS\t19501\t20000\t.\t+\t0\tgene_id "b_ori2"; transcript_id ""; gene "dnaN";\n'
    )
    vidx = tmp_path / "bact.vidx"
    v = Vernier.from_reference(fa, gtf, n_threads=4, save_index_path=vidx)

    # Verify via C++ binary header load that p99_intron == 0 and edges.empty() (no 100kb or 19kb fake intron!)
    inc = Path(__file__).resolve().parents[1] / "src/vernier/_native"
    chk = tmp_path / "chk_intron.cpp"
    chk.write_text(
        '#include <cassert>\n#include <iostream>\n#include "vernier_core.hpp"\n'
        'int main(int argc, char** argv) {\n'
        '  vernier::PackedGenome g; g.load_fasta(argv[1]);\n'
        '  vernier::GTFModel a; a.load_gtf(argv[2], g);\n'
        '  std::cout << a.genes.size() << " " << a.edges.size() << " " << a.p99_intron << "\\n";\n'
        '  assert(a.genes.size() == 6);\n'
        '  assert(a.edges.empty());\n'
        '  assert(a.p99_intron == 0);\n'
        '  return 0;\n'
        '}\n'
    )
    exe = tmp_path / "chk_intron"
    subprocess.run(["g++", "-O2", "-std=c++20", f"-I{inc}", str(chk), "-o", str(exe), "-lz"], check=True)
    r_chk = subprocess.run([str(exe), str(fa), str(gtf)], capture_output=True, text=True, check=True)
    assert r_chk.stdout.strip() == "6 0 0", r_chk.stdout

    # Map synthetic reads from all 3 protein-coding genes + origin-wrapping gene and assert exact UMIs!
    cbs = [_rand_seq(rng, 16) for _ in range(12)]
    recs = []
    targets = [chrom_seq[2100:2190], chrom_seq[5200:5290], chrom_seq[19820:19910], chrom2[20:110]]
    for k in range(1200):
        cb = cbs[k % len(cbs)]
        umi = _rand_seq(rng, 10)
        recs.append((cb + umi, targets[k % len(targets)]))
    r1, r2 = tmp_path / "r1.fq", tmp_path / "r2.fq"
    _write_fq_pair(r1, r2, recs)
    spec = ChemistrySpec(mode="standard_droplet", cb_stream=0, cdna_stream=1, cb_spans=[(0, 16)], umi_span=(16, 26))
    ad = v.map_and_quantify([r1, r2], chemistry=spec, protocol_strand="forward")
    gene_totals = dict(zip(ad.var["gene_name"], np.asarray(ad.X.sum(axis=0)).ravel()))
    for sym in ("thrA", "dnaA", "rpmH", "dnaN"):
        assert gene_totals.get(sym, 0.0) >= 200.0, (sym, gene_totals)


def test_td254_gene_only_fallback_and_eukaryotic_exon_precedence(tmp_path):
    """Bare gene-only prokaryotic GTF works, while eukaryotic genes with exon features keep
    exact exon coordinates (CDS never overrides existing exons) and positive p99_intron."""
    rng = random.Random(25402)
    chrom_seq = _rand_seq(rng, 15000)
    fa = tmp_path / "mix.fa"
    fa.write_text(f">chr1\n{chrom_seq}\n")

    # 1. Bare gene-only GTF
    gtf_gene = tmp_path / "gene_only.gtf"
    gtf_gene.write_text(
        'chr1\tProkka\tgene\t1000\t2200\t.\t+\t.\tgene_id "PROKKA_0001"; gene "lacZ";\n'
        'chr1\tProkka\tgene\t4000\t5200\t.\t+\t.\tgene_id "PROKKA_0002"; gene "lacY";\n'
    )
    v_g = Vernier.from_reference(fa, gtf_gene, n_threads=4)
    r1g, r2g = tmp_path / "g1.fq", tmp_path / "g2.fq"
    _write_fq_pair(r1g, r2g, [("A"*16 + _rand_seq(rng, 10), chrom_seq[1100:1190]) for _ in range(40)] + [("A"*16 + _rand_seq(rng, 10), chrom_seq[4100:4190]) for _ in range(40)])
    ad_g = v_g.map_and_quantify([r1g, r2g], chemistry=ChemistrySpec(mode="standard_droplet", cb_stream=0, cdna_stream=1, cb_spans=[(0, 16)], umi_span=(16, 26)), protocol_strand="forward")
    assert set(ad_g.var_names) == {"PROKKA_0001", "PROKKA_0002"} and set(ad_g.var["gene_name"]) == {"lacZ", "lacY"} and float(ad_g.X.sum()) >= 60.0, (list(ad_g.var_names), float(ad_g.X.sum()))

    # 2. Eukaryotic multi-exon GTF with BOTH exon and CDS rows: exon precedence & p99_intron == 2000!
    gtf_euk = tmp_path / "euk.gtf"
    gtf_euk.write_text(
        'chr1\tGENCODE\texon\t1000\t1500\t.\t+\t.\tgene_id "ENSG1"; transcript_id "ENST1"; gene_name "ACTB";\n'
        'chr1\tGENCODE\tCDS\t1100\t1500\t.\t+\t0\tgene_id "ENSG1"; transcript_id "ENST1"; gene_name "ACTB";\n'
        'chr1\tGENCODE\texon\t3501\t4000\t.\t+\t.\tgene_id "ENSG1"; transcript_id "ENST1"; gene_name "ACTB";\n'
        'chr1\tGENCODE\tCDS\t3501\t3900\t.\t+\t0\tgene_id "ENSG1"; transcript_id "ENST1"; gene_name "ACTB";\n'
    )
    inc = Path(__file__).resolve().parents[1] / "src/vernier/_native"
    chk = tmp_path / "chk_euk.cpp"
    chk.write_text(
        '#include <cassert>\n#include "vernier_core.hpp"\n'
        'int main(int argc, char** argv) {\n'
        '  vernier::PackedGenome g; g.load_fasta(argv[1]);\n'
        '  vernier::GTFModel a; a.load_gtf(argv[2], g);\n'
        '  assert(a.genes.size() == 1);\n'
        '  assert(a.genes[0].merged_exons.size() == 2);\n'
        '  assert(a.genes[0].merged_exons[0].first == 999 && a.genes[0].merged_exons[0].second == 1500);\n'
        '  assert(a.edges.size() == 1 && a.p99_intron == 2000);\n'
        '  return 0;\n'
        '}\n'
    )
    exe = tmp_path / "chk_euk"
    subprocess.run(["g++", "-O2", "-std=c++20", f"-I{inc}", str(chk), "-o", str(exe), "-lz"], check=True)
    subprocess.run([str(exe), str(fa), str(gtf_euk)], check=True)


def test_td254_circular_origin_wrap_zero_intergenic_and_antisense_direct_and_vidx(tmp_path):
    """Circular origin-wrapping genes (raw_e>clen & 2-segment split) must yield 0.0 UMIs on intergenic and antisense reads both direct and after .vidx save/load."""
    rng = random.Random(25499)
    clen = 20000
    c1 = "".join(rng.choice("ACGT") for _ in range(clen))
    c2 = "".join(rng.choice("ACGT") for _ in range(clen))
    fa, gtf, vidx = tmp_path / "circ.fa", tmp_path / "circ.gtf", tmp_path / "circ.vidx"
    fa.write_text(f">NC_000913.3\n{c1}\n>NC_000913.3_p\n{c2}\n")
    gtf.write_text(
        'NC_000913.3\tRefSeq\tCDS\t19701\t20300\t.\t+\t0\tgene_id "b_ori1"; transcript_id ""; gene "rpmH";\n'
        'NC_000913.3\tRefSeq\tCDS\t9001\t9600\t.\t-\t0\tgene_id "b_gyrB"; transcript_id ""; gene "gyrB";\n'
        'NC_000913.3_p\tRefSeq\tCDS\t1\t250\t.\t+\t0\tgene_id "b_ori2"; transcript_id ""; gene "dnaN";\n'
        'NC_000913.3_p\tRefSeq\tCDS\t19501\t20000\t.\t+\t0\tgene_id "b_ori2"; transcript_id ""; gene "dnaN";\n'
    )
    v_direct = Vernier.from_reference(fa, gtf, n_threads=4, save_index_path=vidx)
    v_loaded = Vernier.load_index(vidx, n_threads=4)
    cbs = ["".join(rng.choice("ACGT") for _ in range(16)) for _ in range(10)]
    spec = ChemistrySpec(mode="standard_droplet", cb_stream=0, cdna_stream=1, cb_spans=[(0, 16)], umi_span=(16, 26))

    def mk_fq(tag, seq, n=200):
        p1, p2 = tmp_path / f"{tag}_1.fq", tmp_path / f"{tag}_2.fq"
        with open(p1, "w") as o1, open(p2, "w") as o2:
            for k in range(n):
                cb = cbs[k % len(cbs)]
                umi = "".join(rng.choice("ACGT") for _ in range(10))
                o1.write(f"@{tag}{k}\n{cb}{umi}\n+\n{'I'*26}\n")
                o2.write(f"@{tag}{k}\n{seq}\n+\n{'I'*len(seq)}\n")
        return [p1, p2]

    fq_ig1 = mk_fq("ig1", c1[12000:12090])          # pure intergenic on NC_000913.3 (raw_e>clen wrap)
    fq_ig2 = mk_fq("ig2", c2[10000:10090])          # pure intergenic on NC_000913.3_p (2-segment split wrap)
    fq_as = mk_fq("as", c1[9200:9290])              # forward antisense to minus-strand gyrB
    fq_ex1 = mk_fq("ex1", c1[19750:19840])          # true sense exon of rpmH
    fq_ex2 = mk_fq("ex2", c2[19600:19690])          # true sense exon of dnaN

    for v_obj in (v_direct, v_loaded):
        for fqs, strand in [(fq_ig1, "forward"), (fq_ig1, "unstranded"), (fq_ig2, "forward"), (fq_as, "forward")]:
            a = v_obj.map_and_quantify(fqs, chemistry=spec, protocol_strand=strand)
            assert float(a.X.sum()) == 0.0, f"Expected 0.0 false UMIs on {fqs[0].name}/{strand}, got {float(a.X.sum())}"
        a1 = v_obj.map_and_quantify(fq_ex1, chemistry=spec, protocol_strand="forward")
        a2 = v_obj.map_and_quantify(fq_ex2, chemistry=spec, protocol_strand="forward")
        s1 = {str(g): round(float(a1.X[:, i].sum()), 1) for i, g in enumerate(a1.var["gene_name"]) if a1.X[:, i].sum() > 0}
        s2 = {str(g): round(float(a2.X[:, i].sum()), 1) for i, g in enumerate(a2.var["gene_name"]) if a2.X[:, i].sum() > 0}
        assert s1 == {"rpmH": 200.0}, s1
        assert s2 == {"dnaN": 200.0}, s2
