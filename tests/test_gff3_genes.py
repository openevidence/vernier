"""An Ensembl GFF3 gives the same genes as the GTF of the same release."""
from __future__ import annotations

import random
from pathlib import Path

from vernier.pipeline import Vernier

GFF3 = """##gff-version 3
I\tens\tgene\t1001\t3000\t.\t+\t.\tID=gene:WBG1;Name=homt-1;biotype=protein_coding;description=Methyltransferase [Source:NCBI gene (formerly Entrezgene)%3BAcc:1];gene_id=WBG1
I\tens\tmRNA\t1001\t3000\t.\t+\t.\tID=transcript:T1;Parent=gene:WBG1;Name=homt-1-201;transcript_id=T1
I\tens\texon\t1001\t1400\t.\t+\t.\tParent=transcript:T1;Name=T1.e1;exon_id=T1.e1;rank=1
I\tens\tCDS\t1101\t1400\t.\t+\t0\tID=CDS:T1;Parent=transcript:T1;protein_id=T1
I\tens\texon\t2601\t3000\t.\t+\t.\tParent=transcript:T1;Name=T1.e2;exon_id=T1.e2;rank=2
I\tens\tpseudogene\t5001\t5600\t.\t-\t.\tID=gene:WBG2;biotype=pseudogene;description=Like a gene of [Source:NCBI gene (formerly Entrezgene)%3BAcc:2];gene_id=WBG2
I\tens\tpseudogenic_transcript\t5001\t5600\t.\t-\t.\tID=transcript:T2;Parent=gene:WBG2;transcript_id=T2
I\tens\texon\t5001\t5600\t.\t-\t.\tParent=transcript:T2;Name=T2.e1;exon_id=T2.e1;rank=1
"""
GTF = """I\tens\texon\t1001\t1400\t.\t+\t.\tgene_id "WBG1"; transcript_id "T1"; gene_name "homt-1"; note "moved; gene other";
I\tens\texon\t2601\t3000\t.\t+\t.\tgene_id "WBG1"; transcript_id "T1"; gene_name "homt-1";
I\tens\texon\t5001\t5600\t.\t-\t.\tgene_id "WBG2"; transcript_id "T2"; note "like it; gene_name wrong";
"""


def test_ensembl_gff3_gives_the_genes_of_the_gtf(tmp_path: Path) -> None:
    rng = random.Random(3)
    (tmp_path / "g.fa").write_text(">I\n" + "".join(rng.choices("ACGT", k=9000)) + "\n")
    genes = []
    for name, text in (("a.gff3", GFF3), ("a.gtf", GTF)):
        (tmp_path / name).write_text(text)
        table = Vernier.from_reference(tmp_path / "g.fa", tmp_path / name, n_threads=2).index.load_gene_and_tx_metadata()[0]
        rows = table.itertuples(index=False) if hasattr(table, "itertuples") else table
        genes.append(sorted(tuple(r)[:4] for r in rows))
    assert genes[0] == genes[1]
    assert [g[:2] for g in genes[0]] == [("WBG1", "homt-1"), ("WBG2", "WBG2")]
