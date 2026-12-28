import random
import numpy as np
from vernier.chemistry import ChemistrySpec
from vernier.pipeline import Vernier


def test_v0911_exact_molgraph_thread_invariance_and_paralog_parity(tmp_path):
    """Exact IncidenceGraph + fused raw-shard scan + parallel retain must be 1t == 4t bit-exact with identical counts_sha256."""
    rng = random.Random(9112026)
    fa, gtf = tmp_path / "g.fa", tmp_path / "g.gtf"
    base_seq = "".join(rng.choice("ACGT") for _ in range(300))
    seqs = [
        base_seq[:150] + "".join(rng.choice("ACGT") for _ in range(150)),
        base_seq[:150] + "".join(rng.choice("ACGT") for _ in range(150)),
    ] + ["".join(rng.choice("ACGT") for _ in range(300)) for _ in range(6)]
    with open(fa, "w") as f, open(gtf, "w") as g:
        for i, s in enumerate(seqs):
            f.write(f">chr{i+1}\n{s}\n")
            g.write(f'chr{i+1}\tsim\texon\t1\t300\t.\t+\t.\tgene_id "G{i}"; gene_name "G{i}"; transcript_id "T{i}";\n')
    cbs = ["".join(rng.choice("ACGT") for _ in range(16)) for _ in range(30)]
    r1, r2 = tmp_path / "r1.fq", tmp_path / "r2.fq"
    with open(r1, "w") as o1, open(r2, "w") as o2:
        idx = 0
        for cb in cbs:
            for _ in range(120):
                u = "".join(rng.choice("ACGT") for _ in range(10))
                gi = 0 if (idx % 4 == 0) else rng.randint(2, 7)
                for rep in range(4):
                    uu = u if rep < 3 else ("ACGT"[("ACGT".index(u[0]) + 1) & 3] + u[1:])
                    cdna = seqs[gi][20:100] if (gi == 0 and rep == 3) else seqs[gi][180:260]
                    o1.write(f"@r{idx}\n{cb}{uu}\n+\n{'I'*26}\n")
                    o2.write(f"@r{idx}\n{cdna}\n+\n{'I'*80}\n")
                    idx += 1
    spec = ChemistrySpec(mode="standard_droplet", cb_stream=0, cdna_stream=1, cb_spans=[(0, 16)], umi_span=(16, 26))
    a1 = Vernier.from_reference(fa, gtf, n_threads=1).map_and_quantify([r1, r2], chemistry=spec, protocol_strand="forward")
    a4 = Vernier.from_reference(fa, gtf, n_threads=4).map_and_quantify([r1, r2], chemistry=spec, protocol_strand="forward")
    assert list(a1.obs_names) == list(a4.obs_names) and list(a1.var_names) == list(a4.var_names)
    dm = a1.X - a4.X
    assert (0.0 if dm.nnz == 0 else float(np.max(np.abs(dm.data)))) == 0.0
    assert a1.uns["vernier_provenance"]["counts_sha256"] == a4.uns["vernier_provenance"]["counts_sha256"]
    assert a1.uns["vernier_provenance"]["provenance_sha256"] == a4.uns["vernier_provenance"]["provenance_sha256"]
