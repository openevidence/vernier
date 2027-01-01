"""A process stays within `n_threads` + 4 threads on a genome-scale index and while a large sidecar is written, and every use of a
damaged genome-scale index is refused."""
from __future__ import annotations

import os
import random
import subprocess
import sys
import threading
import time
from pathlib import Path

import pytest

from vernier import Vernier

pytestmark = pytest.mark.skipif(not sys.platform.startswith("linux"), reason="threads are counted in /proc")
CHEM = "ChemistrySpec(mode='paired', cb_stream=0, cb_spans=((0, 16),), umi_span=(16, 28), strand='forward')"


def _run(script: str, *args) -> list[int]:
    """Run it where OpenMP would by itself start 12 threads; return the most threads seen in each of its stages."""
    env = {**os.environ, "OMP_NUM_THREADS": "12", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"}
    p = subprocess.Popen([sys.executable, "-W", "ignore", "-c", script, *map(str, args)], env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    peaks, err = [0], []
    readers = [threading.Thread(target=lambda: [peaks.append(0) for line in p.stdout if line == "stage\n"]), threading.Thread(target=lambda: err.append(p.stderr.read()))]
    for t in readers:
        t.start()
    while p.poll() is None:
        try:
            n = int(Path(f"/proc/{p.pid}/status").read_text().split("Threads:")[1].split()[0])
            peaks[-1] = max(peaks[-1], n)
        except (OSError, IndexError):
            pass
        time.sleep(0.0005)
    for t in readers:
        t.join()
    assert p.returncode == 0, err[0][-2000:]
    return peaks


def _reads(folder: Path, seq: str, n: int = 3000) -> tuple[Path, Path]:
    rng = random.Random(3)
    cells = ["".join(rng.choices("ACGT", k=16)) for _ in range(20)]
    r1, r2 = folder / "1.fastq", folder / "2.fastq"
    with r1.open("w") as a, r2.open("w") as b:
        for i in range(n):
            at = rng.randrange(1000, 2800)
            a.write(f"@{i}\n{rng.choice(cells)}{''.join(rng.choices('ACGT', k=12))}\n+\n{'I' * 28}\n")
            b.write(f"@{i}\n{seq[at:at + 90]}\n+\n{'I' * 90}\n")
    return r1, r2


@pytest.fixture(scope="module")
def genome_scale(tmp_path_factory):
    """4,000 bases among 1.08 Gb of N: long enough for the index that is read directly."""
    d = tmp_path_factory.mktemp("genome_scale")
    seq = "".join(random.Random(1).choices("ACGT", k=4000))
    with (d / "g.fa").open("wb") as f:
        f.write(f">chr1\n{seq}\n".encode())
        for _ in range(1030):
            f.write((b"N" * (1 << 14) + b"\n") * 64)
    (d / "g.gtf").write_text('chr1\ts\texon\t1001\t3000\t.\t+\t.\tgene_id "A"; transcript_id "A"; gene_name "A";\n')
    return d, *_reads(d, seq)


def test_genome_scale_index_keeps_to_the_threads_asked_for(genome_scale):
    d, r1, r2 = genome_scale
    stage = "print('stage', flush=True); "
    built = _run(f"from vernier import Vernier; {stage}Vernier.from_reference({str(d / 'g.fa')!r}, {str(d / 'g.gtf')!r}, n_threads=2, save_index_path={str(d / 'g.vidx')!r})")
    assert (d / "g.vidx").read_bytes()[:8] == b"7REV" + (4).to_bytes(4, "little")
    assert max(built[1:]) <= 6, built
    for nt in (1, 2):
        peaks = _run("import sys; from vernier import ChemistrySpec, Vernier; x, r1, r2, out, nt = sys.argv[1:]; "
                     f"{stage}v = Vernier.load_index(x, n_threads=int(nt)); {stage}v.map_and_quantify([r1, r2], chemistry={CHEM}); "
                     f"{stage}v.index.save(out); {stage}v.index.probe_mappability(r2)", d / "g.vidx", r1, r2, d / "again.vidx", nt)
        assert len(peaks) == 5 and max(peaks[1:]) <= nt + 4, peaks
        assert (d / "again.vidx").read_bytes() == (d / "g.vidx").read_bytes()


def test_every_use_of_a_damaged_genome_scale_index_is_refused(genome_scale):
    d, r1, r2 = genome_scale
    good, bad = d / "good.vidx", d / "bad.vidx"
    v = Vernier.from_reference(d / "g.fa", d / "g.gtf", n_threads=2, save_index_path=good)
    from vernier import ChemistrySpec
    chem = ChemistrySpec(mode="paired", cb_stream=0, cb_spans=((0, 16),), umi_span=(16, 28), strand="forward")
    v.map_and_quantify([str(r1), str(r2)], chemistry=chem, emit_shards=str(d / "s.vsh"))
    raw = bytearray(good.read_bytes())
    raw[int(len(raw) * 0.37)] ^= 0x10
    bad.write_bytes(raw)
    for use in (lambda x: x.index.index_signature(), lambda x: x.merge_shards([str(d / "s.vsh")]), lambda x: x.index.save(d / "copy.vidx")):
        with pytest.raises(RuntimeError, match="[Cc]orrupt|Failed to save"):
            use(Vernier.load_index(bad, n_threads=2))
    assert Vernier.load_index(good, n_threads=2).index.index_signature() == v.index.index_signature()


def test_writing_a_large_sidecar_keeps_to_the_threads_asked_for(tmp_path: Path):
    seq = "".join(random.Random(2).choices("ACGT", k=4000))
    (tmp_path / "g.fa").write_text(f">chr1\n{seq}\n")
    (tmp_path / "g.gtf").write_text('chr1\ts\texon\t1001\t3000\t.\t+\t.\tgene_id "A"; transcript_id "A"; gene_name "A";\n')
    r1, r2 = _reads(tmp_path, seq)
    script = f"""
import sys
import numpy as np
from vernier import ChemistrySpec, Vernier, _sidecar
d, r1, r2, nt = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
v = Vernier.from_reference(d + '/g.fa', d + '/g.gtf', n_threads=nt)
v.map_and_quantify([r1, r2], chemistry={CHEM})
depth = np.random.default_rng(1).integers(0, 60000, 24 << 20, dtype=np.uint32)          # as of 25 million barcodes: 24 blocks
none = np.zeros(0, np.uint64)
tables = dict(kept=np.ones(8, np.uint8), depth=depth, chroms=np.zeros(1, np.uint8), first_bin=none, junction_chrom=none, junction_start=none,
              junction_end=none, junction_strand=none, outside_keys=none, outside_counts=none)
print('stage', flush=True)
_sidecar.write_sidecar(d + '/x', dict(parts=0), tables, barcodes=[], gene_ids=[], n_threads=nt)
"""
    for nt in (1, 2, 8, 12):
        peaks = _run(script, tmp_path, r1, r2, nt)
        assert len(peaks) == 2 and peaks[1] <= nt + 4, (nt, peaks)
