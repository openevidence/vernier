"""Execute every Python and bash Quick Start snippet from README.md on a real mini fixture."""
from __future__ import annotations

import gzip
import os
import random
import re
import shlex
import subprocess
import sys
import types
from pathlib import Path

import pytest


def _make_mini_dataset(root: Path, n_reads: int = 1000) -> dict[str, Path]:
    rng = random.Random(4201)
    rseq = lambda n: "".join(rng.choices("ACGT", k=n))
    flank = rseq(300)
    genes = []
    chrom = flank
    gtf_lines = []
    for gi in range(6):
        e1_s = len(chrom) + 1
        e1 = rseq(180)
        chrom += e1
        e1_e = len(chrom)
        chrom += "GT" + rseq(120) + "AG"
        e2_s = len(chrom) + 1
        e2 = rseq(180)
        chrom += e2
        e2_e = len(chrom)
        chrom += rseq(250)
        gid, tid, gnm = f"G{gi+1}", f"T{gi+1}", f"GENE{gi+1}"
        gtf_lines.append(f'chr1\tsrc\texon\t{e1_s}\t{e1_e}\t.\t+\t.\tgene_id "{gid}"; transcript_id "{tid}"; gene_name "{gnm}";')
        gtf_lines.append(f'chr1\tsrc\texon\t{e2_s}\t{e2_e}\t.\t+\t.\tgene_id "{gid}"; transcript_id "{tid}"; gene_name "{gnm}";')
        genes.append(e1 + e2)

    fa = root / "genome.fa"
    gtf = root / "genes.gtf"
    r1 = root / "sample_R1.fastq.gz"
    r2 = root / "sample_R2.fastq.gz"
    fa.write_text(f">chr1\n{chrom}\n")
    gtf.write_text("\n".join(gtf_lines) + "\n")

    cbs = [rseq(16) for _ in range(12)]
    q1 = "I" * 28
    q2 = "I" * 90
    with gzip.open(r1, "wt") as f1, gzip.open(r2, "wt") as f2:
        for i in range(n_reads):
            cb = cbs[i % len(cbs)] if i < int(0.8 * n_reads) else rseq(16)
            umi = rseq(12)
            tx = genes[i % len(genes)]
            off = (i * 13) % (len(tx) - 90)
            seq2 = tx[off : off + 90]
            f1.write(f"@r{i}/1\n{cb}{umi}\n+\n{q1}\n")
            f2.write(f"@r{i}/2\n{seq2}\n+\n{q2}\n")
    return {"fa": fa, "gtf": gtf, "r1": r1, "r2": r2}


def test_readme_quickstart_snippets_execute_cleanly(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    readme_path = Path(__file__).resolve().parents[1] / "README.md"
    text = readme_path.read_text(encoding="utf-8")
    py_blocks = re.findall(r"```python\n(.*?)```", text, flags=re.S)
    sh_blocks = re.findall(r"```bash\n(.*?)```", text, flags=re.S)
    assert py_blocks, "README.md must contain a Python Quick Start block"
    assert sh_blocks, "README.md must contain bash Quick Start blocks"

    _make_mini_dataset(tmp_path, n_reads=1000)
    monkeypatch.chdir(tmp_path)

    # Provide a lightweight stub only if meniscus is not installed in the test venv
    try:
        import meniscus  # noqa: F401
    except ImportError:
        fake_mod = types.ModuleType("meniscus")

        class _StubMeniscus:
            def fit_transform(self, adata):
                return adata

        fake_mod.Meniscus = _StubMeniscus
        monkeypatch.setitem(sys.modules, "meniscus", fake_mod)

    for block in py_blocks:
        ns: dict = {}
        exec(compile(block.replace("n_threads=16", "n_threads=2"), str(readme_path), "exec"), ns, ns)
        assert "adata" in ns and ns["adata"].n_obs > 0 and ns["adata"].n_vars == 6

    env = dict(os.environ)
    env["PYTHONPATH"] = str(Path(__file__).resolve().parents[1] / "src") + (
        os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else ""
    )
    ran_cmds = 0
    for block in sh_blocks:
        for raw_line in block.splitlines():
            line = raw_line.strip()
            if not line or line.startswith("#") or line.startswith("pip install"):
                continue
            argv = shlex.split(line)
            assert argv[0] == "vernier"
            cmd = [sys.executable, "-m", "vernier.cli"] + [
                ("2" if (i > 0 and argv[i - 1] == "-t" and a == "16") else a)
                for i, a in enumerate(argv[1:])
            ]
            p = subprocess.run(cmd, cwd=str(tmp_path), env=env, capture_output=True, text=True)
            assert p.returncode == 0, f"README CLI failed ({line}):\nSTDOUT:\n{p.stdout}\nSTDERR:\n{p.stderr}"
            ran_cmds += 1
    assert ran_cmds >= 4
    assert (tmp_path / "genome.vidx").is_file()
    assert (tmp_path / "counts.h5ad").is_file()
    assert (tmp_path / "called.h5ad").is_file()


def test_cli_short_aliases_work_end_to_end(tmp_path: Path):
    _make_mini_dataset(tmp_path, n_reads=600)
    env = dict(os.environ)
    env["PYTHONPATH"] = str(Path(__file__).resolve().parents[1] / "src") + (
        os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else ""
    )
    idx = tmp_path / "short.vidx"
    out = tmp_path / "short.h5ad"
    p1 = subprocess.run(
        [sys.executable, "-m", "vernier.cli", "index", "-g", str(tmp_path / "genome.fa"),
         "-a", str(tmp_path / "genes.gtf"), "-o", str(idx), "-t", "2"],
        env=env, capture_output=True, text=True,
    )
    assert p1.returncode == 0, p1.stderr
    p2 = subprocess.run(
        [sys.executable, "-m", "vernier.cli", "probe", "-1", str(tmp_path / "sample_R1.fastq.gz"),
         "-2", str(tmp_path / "sample_R2.fastq.gz")],
        env=env, capture_output=True, text=True,
    )
    assert p2.returncode == 0, p2.stderr
    p3 = subprocess.run(
        [sys.executable, "-m", "vernier.cli", "map", "-x", str(idx),
         "-1", str(tmp_path / "sample_R1.fastq.gz"), "-2", str(tmp_path / "sample_R2.fastq.gz"),
         "-o", str(out), "-t", "2"],
        env=env, capture_output=True, text=True,
    )
    assert p3.returncode == 0, p3.stderr
    assert out.is_file()
