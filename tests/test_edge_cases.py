"""Repeats at the very start and end of a sequence, dominant cells with many copies of each molecule, reads without bases, and
source files that the oldest supported Python can read."""
from __future__ import annotations

import io
import os
import random
import shutil
import subprocess
import sys
import tokenize
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize("place", ["start", "end"])
def test_spliced_repeat_at_the_end_of_a_sequence(tmp_path: Path, place: str) -> None:
    """Copies of a spliced gene are aligned once and moved to one another. The first copy may lie 5 bases from the end of its
    sequence, closer than what is compared around an exon."""
    rng = random.Random(5)
    rdna = lambda n: "".join(rng.choices("ACGT", k=n))
    exon1, exon2 = rdna(52) + "CAG", "G" + rdna(54)
    gene = exon1 + "GTAAGT" + rdna(100) + "TTTTTTTTTTTCAG" + exon2
    size, starts = 35000, [5, 5000, 10000, 15000, 20000, 25000]
    if place == "end":
        starts = [size - s - len(gene) for s in starts]
    seq = list(rdna(size))
    for s in starts:
        seq[s : s + len(gene)] = gene
    (tmp_path / "g.fa").write_text(">chr1\n" + "".join(seq) + "\n>chr2\n" + rdna(5000) + "\n")
    lines = []
    for i, s in enumerate(starts):
        for a, b in ((s, s + 55), (s + len(gene) - 55, s + len(gene))):
            lines.append(f'chr1\ts\texon\t{a + 1}\t{b}\t.\t+\t.\tgene_id "G{i}"; transcript_id "T{i}"; gene_name "G{i}";\n')
    (tmp_path / "g.gtf").write_text("".join(lines))
    cells = [rdna(16) for _ in range(4)]
    with open(tmp_path / "1.fq", "w") as f1, open(tmp_path / "2.fq", "w") as f2:
        for i in range(200):
            f1.write(f"@{i}\n{rng.choice(cells)}{rdna(12)}\n+\n{'I' * 28}\n")
            f2.write(f"@{i}\n{exon1 + exon2}\n+\n{'I' * 110}\n")
    code = (
        "import sys; from vernier import ChemistrySpec, Vernier\n"
        "d = sys.argv[1]; v = Vernier.from_reference(d + '/g.fa', d + '/g.gtf', n_threads=2)\n"
        "ch = ChemistrySpec(mode='paired', cb_stream=0, cb_spans=((0, 16),), umi_span=(16, 28), strand='forward')\n"
        "print('molecules', round(float(v.map_and_quantify([d + '/1.fq', d + '/2.fq'], chemistry=ch).X.sum())))\n"
    )
    p = subprocess.run([sys.executable, "-W", "ignore", "-c", code, str(tmp_path)], capture_output=True, text=True, env={**os.environ, "PYTHONPATH": os.pathsep.join(sys.path)})
    assert p.returncode == 0, (p.returncode, p.stderr[-600:])
    assert "molecules 200" in p.stdout


@pytest.mark.parametrize("compiler", ["g++", "clang++"])
def test_edge_cases_under_sanitizers(tmp_path: Path, compiler: str) -> None:
    """Copies made by PCR do not turn a dominant cell into a linker, a stretch without bases divides by nothing, and only a read
    that shows the A of a genomic tract is held to be the start of a tail."""
    native = ROOT / "src/vernier/_native"
    if not native.is_dir() or not shutil.which(compiler):
        pytest.skip("needs the sources and " + compiler)
    checks = "address,undefined,float-divide-by-zero,float-cast-overflow"
    exe = tmp_path / "edge"
    subprocess.run([compiler, "-O1", "-g", "-std=c++20", "-ffp-contract=off", "-Wall", "-Wextra", "-Werror", "-Wno-unknown-pragmas", f"-fsanitize={checks}", "-fno-sanitize-recover=all",
                    f"-I{native}", str(ROOT / "tests/native/check_edge_cases.cpp"), "-o", str(exe), "-lz", "-ldl"], check=True)
    p = subprocess.run([str(exe), str(tmp_path)], capture_output=True, text=True, env={**os.environ, "ASAN_OPTIONS": "detect_leaks=0"})
    assert p.returncode == 0, p.stdout[-1500:] + p.stderr[-1500:]


def _needs_python_312(source: str) -> list[int]:
    """Lines on which the braces of an f-string hold the quotes of that f-string, or a backslash: errors before Python 3.12."""
    if sys.version_info < (3, 12):
        compile(source, "source", "exec")                     # this Python refuses them by itself
        return []
    lines, around = [], []
    for t in tokenize.generate_tokens(io.StringIO(source).readline):
        start = t.type == tokenize.FSTRING_START
        inside = around if start or t.type == tokenize.STRING else (around[:-1] if t.type == tokenize.FSTRING_MIDDLE else [])
        if any(q in t.string or "\\" in t.string for q in inside):
            lines.append(t.start[0])
        if start:
            around.append(t.string.lstrip("rRbBfF"))
        elif t.type == tokenize.FSTRING_END:
            around.pop()
    return lines


def test_sources_are_valid_in_the_oldest_python_supported() -> None:
    if sys.version_info >= (3, 12):
        assert _needs_python_312("""x = f'{"it's"}'""") == _needs_python_312("""x = f"{d["k"]}" """) == [1]
        assert _needs_python_312("""x = f"{d['k']} it's" """) == []
    files = [p for d in ("src/vernier", "benchmarks", "tests", "figures") for p in sorted((ROOT / d).glob("*.py"))]
    assert files
    assert {str(p.relative_to(ROOT)): bad for p in files if (bad := _needs_python_312(p.read_text(encoding="utf-8")))} == {}
