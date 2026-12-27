"""Regression tests for Bet B + v0.9.4 R3 invariants: align() exactness under early brk and parse() same_as path compression."""
from __future__ import annotations

import subprocess
from pathlib import Path


def _compile_and_run(tmp_path: Path, name: str, cpp: str, repo_root: Path) -> str:
    src = tmp_path / f"{name}.cpp"
    exe = tmp_path / name
    src.write_text(cpp)
    rc = subprocess.run(
        ["g++", "-O2", "-std=c++20", "-Wall", "-Wextra", "-Werror", "-fopenmp", f"-I{repo_root}/src/vernier/_native", str(src), "-o", str(exe)],
        capture_output=True, text=True,
    )
    assert rc.returncode == 0, f"Compile {name} failed:\n{rc.stderr[-1500:]}"
    rr = subprocess.run([str(exe)], capture_output=True, text=True, timeout=180)
    assert rr.returncode == 0, f"Run {name} failed (rc={rr.returncode}):\nSTDOUT:\n{rr.stdout}\nSTDERR:\n{rr.stderr}"
    return rr.stdout


def test_betb_align_exact_under_early_brk(tmp_path: Path):
    """LinkedLayout::align() fast-path must match align_plain even under early break brk."""
    repo_root = Path(__file__).resolve().parent.parent
    cpp = r"""
#include <cmath>
#include <iostream>
#include <vector>
#include "vernier_linked.hpp"
using namespace vernier;
int main() {
    LinkedLayout lk; lk.T = 60; lk.J = 8;
    lk.stay = float(std::log2(0.89)); lk.ins = float(std::log2(0.005));
    lk.del = float(std::log2(0.005)); lk.brk = float(std::log2(0.10));
    lk.consensus = std::string(20, 'A') + std::string(40, 'N');
    lk.cls.assign(60, 0);
    lk.start.assign(17, -12.0f); lk.start[8] = -0.05f;
    lk.lod.assign(60, {});
    for (int j = 0; j < 20; ++j) {
        lk.lod[size_t(j)].fill(-3.0f);
        for (int p = 0; p < 5; ++p) lk.lod[size_t(j)][size_t(5 * p + (j & 3))] = 1.95f;
    }
    lk.finish_profile();
    std::vector<uint8_t> seq(60, 0);
    for (int j = 0; j < 20; ++j) seq[size_t(j)] = uint8_t(j & 3);
    LinkedLayout::Work w1, w2;
    w2.at.assign(60, -1); w2.tb.assign(60 * 17, 0);
    w2.two.resize(60); for (int i = 0; i < 60; ++i) w2.two[size_t(i)] = LinkedLayout::both(seq.data(), i);
    double sv = lk.align(seq.data(), 60, w1);
    double sp = lk.align_plain(w2.two.data(), 60, w2) - double(lk.placements);
    if (std::fabs(sv - sp) > 1e-4 || w1.at != w2.at) {
        std::cerr << "FAIL early_brk sv=" << sv << " sp=" << sp << "\n"; return 1;
    }
    return 0;
}
"""
    _compile_and_run(tmp_path, "chk_betb_brk", cpp, repo_root)


def test_betb_parse_path_compresses_same_as_chains(tmp_path: Path):
    """LinkedLayout::parse must reject cycles and path-compress acyclic multi-hop same_as chains (2 -> 1 -> 0 becomes 2 -> 0)."""
    repo_root = Path(__file__).resolve().parent.parent
    cpp = r"""
#include <cmath>
#include <iostream>
#include <string>
#include <vector>
#include "vernier_linked.hpp"
using namespace vernier;
int main() {
    LinkedLayout lk; lk.T = 16; lk.J = 2;
    lk.stay = float(std::log2(0.97)); lk.ins = float(std::log2(0.01));
    lk.del = float(std::log2(0.01)); lk.brk = float(std::log2(0.01));
    lk.err = 0.01; lk.indel = 0.01;
    for (int a = 0; a < 4; ++a) for (int b = 0; b < 4; ++b) lk.sub[a][b] = (a == b) ? 0.97 : 0.01;
    lk.ua = 0; lk.ub = 0; lk.cls.assign(16, 0); lk.consensus = std::string(16, 'A');
    lk.start.assign(5, -2.0f); lk.start[2] = -0.1f;
    lk.lod.assign(16, {}); for (int j = 0; j < 16; ++j) lk.lod[size_t(j)].fill(0.0f);
    lk.finish_profile();
    lk.parts.resize(1); lk.parts[0].a = 0; lk.parts[0].b = 4;
    lk.parts[0].wells = {{"AAAA", 100.0, -1}, {"CCCC", 50.0, 0}, {"GGGG", 25.0, 1}};
    std::string dumped = lk.dump();
    LinkedLayout out;
    if (!out.parse(dumped)) { std::cerr << "FAIL parse valid chain\n"; return 1; }
    if (out.parts[0].wells[2].same_as != 0 || out.parts[0].wells[1].same_as != 0 || out.parts[0].wells[0].same_as != -1) {
        std::cerr << "FAIL not path-compressed: " << out.parts[0].wells[2].same_as << "\n"; return 2;
    }
    return 0;
}
"""
    _compile_and_run(tmp_path, "chk_betb_sa", cpp, repo_root)



def test_v100_merge_partners_canonical_well_order_invariant(tmp_path):
    """Permuting p.wells order must never flip the canonical merged twin-primer sequence ID."""
    src = r"""
#include <cassert>
#include <string>
#include <vector>
#include "vernier_linked.hpp"

int main() {
    auto seq_of = [](int idx) {
        std::string s = "AAAAAAAA";
        for (int k = 0; k < 4; ++k) s[size_t(k)] = "ACGT"[(idx >> (2 * k)) & 3];
        return s;
    };
    auto run_order = [&](const std::string& w0, const std::string& w1) -> std::string {
        vernier::LinkedLayout lk;
        lk.parts.resize(2);
        for (int c = 0; c < 60; ++c) lk.parts[0].wells.push_back({seq_of(c), 100.0, -1});
        lk.parts[1].wells.push_back({w0, 500.0, -1});
        lk.parts[1].wells.push_back({w1, 500.0, -1});
        for (int w = 0; w < 20; ++w) lk.parts[1].wells.push_back({seq_of(100 + w), 500.0, -1});
        std::vector<std::pair<std::vector<int>, double>> tc;
        for (int c = 0; c < 20; ++c) {
            tc.push_back({{c, 0}, 25.0});
            tc.push_back({{c, 1}, 25.0});
        }
        for (int c = 20; c < 60; ++c) tc.push_back({{c, 2 + (c % 20)}, 25.0});
        assert(lk.merge_partners_from_counts(tc));
        int r0 = lk.parts[1].wells[0].same_as >= 0 ? lk.parts[1].wells[0].same_as : 0;
        int r1 = lk.parts[1].wells[1].same_as >= 0 ? lk.parts[1].wells[1].same_as : 1;
        assert(r0 == r1);
        return lk.parts[1].wells[size_t(r0)].seq;
    };
    const std::string a = run_order("CCCCCCCC", "TTTTTTTT");
    const std::string b = run_order("TTTTTTTT", "CCCCCCCC");
    assert(a == b && a == "CCCCCCCC");
    return 0;
}
"""
    cpp = tmp_path / "check_partner_lex_order.cpp"
    exe = tmp_path / "check_partner_lex_order"
    cpp.write_text(src)
    inc = Path(__file__).resolve().parents[1] / "src" / "vernier" / "_native"
    subprocess.run(["g++", "-O2", "-std=c++20", "-Wall", "-Wextra", "-Werror", "-Wno-unknown-pragmas", f"-I{inc}", str(cpp), "-o", str(exe)], check=True)
    res = subprocess.run([str(exe)], capture_output=True, text=True)
    assert res.returncode == 0, res.stdout + res.stderr
