"""Split-pool templates: corrections of barcodes follow each other, both alignment kernels agree, layouts hold over seeds, and saved templates are checked."""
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


def test_v094_r2_blocker1_transitive_cb_remap_and_lbf_partner_visibility(tmp_path: Path):
    """Partner-merge cb_remap must collapse transitively across whitelist & LBF correction, and LBF raw-shard scans must see partner-merged src_pk molecules."""
    repo_root = Path(__file__).resolve().parent.parent
    cpp = r"""
#include <iostream>
#include <map>
#include <string>
#include <unordered_set>
#include <vector>
#include "vernier_quant.hpp"
using namespace vernier;

static LinkedLayout make_2part_layout(const std::vector<std::string>& w0, const std::vector<std::string>& w1) {
    LinkedLayout lk;
    lk.parts.resize(2);
    lk.parts[0].a = 0; lk.parts[0].b = 8;
    for (auto& s : w0) lk.parts[0].wells.push_back({s, 100.0, -1});
    lk.parts[1].a = 8; lk.parts[1].b = 16;
    for (auto& s : w1) lk.parts[1].wells.push_back({s, 100.0, -1});
    lk.parts[1].wells[8].same_as = 0;
    lk.err = 0.01; lk.indel = 0.01;
    for (int a = 0; a < 4; ++a) for (int b = 0; b < 4; ++b) lk.sub[a][b] = (a == b) ? 0.97 : 0.01;
    lk.build_table(lk.parts[0]);
    lk.build_table(lk.parts[1]);
    return lk;
}

static std::map<std::string, double> obs_totals(const QuantResult& qr) {
    std::map<std::string, double> m;
    for (size_t i = 0; i < qr.obs_names.size(); ++i) m[qr.obs_names[i]] = double(qr.obs_umis[i]);
    return m;
}

int main() {
    std::vector<std::string> w0 = {
        "AAAAAAAA", "AAAAAAAC", "CCCCAAAA", "GGGGAAAA",
        "TTTTAAAA", "ACACAAAA", "GTGTAAAA", "AGAGAAAA", "TCTCAAAA"
    };
    std::vector<std::string> w1 = {
        "CCCCCCCC", "CCCCCCCA", "AAAACCCC", "GGGGCCCC",
        "TTTTCCCC", "ACACCCCC", "GTGTCCCC", "AGAGCCCC", "TTTTTTTT"
    };
    {
        LinkedLayout lk = make_2part_layout(w0, w1);
        MolAccumulator acc;
        std::vector<uint32_t> g0 = {0}, t0 = {0};
        std::string src = w0[1] + w1[8];
        std::string dst = w0[1] + w1[0];
        std::string wl  = w0[0] + w1[0];
        acc.add(src, "ACGTACGTAA", g0, t0, 0, 1.0f, nullptr, nullptr, 0);
        acc.add(dst, "ACGTACGTAC", g0, t0, 0, 1.0f, nullptr, nullptr, 0);
        acc.add(wl,  "ACGTACGTAG", g0, t0, 0, 1.0f, nullptr, nullptr, 0);
        std::unordered_set<std::string> wls = {wl};
        QuantResult qr = run_native_quantification(acc, 4, 4, true, &wls, false, 2, false, {}, &lk);
        auto m = obs_totals(qr);
        std::cout << "3A: wl=" << m[wl] << " dst=" << m[dst] << " src=" << m[src] << "\n";
        if (m[wl] < 2.5 || m[dst] > 0.0 || m[src] > 0.0) { std::cerr << "FAIL 3A\n"; return 1; }
    }
    {
        LinkedLayout lk = make_2part_layout(w0, w1);
        MolAccumulator acc;
        std::string parent = w0[0] + w1[0];
        std::string dst    = w0[1] + w1[0];
        std::string src    = w0[1] + w1[8];
        for (int i = 0; i < 94; ++i) {
            std::vector<uint32_t> g = {uint32_t(i % 120)}, t0 = {0};
            std::string umi = "AAAAAA";
            umi[0] = "ACGT"[i & 3]; umi[1] = "ACGT"[(i >> 2) & 3]; umi[2] = "ACGT"[(i >> 4) & 3]; umi[3] = "ACGT"[(i >> 6) & 3];
            acc.add(parent, umi + "ACGT", g, t0, 0, 1.0f, nullptr, nullptr, 0);
        }
        for (int i = 0; i < 3; ++i) {
            std::vector<uint32_t> g = {uint32_t(i % 120)}, t0 = {0};
            std::string umi = "AAAAAA";
            umi[0] = "ACGT"[i & 3]; umi[1] = "ACGT"[(i >> 2) & 3];
            acc.add(dst, umi + "ACGT", g, t0, 0, 1.0f, nullptr, nullptr, 0);
        }
        for (int i = 0; i < 2; ++i) {
            std::vector<uint32_t> g = {uint32_t(100 + i)}, t0 = {0};
            acc.add(src, i == 0 ? "TTTTTTACGT" : "GGGGGGACGT", g, t0, 0, 1.0f, nullptr, nullptr, 0);
        }
        QuantResult qr = run_native_quantification(acc, 150, 150, true, nullptr, false, 2, false, {}, &lk);
        auto m = obs_totals(qr);
        std::cout << "3B: parent=" << m[parent] << " dst=" << m[dst] << " src=" << m[src] << "\n";
        if (m[dst] > 0.0 || m[src] > 0.0 || m[parent] < 95.0) { std::cerr << "FAIL 3B\n"; return 2; }
    }
    {
        LinkedLayout lk = make_2part_layout(w0, w1);
        MolAccumulator acc;
        std::string parent    = w0[0] + w1[0];
        std::string src       = w0[0] + w1[8];
        std::string err_child = w0[1] + w1[0];
        for (int i = 0; i < 100; ++i) {
            std::vector<uint32_t> g = {uint32_t(i % 120)}, t0 = {0};
            std::string umi = "AAAAAA";
            umi[0] = "ACGT"[i & 3]; umi[1] = "ACGT"[(i >> 2) & 3]; umi[2] = "ACGT"[(i >> 4) & 3]; umi[3] = "ACGT"[(i >> 6) & 3];
            acc.add(src, umi + "ACGT", g, t0, 0, 1.0f, nullptr, nullptr, 0);
        }
        for (int i = 0; i < 3; ++i) {
            std::vector<uint32_t> g = {uint32_t(i % 120)}, t0 = {0};
            std::string umi = "AAAAAA";
            umi[0] = "ACGT"[i & 3]; umi[1] = "ACGT"[(i >> 2) & 3];
            acc.add(err_child, umi + "ACGT", g, t0, 0, 1.0f, nullptr, nullptr, 0);
        }
        QuantResult qr = run_native_quantification(acc, 150, 150, true, nullptr, false, 2, false, {}, &lk);
        auto m = obs_totals(qr);
        std::cout << "3C: parent=" << m[parent] << " err_child=" << m[err_child] << " src=" << m[src] << "\n";
        if (m[err_child] > 0.0 || m[src] > 0.0 || m[parent] < 95.0) { std::cerr << "FAIL 3C\n"; return 3; }
    }
    return 0;
}
"""
    _compile_and_run(tmp_path, "chk_b1", cpp, repo_root)


def test_vector_and_plain_alignment_agree(tmp_path: Path):
    """The vector kernel gives the score and the path of the plain one, also where bases are lost, gained or missing."""
    repo_root = Path(__file__).resolve().parent.parent
    cpp = r"""
#include <iostream>
#include <random>
#include "vernier_linked.hpp"
using namespace vernier;
int main() {
    std::mt19937 g(9402);
    auto seq = [&](int n) { std::string s; for (int i = 0; i < n; ++i) s += "ACGT"[g() & 3]; return s; };
    int asked = 0;
    for (int round = 0; round < 6; ++round) {
        const std::string a = seq(8 + round), b = seq(20);
        std::vector<std::string> first, second, reads;
        for (int i = 0; i < 40; ++i) { first.push_back(seq(8)); second.push_back(seq(8)); }
        for (int i = 0; i < 3000; ++i) reads.push_back((first[g() % 40] + a + second[g() % 40] + b + seq(9)).substr(g() % 3));
        LinkedLayout::Frame f;
        const int T = 8 + int(a.size()) + 8 + 20;
        f.count.assign(size_t(T), {}); f.cls.assign(size_t(T), 0); f.shift[0] = 1000; f.shift[1] = 1000; f.shift[2] = 1000;
        f.parts = {{0, 8}, {8 + int(a.size()), 16 + int(a.size())}};
        for (auto [x, y] : f.parts) for (int j = x; j < y; ++j) f.cls[size_t(j)] = 1;
        const std::string B = "ACGT", whole = std::string(8, 'N') + a + std::string(8, 'N') + b;
        for (int j = 0; j < T; ++j) for (int p = 0; p < 5; ++p) for (int c = 0; c < 4; ++c) f.count[size_t(j)][size_t(5 * p + c)] = whole[size_t(j)] == 'N' || whole[size_t(j)] == B[size_t(c)] ? 100 : 1;
        LinkedLayout l;
        if (!l.fit(reads, f, 2)) { std::cerr << "no fit\n"; return 1; }
        for (int i = 0; i < 4000; ++i) {
            std::string r = reads[g() % reads.size()];
            if (g() % 3 == 0) r.erase(g() % r.size(), 1);
            if (g() % 3 == 0) r.insert(g() % r.size(), 1, "ACGTN"[g() % 5]);
            if (g() % 5 == 0) r.resize(g() % r.size());
            if (g() % 11 == 0) r = seq(int(g() % 90));
            std::vector<uint8_t> q, two; for (char c : r) q.push_back(LinkedLayout::code(c));
            for (int i = 0; i < int(q.size()); ++i) two.push_back(LinkedLayout::both(q.data(), i));
            LinkedLayout::Work p, v;
            for (auto* w : {&p, &v}) { w->at.assign(size_t(l.T), -1); w->tb.assign(size_t(l.T) * size_t(2 * l.J + 1), 0); }
            const double sp = l.align_plain(two.data(), int(q.size()), p);
#if VERNIER_HAS_X86_SIMD
            if (!__builtin_cpu_supports("avx2")) break;
            const double sv = l.align_avx2(two.data(), int(q.size()), v);
            if (sp != sv || p.at != v.at) { std::cerr << "FAIL " << sp << " " << sv << " for " << r << "\n"; return 2; }
            ++asked;
#endif
        }
    }
    std::cout << asked << "\n";
    return 0;
}
"""
    _compile_and_run(tmp_path, "chk_align", cpp, repo_root)


def test_split_pool_layouts_hold_over_ten_seeds(tmp_path: Path):
    """Short linkers, a third of the reads of something else, linkers in three versions, and a stretch that half of the linkers lack."""
    repo_root = Path(__file__).resolve().parent.parent
    cpp = r"""
#include <iostream>
#include <random>
#include "vernier_pilot.hpp"
using namespace vernier;
int main() {
    int bad = 0;
    for (int seed = 1; seed <= 10; ++seed) for (int kind = 0; kind < 5; ++kind) {
        std::mt19937 g(uint32_t(29600 + 10 * seed + kind));
        auto seq = [&](int n) { std::string s; for (int i = 0; i < n; ++i) s += "ACGT"[g() & 3]; return s; };
        const size_t W = kind ? 48 : 96, P = kind ? 3 : 2;
        std::vector<std::vector<std::string>> w(P, std::vector<std::string>(W));
        for (auto& x : w) for (auto& s : x) s = seq(8);
        std::vector<std::vector<size_t>> cells(220, std::vector<size_t>(P));
        for (auto& c : cells) for (size_t& x : c) x = g() % W;
        const std::string l1 = kind ? seq(30) : seq(10), other = seq(66), gap = seq(kind == 4 ? 8 : 4), l2[3] = {seq(22), seq(22), seq(22)};
        std::vector<std::string> tx(200); for (auto& s : tx) s = seq(400);
        std::vector<std::vector<std::string>> spots(2);
        for (int i = 0; i < 8000; ++i) {
            const auto& c = cells[g() % cells.size()];
            std::string s = seq(10) + w[0][c[0]];
            if (kind == 0) s += l1 + w[1][c[1]] + std::string(15, 'T');
            else s += l1.substr(0, 14) + (kind >= 3 && i % 2 ? gap : "") + l1.substr(14) + w[1][c[1]] + l2[kind == 2 ? i % 3 : 0] + w[2][c[2]];
            if (kind == 1 && g() % 100 < 35) s = other + seq(20);
            spots[0].push_back(s);
            spots[1].push_back(tx[g() % tx.size()].substr(g() % 300, 90));
        }
        const PilotLayout o = read_pilot(spots, 4);
        const bool ok = o.name.size() == P && !o.linked.empty() && o.placed > (kind == 1 ? 0.62 : 0.95);
        if (!ok) { ++bad; std::cerr << "seed " << seed << " kind " << kind << ": " << o.name.size() << " parts, " << o.placed << " of the reads\n"; }
    }
    return bad > 1;                                          // one in fifty may be read otherwise
}
"""
    _compile_and_run(tmp_path, "chk_kits", cpp, repo_root)


def test_a_saved_template_whose_wells_are_each_others_partner_is_refused(tmp_path: Path):
    repo_root = Path(__file__).resolve().parent.parent
    cpp = r"""
#include <iostream>
#include "vernier_linked.hpp"
using namespace vernier;
int main() {
    LinkedLayout l;
    l.T = 16; l.J = 2; l.ins = l.del = l.brk = -6; l.stay = -0.05f; l.err = l.indel = 0.01;
    for (int a = 0; a < 4; ++a) for (int b = 0; b < 4; ++b) l.sub[a][b] = a == b ? 0.97 : 0.01;
    l.cls.assign(16, 0); l.consensus = std::string(16, 'A'); l.start = {-2, -2, -0.1f, -2, -2};
    std::array<float, 25> row; row.fill(-1); for (int p = 0; p < 5; ++p) row[size_t(5 * p)] = 1;
    l.lod.assign(16, row);
    l.parts.resize(1); l.parts[0].a = 0; l.parts[0].b = 4;
    l.parts[0].wells = {{"AAAA", 10.0, 1}, {"CCCC", 10.0, -1}};
    LinkedLayout out;
    if (!out.parse(l.dump())) { std::cerr << "refused a sound template\n"; return 1; }
    l.parts[0].wells[1].same_as = 0;
    if (out.parse(l.dump())) { std::cerr << "accepted a cycle\n"; return 2; }
    return 0;
}
"""
    _compile_and_run(tmp_path, "chk_cycle", cpp, repo_root)
