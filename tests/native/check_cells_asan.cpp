// The cell caller (vernier_cells.hpp) under sanitizers: matrices as hostile as they come, then every regime of library. Built with
//   -fsanitize=address,undefined,float-divide-by-zero -fno-sanitize-recover=all -ftrivial-auto-var-init=pattern
// so that an access out of bounds, an undefined operation, a division by zero or a value never set ends the run. Every chance must be a number from 0 to 1.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
#include "vernier_cells.hpp"

using namespace vernier::cells;
using Composition = std::vector<double>;

#define CHECK(ok, ...) do { if (!(ok)) { std::fprintf(stderr, "check_cells_asan.cpp:%d: ", __LINE__); std::fprintf(stderr, __VA_ARGS__); std::fputc('\n', stderr); std::exit(1); } } while (0)

struct Library {
    std::vector<int64_t> ptr{0};
    std::vector<int32_t> idx;
    std::vector<float> val;
    int F = 0;
    std::vector<int64_t> part{0};                        // where each group of barcodes ends

    void add(std::mt19937_64& rng, const Composition& p, double depth, double sigma, int n) {      // n barcodes of about `depth` molecules
        F = int(p.size());
        std::vector<double> cdf(p.size());
        double s = 0;
        for (size_t f = 0; f < p.size(); ++f) cdf[f] = s += p[f];
        std::normal_distribution<double> z;
        std::uniform_real_distribution<double> u(0, s);
        std::vector<int> c(p.size());
        for (int i = 0; i < n; ++i) {
            const int N = std::max(1, int(std::lround(depth * std::exp(sigma * z(rng)))));
            std::fill(c.begin(), c.end(), 0);
            for (int k = 0; k < N; ++k) ++c[std::min(size_t(std::upper_bound(cdf.begin(), cdf.end(), u(rng)) - cdf.begin()), p.size() - 1)];
            for (int f = 0; f < F; ++f) if (c[f]) { idx.push_back(f); val.push_back(float(c[f])); }
            ptr.push_back(int64_t(idx.size()));
        }
        part.push_back(int64_t(ptr.size()) - 1);
    }
    // Barcodes called in every group
    std::vector<int> called(const char* what, double error = 0.01) const {
        const Calls r = call_cells({ptr.data(), idx.data(), val.data(), int64_t(ptr.size()) - 1, F}, nullptr, error, 4);
        CHECK(r.p_cell.size() + 1 == ptr.size(), "%s: %zu chances", what, r.p_cell.size());
        int64_t all = 0;
        for (float p : r.p_cell) { CHECK(std::isfinite(p) && p >= 0.0f && p <= 1.0f, "%s: chance %g", what, double(p)); all += p >= 0.5f; }
        CHECK(all == r.called, "%s: %lld calls, %lld counted", what, static_cast<long long>(r.called), static_cast<long long>(all));
        std::vector<int> c;
        for (size_t g = 1; g < part.size(); ++g) c.push_back(int(std::count_if(r.p_cell.begin() + part[g - 1], r.p_cell.begin() + part[g], [](float p) { return p >= 0.5f; })));
        return c;
    }
};

static Composition mix(const Composition& a, const Composition& b, double share_b) {
    Composition c(a.size());
    for (size_t f = 0; f < a.size(); ++f) c[f] = (1 - share_b) * a[f] + share_b * b[f];
    return c;
}
static Composition norm(Composition p) { double s = 0; for (double v : p) s += v; for (double& v : p) v /= s; return p; }
static Composition debris(std::mt19937_64& rng, int F) { std::gamma_distribution<double> g(0.3); Composition p(F); for (double& v : p) v = g(rng) + 1e-12; return norm(p); }
static std::vector<Composition> tissue(std::mt19937_64& rng, int F, int types, int enriched, double fold) {
    std::uniform_real_distribution<double> u(0, 1);
    Composition base(F);
    for (double& v : base) v = std::min(std::pow(1 - u(rng), -1 / 1.3) - 1, 10.0) + 0.02;
    std::vector<Composition> T;
    for (int t = 0; t < types; ++t) {
        Composition p = base;
        std::vector<int> f(F);
        for (int k = 0; k < F; ++k) f[k] = k;
        std::shuffle(f.begin(), f.end(), rng);
        for (int k = 0; k < enriched; ++k) p[f[k]] *= fold;
        T.push_back(norm(p));
    }
    return T;
}

int main() {
    const float nan = std::numeric_limits<float>::quiet_NaN(), inf = std::numeric_limits<float>::infinity();
    auto refused = [](auto run) { try { run(); } catch (const std::exception&) { return true; } return false; };
    {   // matrices that are none
        const int64_t good[3] = {0, 1, 2}, falls[3] = {0, 2, 1}, below[3] = {-1, 1, 2};
        const int32_t in[2] = {0, 1}, out[2] = {0, 999}, minus[2] = {0, -1};
        const float v[2] = {5, 5};
        const std::vector<std::string> one = {"AAAA"};
        CHECK(refused([&] { call_cells({good, out, v, 2, 10}, nullptr, 0.01, 2); }), "column past the end");
        CHECK(refused([&] { call_cells({good, minus, v, 2, 10}, nullptr, 0.01, 2); }), "column below zero");
        CHECK(refused([&] { call_cells({falls, in, v, 2, 10}, nullptr, 0.01, 2); }), "row that ends before it starts");
        CHECK(refused([&] { call_cells({below, in, v, 2, 10}, nullptr, 0.01, 2); }), "row that starts below zero");
        CHECK(refused([&] { call_cells({good, nullptr, nullptr, 2, 10}, nullptr, 0.01, 2); }), "no columns");
        CHECK(refused([&] { call_cells({good, in, v, 2, 10}, &one, 0.01, 2); }), "one name for two rows");
        for (double e : {0.0, 1.0, -1.0, double(nan), double(inf)}) CHECK(refused([&] { call_cells({good, in, v, 2, 10}, nullptr, e, 2); }), "error %g", e);
        CHECK(call_cells({good, in, v, 0, 10}, nullptr, 0.01, 2).p_cell.empty(), "no rows");
        CHECK(call_cells({good, in, v, 2, 0}, nullptr, 0.01, 2).p_cell.size() == 2, "no columns at all");
        CHECK(sure_columns(60000) == 180000 && refused([] { sure_columns(715827883u); }), "three columns a gene");
    }
    {   // values that are none, features listed twice or out of order, values past any count
        const std::vector<int64_t> ptr = {0, 4, 6, 8, 10, 12, 13, 14, 15, 16, 17};
        const std::vector<int32_t> idx = {2, 2, 0, 1, 1, 0, 0, 1, 0, 1, 0, 0, 1, 0, 1, 0, 1};
        const std::vector<float> val = {0.6f, 0.6f, nan, inf, 1, 1, 1, 1, -4, 1, 3e38f, 3e38f, 1e38f, 1e10f, 1e10f, 2e10f, 1e-30f};
        const Calls r = call_cells({ptr.data(), idx.data(), val.data(), int64_t(ptr.size()) - 1, 5}, nullptr, 0.01, 2);
        for (float p : r.p_cell) CHECK(std::isfinite(p) && p >= 0 && p <= 1, "chance %g", double(p));
    }
    for (int seed = 0; seed < 4; ++seed) {   // counts as an EM leaves them, down to traces, some features having nothing else; as logarithms; and only which features were seen
        std::mt19937_64 rng(50 + seed);
        const auto T = tissue(rng, 300, 3, 30, 12);
        std::uniform_real_distribution<double> u(0, 1);
        Library a; a.add(rng, mix(T[0], T[1], 0.5), 1, 0, 3000); a.add(rng, mix(T[0], T[1], 0.5), 40, 0.3, 800); for (const auto& t : T) a.add(rng, t, 900, 0.3, 60);
        for (size_t i = 0; i + 1 < a.ptr.size(); ++i) {
            double s = 0;
            for (int64_t k = a.ptr[i]; k < a.ptr[i + 1]; ++k) s += a.val[k];
            for (int64_t k = a.ptr[i]; k < a.ptr[i + 1]; ++k) {
                float& v = a.val[k];
                v = seed == 0 ? a.idx[k] % 7 == 0 || u(rng) < 0.1 ? float(std::pow(10, -12 * u(rng))) : v : seed == 1 ? v / 3 : seed == 2 ? float(std::log1p(v * 1e4 / s)) : 1.0f;
            }
        }
        const auto c = a.called("traces, thirds, logarithms, presence"); CHECK(c[0] + c[1] == 0 && (seed == 1 || c[2] + c[3] + c[4] >= 170), "form %d: %d %d, %d %d %d", seed, c[0], c[1], c[2], c[3], c[4]);
    }
    {   // barcodes of one base over and over, of any length, with and without a lane number
        std::mt19937_64 rng(1);
        std::vector<std::string> names = {std::string(600, 'A'), std::string(16, 'T') + "-1", ""};
        for (int i = 3; i < 200; ++i) { std::string s(16, 'A'); for (char& c : s) c = "ACGT"[rng() & 3]; names.push_back(s + "-1"); }
        std::vector<uint8_t> active(names.size(), 1);
        const auto p = one_base(names, &active);
        for (float v : p) CHECK(std::isfinite(v) && v >= 0 && v <= 1, "one base: %g", double(v));
        CHECK(p[0] > 0.99f && p[1] > 0.99f && p[2] == 0, "one base: %g %g %g", double(p[0]), double(p[1]), double(p[2]));
        names.resize(1200, std::string(16, 'A')); active.resize(1200, 0);
        const auto q = one_base(names, &active);
        for (int i = 0; i < 200; ++i) CHECK(p[i] == q[i], "one base: empty rows change row %d", i);
    }
    const int F = 400;
    for (int seed = 0; seed < 2; ++seed) {
        std::mt19937_64 rng(100 + seed);
        const auto T = tissue(rng, F, 3, 40, 12);
        const Composition soup = mix(mix(T[0], T[1], 0.5), T[2], 1.0 / 3), waste = debris(rng, F);
        {   // libraries without cells
            Library a; a.add(rng, mix(soup, waste, 0.5), 1.4, 0.4, 5000); a.add(rng, soup, 40, 0.2, 3000); a.add(rng, soup, 200, 0.1, 60);
            for (int c : a.called("stray debris, empty droplets, deeper ones")) CHECK(c == 0, "debris: %d calls", c);
            Library b; b.add(rng, soup, 1, 0, 20000); b.add(rng, soup, 2, 0, 700); b.add(rng, soup, 3, 0, 70); b.add(rng, soup, 5, 0, 12);
            for (int c : b.called("stray barcodes alone")) CHECK(c == 0, "strays: %d calls", c);
            Library d; d.add(rng, soup, 18, 0.2, 2000);
            CHECK(d.called("one size, one composition")[0] == 0, "one size: calls");
            Library e; for (int k = 0; k < 12; ++k) e.add(rng, soup, std::exp2(k), 0.1, 60);
            for (int c : e.called("one composition at every depth")) CHECK(c == 0, "depth: %d calls", c);
        }
        {   // nothing but cells, and hardly an empty droplet
            Library a; for (const auto& t : T) a.add(rng, t, 1500, 0.2, 300);
            for (int c : a.called("cells of three types alone")) CHECK(c >= 297, "cells alone: %d of 300", c);
            Library b; b.add(rng, mix(T[0], waste, 0.2), 1500, 0.2, 1200); b.add(rng, waste, 25, 0.2, 90);
            const auto c = b.called("one type of cells, few empty droplets"); CHECK(c[0] >= 1188 && c[1] == 0, "heavily loaded: %d, %d", c[0], c[1]);
        }
        for (int K : {1, 2, 3, 10, 16, 40}) for (int empties : {0, 1500}) {      // giants
            Library a; for (const auto& t : T) a.add(rng, mix(t, soup, 0.1), 700, 0.2, 100);
            a.add(rng, mix(T[0], soup, 0.1), 20000, 0.15, K);
            if (empties) a.add(rng, soup, 25, 0.25, empties); else a.add(rng, soup, 1, 0, 600);
            const auto c = a.called("giants"); CHECK(c[0] + c[1] + c[2] >= 291 && c[3] == K && c[4] <= 2, "%d giants, %d empties: %d %d %d, %d, %d", K, empties, c[0], c[1], c[2], c[3], c[4]);
        }
        for (double foreign : {0.0, 0.01, 0.2, 0.5}) {      // large droplets of soup
            const Composition s = mix(mix(T[0], T[1], 0.5), waste, foreign);
            Library a; a.add(rng, T[0], 1500, 0.2, 50); a.add(rng, T[1], 1500, 0.2, 50); a.add(rng, s, 1500, 0.2, 300); a.add(rng, s, 40, 0.25, 1500);
            const auto c = a.called("large droplets of soup"); CHECK(c[0] + c[1] >= 97 && c[2] == 0 && c[3] == 0, "foreign %g: %d %d, %d, %d", foreign, c[0], c[1], c[2], c[3]);
        }
        {   // small cells: alone; below large droplets of a soup a little unlike the small ones'
            Library a; a.add(rng, T[0], 70, 0.2, 200); a.add(rng, T[1], 90, 0.2, 200); a.called("small cells alone");
            Composition top = soup; for (int f = 0; f < 3; ++f) top[f] *= 1.2;
            const Composition small = mix(soup, waste, 0.9);
            Library b; b.add(rng, norm(top), 5000, 0.1, 120); b.add(rng, small, 600, 0.1, 70); b.add(rng, mix(small, T[2], 0.35), 650, 0.1, 30); b.add(rng, soup, 120, 0.2, 2000); b.add(rng, soup, 1, 0, 6000);
            const auto c = b.called("small cells below large soup"); CHECK(c[1] + c[2] >= 95 && c[3] == 0 && c[4] == 0, "small cells below large soup: %d %d, %d, %d", c[1], c[2], c[3], c[4]);
        }
        for (int n : {1, 2, 3, 7}) for (double d : {1.0, 2.0, 50.0, 3000.0}) { Library a; a.add(rng, soup, d, 0.1, n); a.called("a handful of barcodes"); }
        {   // one feature; every barcode the same
            Library a; a.add(rng, Composition{1.0}, 30, 0.3, 50); a.called("one feature");
            Library b; b.F = 3; for (int i = 0; i < 40; ++i) { b.idx.push_back(1); b.val.push_back(9); b.ptr.push_back(i + 1); } b.part.push_back(40); b.called("equal barcodes");
        }
    }
    {   // High-depth rare-feature blend() overflow guard (must not trigger UBSan int64 overflow or call pure-soup droplets)
        std::vector<int64_t> ptr{0};
        std::vector<int32_t> idx;
        std::vector<float> val;
        auto push_row = [&](std::initializer_list<std::pair<int32_t, float>> items) {
            for (const auto& [col, v] : items) { idx.push_back(col); val.push_back(v); }
            ptr.push_back(int64_t(idx.size()));
        };
        for (int i = 0; i < 2000; ++i) push_row({{0, 25.0f + float((i % 3) - 1)}, {3, 15.0f}, {4, 10.0f - float((i % 3) - 1)}});
        for (int i = 0; i < 200; ++i) push_row({{1, 5000000.0f + float((i % 3) - 1)}, {5, 3000000.0f}, {6, 2000000.0f - float((i % 3) - 1)}});
        push_row({{0, 5000000.0f}, {1, 1.0e-5f}, {3, 3000000.0f}, {4, 2000000.0f}});
        for (int i = 1; i < 200; ++i) push_row({{0, 5000000.0f + float((i % 3) - 1)}, {3, 3000000.0f}, {4, 2000000.0f - float((i % 3) - 1)}});
        const auto res = vernier::cells::call_cells(vernier::cells::Counts{ptr.data(), idx.data(), val.data(), 2400, 10}, nullptr, 0.01, 4);
        const auto& p = res.p_cell;
        int fp_soup = 0, tp_cell = 0;
        for (int i = 0; i < 2400; ++i) CHECK(std::isfinite(p[i]) && p[i] >= 0.0f && p[i] <= 1.0f, "blend overflow non-finite p[%d]=%g", i, p[i]);
        for (int i = 2000; i < 2200; ++i) tp_cell += (p[i] >= 0.5f);
        for (int i = 2200; i < 2400; ++i) fp_soup += (p[i] >= 0.5f);
        CHECK(tp_cell >= 195 && fp_soup == 0, "blend overflow guard: tp_cell=%d/200 fp_soup=%d/200", tp_cell, fp_soup);
    }
    {   // Multi-feature fixed-point variance normalization guard: 20,600 x 70 CSR (total=1.02e9, max_row_sum=3.33e6 < MOST, entries>=5e-6 > LEAST)
        // Must NEVER overflow int64_t in square/soups/types/of[i] and must NOT falsely call Type-2 pure-soup barcodes!
        const int n_empty = 20000, n_t1 = 300, n_t2 = 300, n_tot = n_empty + n_t1 + n_t2, F_sq = 70;
        std::vector<int64_t> ptr{0};
        std::vector<int32_t> idx;
        std::vector<float> val;
        ptr.reserve(size_t(n_tot) + 1);
        for (int i = 0; i < n_empty; ++i) {
            for (int f = 0; f < 10; ++f) { idx.push_back(f); val.push_back(5.0f + float((i + f) % 3) * 0.1f); }
            if (i == 0) { for (int f = 10; f < 60; ++f) { idx.push_back(f); val.push_back(5.0e-6f); } }
            ptr.push_back(int64_t(idx.size()));
        }
        for (int i = 0; i < n_t1; ++i) {
            for (int f = 10; f < 60; ++f) { idx.push_back(f); val.push_back(1200.0f + float((i + f) % 7)); }
            ptr.push_back(int64_t(idx.size()));
        }
        for (int i = 0; i < n_t2; ++i) {
            for (int f = 0; f < 10; ++f) { idx.push_back(f); val.push_back(333000.0f + float((i + f) % 11)); }
            ptr.push_back(int64_t(idx.size()));
        }
        const auto res = vernier::cells::call_cells(vernier::cells::Counts{ptr.data(), idx.data(), val.data(), n_tot, F_sq}, nullptr, 0.01, 4);
        int tp1 = 0, fp2 = 0;
        double sum_p2 = 0.0;
        for (int i = 0; i < n_tot; ++i) CHECK(std::isfinite(res.p_cell[i]) && res.p_cell[i] >= 0.0f && res.p_cell[i] <= 1.0f, "sq non-finite p[%d]=%g", i, res.p_cell[i]);
        for (int i = n_empty; i < n_empty + n_t1; ++i) tp1 += (res.p_cell[i] >= 0.5f);
        for (int i = n_empty + n_t1; i < n_tot; ++i) { fp2 += (res.p_cell[i] >= 0.5f); sum_p2 += res.p_cell[i]; }
        CHECK(tp1 == n_t1 && fp2 == 0 && (sum_p2 / n_t2) < 0.05, "square overflow guard: tp1=%d/%d fp2=%d/%d mean_p2=%.6f", tp1, n_t1, fp2, n_t2, sum_p2 / n_t2);
        // Verify exact gene-column permutation invariance on the same scaled accumulator!
        std::vector<int32_t> idx_rev(idx.size());
        for (size_t k = 0; k < idx.size(); ++k) idx_rev[k] = (F_sq - 1) - idx[k];
        const auto res_rev = vernier::cells::call_cells(vernier::cells::Counts{ptr.data(), idx_rev.data(), val.data(), n_tot, F_sq}, nullptr, 0.01, 4);
        for (int i = 0; i < n_tot; ++i) CHECK(res.p_cell[i] == res_rev.p_cell[i], "sq col-perm mismatch at %d: %g vs %g", i, res.p_cell[i], res_rev.p_cell[i]);
    }
    {   // Pure-integer 5,401 x 46 CSR: apart() loading normalization guard
        const int n_a = 2700, n_b = 2700, F_ap = 46;
        std::vector<int64_t> ptr{0};
        std::vector<int32_t> idx;
        std::vector<float> val;
        ptr.reserve(size_t(n_a + n_b + 2));
        for (int i = 0; i < n_a; ++i) {
            for (int f = 0; f < 36; ++f) { idx.push_back(f); val.push_back(f == 0 ? 103.0f : 102.0f); }
            ptr.push_back(int64_t(idx.size()));
        }
        for (int i = 0; i < n_b; ++i) {
            for (int f = 36; f < 46; ++f) { idx.push_back(f); val.push_back(f == 36 ? 369.0f : (f == 37 ? 371.0f : 370.0f)); }
            ptr.push_back(int64_t(idx.size()));
        }
        for (int f = 0; f < 36; ++f) { idx.push_back(f); val.push_back(f == 0 ? 70.0f : 69.0f); }
        ptr.push_back(int64_t(idx.size()));
        const auto res = vernier::cells::call_cells(vernier::cells::Counts{ptr.data(), idx.data(), val.data(), n_a + n_b + 1, F_ap}, nullptr, 0.01, 4);
        CHECK(res.p_cell.size() == size_t(n_a + n_b + 1), "apart size");
        for (float pv : res.p_cell) CHECK(std::isfinite(pv) && pv >= 0.0f && pv <= 1.0f, "apart finite");
    }
    {   // Direct blend() R.far normalization & non-negative clamp guard on tiny residual type counts
        const int F_bl = 50;
        vernier::cells::Vec S_bl(size_t(F_bl), 0.0), base_bl(size_t(F_bl), 1.0 / double(F_bl));
        for (int f = 0; f < 40; ++f) S_bl[size_t(f)] = 25.0;
        std::vector<vernier::cells::Type> T_bl(1);
        T_bl[0].X.feature.resize(size_t(F_bl));
        for (int f = 0; f < F_bl; ++f) T_bl[0].X.feature[size_t(f)] = f;
        T_bl[0].p.S.assign(size_t(F_bl), 0.0);
        for (int f = 0; f < 40; ++f) T_bl[0].p.S[size_t(f)] = 1e-10;
        T_bl[0].p.M = 1e12;
        T_bl[0].p.unseen = 1.0;
        const std::vector<uint8_t> on_bl(1, 1);
        const auto bl = vernier::cells::blend(S_bl, 1000.0, T_bl, on_bl, base_bl, 1e12);
        CHECK(std::isfinite(bl.far) && bl.far >= 0.0, "blend R.far finite & non-negative: %g", bl.far);
    }
    {   // All-zero (nnz == 0) matrix must NOT trigger 0/0 NaN in how_often()
        std::vector<int64_t> ptr(11, 0);
        std::vector<int32_t> idx;
        std::vector<float> val;
        const auto res = vernier::cells::call_cells(vernier::cells::Counts{ptr.data(), idx.data(), val.data(), 10, 5}, nullptr, 0.01, 2);
        CHECK(res.called == 0, "all-zero called=%lld", (long long)res.called);
        for (float pv : res.p_cell) CHECK(pv == 0.0f, "all-zero p=%g", pv);
    }
    std::puts("check_cells_asan: OK");
}
