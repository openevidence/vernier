// vernier_linked.hpp — barcodes built from several parts held together by constant linkers (split-pool ligation,
// multi-part beads, two-level indexing).
//
// A technical read is a noisy copy of one template. Which columns of the template name the cell or the molecule, and which are
// linker, is read by vernier_layout.hpp from reads that lie in step. Here each column gets the chance of each base given the
// one before it, as there, so that a linker that comes in several versions is known as well as one that does not; and the reads
// their insertion and deletion rates, so bases lost or gained anywhere before a linker move the parts behind it with it. Wells
// of each part are read off the pilot; a part is then assigned to the well most likely to have produced it. Wells that hold the
// two kinds of primer of the same cells are found from the barcode counts of the whole library.
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <map>
#include <numeric>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include "vernier_linked_mix.hpp"
#ifndef VERNIER_HAS_X86_SIMD
#if defined(__x86_64__) || defined(_M_X64)
#define VERNIER_HAS_X86_SIMD 1
#else
#define VERNIER_HAS_X86_SIMD 0
#endif
#endif
#if VERNIER_HAS_X86_SIMD
#include <immintrin.h>
#endif
#include "vernier_layout.hpp"

namespace vernier {

struct LinkedLayout {
    struct Well { std::string seq; double count = 0; int same_as = -1; };
    struct Hit { int well = -1; float cost = 1e9f; float other = 0; };   // cost and other: -log2 and probability mass
    struct Part {
        int a = 0, b = 0;                                // template columns
        std::vector<Well> wells;
        std::unordered_map<uint64_t, Hit> table;         // every string within one edit of a well
        std::unordered_map<uint64_t, int> exact;
    };
    int T = 0, J = 0;
    std::vector<std::array<float, 25>> lod;              // log2 odds against the reads' own composition: [5 * base before + base]; 4: N, or none
    std::vector<float> start;                            // log2 probability of starting shifted by -J..J
    float ins = -8, del = -8, brk = -8, stay = 0;        // log2 rates per column: base gained, base lost, template left for good
    double err = 0.01, indel = 0.005;
    double told = 0;                                     // share of the pilot's reads that follow the template
    double sub[4][4] = {};                               // probability that true base a is read as b
    std::vector<Part> parts;
    int ua = 0, ub = 0;
    std::vector<uint8_t> cls;                            // per column: 0 linker, 1 barcode, 2 UMI, 3 none of these
    std::string consensus;
    bool is_v2 = false;
    linked_v2::LinkedLayout v2;
    void sync_from_v2() {
        T = v2.T; J = v2.J; ua = v2.ua; ub = v2.ub; told = v2.n_fit > 0 ? double(v2.n_read) / double(v2.n_fit) : 1.0; consensus = v2.consensus;
        parts.clear(); parts.reserve(v2.parts.size());
        for (const auto& vp : v2.parts) {
            Part p; p.a = vp.a; p.b = vp.b;
            p.wells.reserve(vp.wells.size());
            for (const auto& vw : vp.wells) p.wells.push_back({vw.seq, vw.count, vw.same_as});
            for (int wi = 0; wi < int(p.wells.size()); ++wi) {
                uint64_t wk = 0;
                if (pack(p.wells[size_t(wi)].seq.data(), int(p.wells[size_t(wi)].seq.size()), wk)) p.exact.emplace(wk, wi);
            }
            parts.push_back(std::move(p));
        }
    }
    void sync_partners_to_v2() {
        for (size_t x = 0; x < parts.size() && x < v2.parts.size(); ++x)
            for (size_t i = 0; i < parts[x].wells.size() && i < v2.parts[x].wells.size(); ++i)
                v2.parts[x].wells[i].same_as = parts[x].wells[i].same_as;
    }
    bool fit_mixture(const std::vector<std::string>& reads, int nt) {
        linked_v2::LinkedLayout cand;
        if (!cand.fit(reads, nt)) return false;
        if (cand.dump().rfind("V2 ", 0) != 0) return false;
        v2 = std::move(cand);
        is_v2 = true;
        sync_from_v2();
        told = !reads.empty() ? double(v2.n_read) / double(reads.size()) : 1.0;
        return true;
    }

    static uint8_t code(char c) {
        switch (c) { case 'A': case 'a': return 0; case 'C': case 'c': return 1; case 'G': case 'g': return 2;
                     case 'T': case 't': case 'U': case 'u': return 3; default: return 4; }
    }
    static bool pack(const char* s, int n, uint64_t& k) {        // length-tagged 2-bit key
        if (n < 0 || n > 28) return false;
        k = 1;
        for (int i = 0; i < n; ++i) { const uint8_t c = code(s[i]); if (c > 3) return false; k = (k << 2) | c; }
        return true;
    }

    // Best alignment of a read to the template. at[j] = read position of column j, or -1. Returns log2 odds against a
    // read with no template in it, already charged for the number of placements tried.
    struct Work { std::vector<float> m, nx; std::vector<int8_t> tb, tv; std::vector<int> at; std::vector<uint8_t> pad, two; linked_v2::LinkedLayout::Work v2w; };
    static uint8_t both(const uint8_t* r, int i) { return uint8_t(5 * (i > 0 ? r[i - 1] : 4) + r[i]); }      // a base and the one before it
    double align(const uint8_t* bases, int n, Work& w) const {
        if (is_v2) { double sc = v2.align(bases, n, w.v2w); w.at = w.v2w.at; return sc; }
        if (T <= 0 || int(start.size()) < 2 * J + 1) { w.at.assign(size_t(std::max(0, T)), -1); return -1e9; }
        const int W = 2 * J + 1;
        w.at.assign(T, -1);
        w.two.resize(size_t(n)); for (int i = 0; i < n; ++i) w.two[size_t(i)] = both(bases, i);
        const uint8_t* r = w.two.data();
        // Reads in phase are the common case: when no linker base is lost there, no other placement can score higher
        // than the gap it needs, so the alignment is not run.
        double s0 = start[J] + stay * T;
        for (int j = 0; j < T && j < n; ++j) s0 += lod[j][r[j]];
        if (double(start[size_t(J)]) + best_sum + double(stay) * double(T) + double(gap_best) - s0 <= -1e-4) { for (int j = 0; j < T && j < n; ++j) w.at[j] = j; return s0 - placements; }
        w.tb.assign(size_t(T) * W, 0);
#if VERNIER_HAS_X86_SIMD
        static const bool fast = __builtin_cpu_supports("avx2");
        if (fast) return align_avx2(r, n, w) - placements;
#endif
        return align_plain(r, n, w) - placements;
    }
    double align_plain(const uint8_t* r, int n, Work& w) const {
        const int W = 2 * J + 1;
        w.m.assign(size_t(W), -1e9f);
        for (int d = 0; d < W; ++d) w.m[d] = start[d];
        std::vector<float>& m = w.m;
        thread_local std::vector<float> nx; nx.assign(W, -1e9f);
        double end_s = -1e9; int end_j = T, end_d = 0;         // the read may leave the template at any linker column
        for (int j = 0; j < T; ++j) {
            if (fixed_col[j]) {
                const int d = int(std::max_element(m.begin(), m.end()) - m.begin());
                if (m[d] + brk > end_s) { end_s = m[d] + brk; end_j = j; end_d = d; }
            }
            for (int d = 0; d < W; ++d) {
                const int p = j + d - J;
                float v = m[d] + stay; int8_t t = 0;
                if (d + 1 < W && m[d + 1] + del > v) { v = m[d + 1] + del; t = 1; }       // column j was lost: at shift d the next column reads one base earlier
                if (t == 0 && p >= 0 && p < n) v += lod[j][r[p]];
                nx[d] = v; w.tb[size_t(j) * W + d] = t;
            }
            for (int d = 1; d < W; ++d) {                                                  // extra read base after column j
                const float v = nx[d - 1] + ins;
                if (v > nx[d]) { nx[d] = v; w.tb[size_t(j) * W + d] = 2; }
            }
            m.swap(nx);
        }
        return trace(int(std::max_element(m.begin(), m.end()) - m.begin()), *std::max_element(m.begin(), m.end()), end_s, end_j, end_d, n, w);
    }
    // From the best end back to the first column.
    double trace(int d, double s, double end_s, int end_j, int end_d, int n, Work& w) const {
        const int W = 2 * J + 1;
        int jl = T;
        if (end_s > s) { s = end_s; d = end_d; jl = end_j; }
        if (d < 0 || d >= W) return s;
        for (int j = jl - 1; j >= 0;) {
            if (d < 0 || d >= W) break;
            const int8_t t = w.tb[size_t(j) * W + d];
            if (t == 2) { --d; continue; }
            if (t == 1) { w.at[j] = -1; ++d; --j; continue; }
            const int p = j + d - J;
            w.at[j] = (p >= 0 && p < n) ? p : -1;
            --j;
        }
        return s;
    }
#if VERNIER_HAS_X86_SIMD
    // The same recurrence, eight shifts at a time.
    __attribute__((target("avx2")))
    double align_avx2(const uint8_t* r, int n, Work& w) const {
        const int W = 2 * J + 1, V = (W + 7) / 8;
        w.m.assign(size_t(V) * 8 + 16, -1e9f);
        w.nx.assign(size_t(V) * 8 + 16, -1e9f);
        w.tv.resize(size_t(V) * 8);
        w.pad.assign(size_t(J) + size_t(std::max(n, T)) + size_t(J) + 24, 24);       // outside the read a column neither gains nor loses
        if (n > 0) std::memcpy(w.pad.data() + J, r, size_t(n));
        float *m = w.m.data(), *nx = w.nx.data();
        std::copy(start.begin(), start.end(), m);
        const __m256 none = _mm256_set1_ps(-1e9f), vstay = _mm256_set1_ps(stay), vdel = _mm256_set1_ps(del), i1 = _mm256_set1_ps(ins), i2 = _mm256_set1_ps(2 * ins), i4 = _mm256_set1_ps(4 * ins);
        const __m256 ramp = _mm256_mul_ps(i1, _mm256_setr_ps(1, 2, 3, 4, 5, 6, 7, 8));
        const __m256i one = _mm256_set1_epi32(1), two = _mm256_set1_epi32(2), lanes = _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7);
        const __m256 past = _mm256_castsi256_ps(_mm256_cmpgt_epi32(lanes, _mm256_set1_epi32(W - 1 - 8 * (V - 1))));      // lanes of the last block that hold no shift
        const auto top = [&](const float* x) __attribute__((target("avx2"))) {
            __m256 v = _mm256_loadu_ps(x);
            for (int k = 1; k < V; ++k) v = _mm256_max_ps(v, _mm256_loadu_ps(x + 8 * k));
            __m128 h = _mm_max_ps(_mm256_castps256_ps128(v), _mm256_extractf128_ps(v, 1));
            h = _mm_max_ps(h, _mm_movehl_ps(h, h));
            return _mm_cvtss_f32(_mm_max_ss(h, _mm_shuffle_ps(h, h, 1)));
        };
        double end_s = -1e9; int end_j = T, end_d = 0;
        for (int j = 0; j < T; ++j) {
            if (fixed_col[j]) {
                const float v = top(m);
                if (v + brk > end_s) { const int ed = int(std::find(m, m + W, v) - m); if (ed >= 0 && ed < W) { end_s = v + brk; end_j = j; end_d = ed; } }
            }
            float carry = -1e9f;
            for (int k = 0; k < V; ++k) {
                const int d = 8 * k;
                const __m256 here = _mm256_add_ps(_mm256_loadu_ps(m + d), vstay), lost = _mm256_add_ps(_mm256_loadu_ps(m + d + 1), vdel);
                const __m256 is_lost = _mm256_cmp_ps(lost, here, _CMP_GT_OQ);
                const __m256i b = _mm256_cvtepu8_epi32(_mm_loadl_epi64(reinterpret_cast<const __m128i*>(w.pad.data() + j + d)));
                __m256 v = _mm256_blendv_ps(_mm256_add_ps(here, _mm256_i32gather_ps(lod[j].data(), b, 4)), lost, is_lost);
                if (k + 1 == V) v = _mm256_blendv_ps(v, none, past);
                const auto up = [&](__m256 x) __attribute__((target("avx2"))) { return _mm256_castps_si256(_mm256_permute2f128_ps(none, x, 0x21)); };
                __m256 p = _mm256_max_ps(v, _mm256_add_ps(_mm256_castsi256_ps(_mm256_alignr_epi8(_mm256_castps_si256(v), up(v), 12)), i1));
                p = _mm256_max_ps(p, _mm256_add_ps(_mm256_castsi256_ps(_mm256_alignr_epi8(_mm256_castps_si256(p), up(p), 8)), i2));
                p = _mm256_max_ps(p, _mm256_add_ps(_mm256_castsi256_ps(up(p)), i4));
                p = _mm256_max_ps(p, _mm256_add_ps(_mm256_set1_ps(carry), ramp));
                const __m256 extra = _mm256_cmp_ps(p, v, _CMP_GT_OQ);
                if (k + 1 == V) p = _mm256_blendv_ps(p, none, past);
                _mm256_storeu_ps(nx + d, p);
                const __m128 h = _mm256_extractf128_ps(p, 1);
                carry = _mm_cvtss_f32(_mm_shuffle_ps(h, h, 3));
                const __m256i t = _mm256_blendv_epi8(_mm256_and_si256(_mm256_castps_si256(is_lost), one), two, _mm256_castps_si256(extra));
                const __m128i t16 = _mm_packs_epi32(_mm256_castsi256_si128(t), _mm256_extracti128_si256(t, 1));
                _mm_storel_epi64(reinterpret_cast<__m128i*>(w.tv.data() + d), _mm_packs_epi16(t16, t16));
            }
            std::memcpy(w.tb.data() + size_t(j) * size_t(W), w.tv.data(), size_t(W));
            std::swap(m, nx);
        }
        const float best = top(m);
        int bd = int(std::find(m, m + W, best) - m);
        if (bd < 0 || bd >= W) bd = 0;
        return trace(bd, best, end_s, end_j, end_d, n, w);
    }
#endif
    std::vector<uint8_t> fixed_col; double best_sum = 0; float gap_best = 0, placements = 0;
    void finish_profile() {
        fixed_col.assign(T, 0); best_sum = 0;
        std::vector<float> max_l(size_t(T), 0.0f);
        bool any_del_gt_stay = false;
        float max_del_gain = -1e9f;
        for (int j = 0; j < T; ++j) {
            const float ml = std::max(0.0f, *std::max_element(lod[j].begin(), lod[j].end()));
            max_l[size_t(j)] = ml;
            best_sum += double(ml);
            fixed_col[j] = cls.empty() || cls[j] == 0;
            if (del > stay + ml) any_del_gt_stay = true;
            max_del_gain = std::max(max_del_gain, del - stay - ml);
        }
        float max_brk_gain = -1e9f;
        double suf = 0.0;
        for (int j = T - 1; j >= 0; --j) {
            suf += double(stay) + double(max_l[size_t(j)]);
            if (fixed_col[size_t(j)]) max_brk_gain = std::max(max_brk_gain, float(double(brk) - suf));
        }
        const float gap_gain = std::max({ins, max_del_gain, max_brk_gain});
        float start_diff = -1e9f;
        if (size_t(J) < start.size()) {
            float s = -1e9f;
            for (int d = 0; d < 2 * J + 1 && size_t(d) < start.size(); ++d) if (d != J) s = std::max(s, start[size_t(d)]);
            if (s > -1e8f) start_diff = s - start[size_t(J)];
        }
        gap_best = any_del_gt_stay ? 1e9f : std::max({start_diff, gap_gain, start_diff + gap_gain});
        placements = float(std::log2(double(2 * J + 1)));
    }


    // ---------------------------------------------------------------- learning from a pilot
    using Counts = std::vector<std::array<double, 25>>;      // by column: reads by base before and base, as in lod
    void set_profile(const Counts& cnt, const double bg[4]) {
        lod.assign(T, {}); consensus.assign(T, 'N');
        for (int j = 0; j < T; ++j) {
            double one[4] = {bg[0], bg[1], bg[2], bg[3]}, n = 1;
            for (int p = 0; p < 5; ++p) for (int b = 0; b < 4; ++b) { one[b] += cnt[j][5 * p + b]; n += cnt[j][5 * p + b]; }
            for (int p = 0; p < 5; ++p) {
                const double* c = &cnt[j][5 * p]; const double m = c[0] + c[1] + c[2] + c[3];       // seen after few reads only: as the column on the whole
                for (int b = 0; b < 4; ++b) lod[j][5 * p + b] = float(std::log2((c[b] + 4 * one[b] / n) / (m + 4) / bg[b]));
            }
            const int b = int(std::max_element(one, one + 4) - one);
            if (one[b] > 0.5 * n) consensus[j] = "ACGT"[b];
        }
    }
    double linker_bits(const Counts& cnt, const double bg[4]) const {
        double s = 0;
        for (int j = 0; j < T; ++j) {
            const double n = std::max(1.0, std::accumulate(cnt[j].begin(), cnt[j].end(), 0.0));
            for (int p = 0; p < 5; ++p) {
                const double* c = &cnt[j][5 * p]; const double m = c[0] + c[1] + c[2] + c[3];
                for (int b = 0; b < 4; ++b) if (c[b] > 0) s += c[b] / n * std::log2(c[b] / m / bg[b]);
            }
        }
        return s;
    }

    // Where a template starts from: what each column holds in a pilot whose reads lie in step.
    struct Frame {
        Counts count;
        std::vector<uint8_t> cls;                            // per column, as below
        std::vector<std::pair<int, int>> parts;
        int ua = 0, ub = 0;
        bool is_v2 = false;
        std::map<int, double> shift;                         // reads by the number of bases that they lack in front
    };
    // The template and its rates by expectation-maximisation with hard assignments, then the wells of each part. A part that
    // draws on no list of wells stays open: its bases are taken as they are.
    bool fit(const std::vector<std::string>& reads, const Frame& f, int nt) {
        if (f.is_v2) return fit_mixture(reads, nt);
        is_v2 = false;
        (void)nt;
        const size_t n = reads.size();
        T = int(f.count.size()); ua = f.ua; ub = f.ub; cls.clear(); parts.clear();
        std::vector<std::vector<uint8_t>> q(n); std::vector<int> len(n);
        double bg[4] = {1, 1, 1, 1};
        for (size_t i = 0; i < n; ++i) {
            len[i] = int(reads[i].size()); q[i].resize(reads[i].size());
            for (size_t j = 0; j < q[i].size(); ++j) { const uint8_t c = q[i][j] = code(reads[i][j]); if (c < 4) bg[c] += 1; }
        }
        { const double t = bg[0] + bg[1] + bg[2] + bg[3]; for (double& b : bg) b /= t; }
        Counts cnt = f.count;
        double r_ins = 1.0 / T, r_del = 1.0 / T, r_brk = 1.0 / T;   // before any read is aligned: one event of each kind per read
        set_profile(cnt, bg);
        J = std::clamp(std::max(int(linker_bits(cnt, bg) / std::log2(double(std::max(2, T)))), f.shift.empty() ? 0 : f.shift.rbegin()->first), 1, 60);   // a longer shift costs more than all linkers can repay
        start.assign(size_t(2 * J + 1), 0);
        for (int d = -J; d <= J; ++d) { const auto s = f.shift.find(-d); start[size_t(d + J)] = float(std::log2(((s == f.shift.end() ? 0.0 : s->second) + 1.0 / T) / (double(n) + 1.0))); }
        std::vector<int> at(n * size_t(T));
        std::vector<uint8_t> ok(n);
        double prev = -1e300;
        for (int it = 0; it < 50; ++it) {
            ins = float(std::log2(r_ins)); del = float(std::log2(r_del)); brk = float(std::log2(r_brk)); stay = float(std::log2(1.0 - r_ins - r_del - r_brk));
            finish_profile();
            double tot = 0;
            std::vector<double> sc(n);
            #pragma omp parallel num_threads(nt)
            {
                Work w;
                #pragma omp for schedule(static)
                for (size_t i = 0; i < n; ++i) {
                    sc[i] = align(q[i].data(), len[i], w);
                    std::copy(w.at.begin(), w.at.end(), at.begin() + std::ptrdiff_t(i * size_t(T)));
                    ok[i] = sc[i] > 0;
                }
            }
            for (double s : sc) tot += std::max(0.0, s);
            for (auto& c : cnt) c.fill(0);
            std::vector<double> st(size_t(2 * J + 1), 1.0 / (2 * J + 1));
            double ni = 1, nd = 1, nb = 1, nc = T;
            for (size_t i = 0; i < n; ++i) if (ok[i]) {
                const int* a = &at[i * size_t(T)];
                int first = -1, last = -1;
                for (int j = 0; j < T; ++j) if (a[j] >= 0) {
                    if (q[i][size_t(a[j])] < 4) cnt[size_t(j)][both(q[i].data(), a[j])] += 1;
                    if (first < 0) { first = j; st[size_t(std::clamp(a[j] - j, -J, J) + J)] += 1; }
                    else {
                        if (a[j] - a[last] > j - last) ni += (a[j] - a[last]) - (j - last);
                        if (a[j] - a[last] < j - last) nd += (j - last) - (a[j] - a[last]);
                        nc += j - last;
                    }
                    last = j;
                }
                if (last >= 0 && last + 1 < T && a[last] + 1 < len[i]) nb += 1;   // left the template with read to spare
            }
            double ss = 0; for (double x : st) ss += x;
            for (size_t d = 0; d < st.size(); ++d) start[d] = float(std::log2(st[d] / ss));
            r_ins = ni / nc; r_del = nd / nc; r_brk = nb / nc;
            set_profile(cnt, bg);
            if (tot <= prev * (1 + 1e-4)) break;
            prev = tot;
        }
        ins = float(std::log2(r_ins)); del = float(std::log2(r_del)); brk = float(std::log2(r_brk)); stay = float(std::log2(1.0 - r_ins - r_del - r_brk));
        indel = r_ins + r_del; cls = f.cls;
        finish_profile();
        std::vector<size_t> use; for (size_t i = 0; i < n; ++i) if (ok[i]) use.push_back(i);
        if (2 * use.size() <= n) return false;                 // the template describes less than half of the reads
        // Per-base error where the truth is known: linker columns that the base before tells.
        double sc[4][4], mt = 0, mm = 0;
        for (auto& r : sc) for (double& x : r) x = 0.25;
        for (int j = 0; j < T; ++j) if (fixed_col[size_t(j)]) for (int p = 0; p < 5; ++p) {
            const double* c = &cnt[size_t(j)][size_t(5 * p)]; const int a = int(std::max_element(c, c + 4) - c);
            if (c[a] >= layout::KNOWN * (c[0] + c[1] + c[2] + c[3])) for (int b = 0; b < 4; ++b) sc[a][b] += c[b];
        }
        for (int a = 0; a < 4; ++a) { double t = 0; for (int b = 0; b < 4; ++b) t += sc[a][b]; for (int b = 0; b < 4; ++b) { sub[a][b] = sc[a][b] / t; if (b != a) mm += sc[a][b]; } mt += t; }
        err = mm / mt;
        for (auto [a, b] : f.parts) {
            Part p; p.a = a; p.b = b;
            if (f.parts.size() > 1) learn_wells(p, parts.empty(), q, at, use);      // a barcode of one part is the cell's own: the whole library will correct it
            parts.push_back(std::move(p));
        }
        size_t follow = 0;
        #pragma omp parallel num_threads(nt) reduction(+ : follow)
        {
            Work w; std::vector<uint8_t> buf; int wl[16], u0, u1;
            #pragma omp for schedule(static)
            for (size_t i = 0; i < n; ++i) follow += decode(reads[i].data(), len[i], w, buf, wl, u0, u1);
        }
        told = double(follow) / double(n);
        return true;
    }
    // The same frame, filled from other reads of the library as the template lays them.
    Frame frame(const std::vector<std::string>& reads) const {
        if (is_v2) {
            Frame f; f.is_v2 = true; f.ua = ua; f.ub = ub;
            for (const Part& p : parts) f.parts.push_back({p.a, p.b});
            return f;
        }
        Frame f; f.cls = cls; f.ua = ua; f.ub = ub; f.count.assign(size_t(T), {});
        for (const Part& p : parts) f.parts.push_back({p.a, p.b});
        Work w; std::vector<uint8_t> q;
        for (const std::string& r : reads) {
            q.resize(r.size()); std::transform(r.begin(), r.end(), q.begin(), code);
            if (align(q.data(), int(q.size()), w) <= 0) continue;
            bool first = true;
            for (int j = 0; j < T; ++j) if (const int i = w.at[size_t(j)]; i >= 0) {
                if (first) f.shift[j - i] += 1;
                first = false;
                if (q[size_t(i)] < 4) f.count[size_t(j)][both(q.data(), i)] += 1;
            }
        }
        return f;
    }

    template <class At> bool placed(const Part& p, At at) const {      // did the read still follow the template here?
        int k = 0; for (int j = p.a; j < p.b; ++j) k += at(j) >= 0;
        return 2 * k > p.b - p.a;
    }
    // Where a part begins and ends in a read, told by the nearest linker column on each side: a base lost or gained
    // between them leaves the two in disagreement. -1 = no linker on that side.
    template <class At> void anchored(const Part& p, At at, int& l, int& r) const {
        l = r = -1;
        for (int j = p.a - 1; j >= 0; --j) if (fixed_col[j] && at(j) >= 0) { l = at(j) + (p.a - j); break; }
        for (int j = p.b; j < T; ++j) if (fixed_col[j] && at(j) >= 0) { r = at(j) - (j - p.b); break; }
    }

    // The list that all cells draw a part from. Wells = strings seen more often than errors in more abundant wells, or stray
    // sequence, can explain. The first part may have shorter ones: their reads begin inside it.
    void learn_wells(Part& p, bool first, const std::vector<std::vector<uint8_t>>& q, const std::vector<int>& at, const std::vector<size_t>& use) const {
        const int L = p.b - p.a;
        if (L > 24) return;
        std::unordered_map<uint64_t, double> cn; double tot = 0;
        std::unordered_set<uint64_t> seen;
        std::vector<int> other; for (int j = 0; j < T; ++j) if ((j < p.a || j >= p.b) && cls[j] != 0) other.push_back(j);
        for (size_t u = 0; u < use.size(); ++u) {
            const std::vector<uint8_t>& read = q[use[u]];
            const int* pos = &at[use[u] * size_t(T)];
            if (!placed(p, [&](int j) { return pos[j]; })) continue;
            int l, e; anchored(p, [&](int j) { return pos[j]; }, l, e);
            if (l < 0 && e < 0) continue;
            if (l < 0) l = e - L;
            if (e < 0) e = l + L;
            if (e - l != L || (l < 0 && !first) || e > int(read.size())) continue;
            uint64_t k = 1; bool good = true;
            for (int j = std::max(l, 0); j < e; ++j) { if (read[size_t(j)] > 3) { good = false; break; } k = (k << 2) | read[size_t(j)]; }
            if (!good) continue;
            uint64_t h = k * 0x9e3779b97f4a7c15ULL;                    // copies of one molecule are one observation
            for (int j : other) h = (h ^ (pos[j] >= 0 ? read[size_t(pos[j])] : 4u)) * 0x100000001b3ULL;
            if (!seen.insert(h).second) continue;
            cn[k] += 1; tot += 1;
        }
        std::vector<std::pair<uint64_t, double>> v(cn.begin(), cn.end());
        std::sort(v.begin(), v.end(), [](const auto& a, const auto& b) { return a.second != b.second ? a.second > b.second : a.first < b.first; });
        // How often a well's reads would show string s: substitutions, or one base lost or gained with the neighbour shifted in.
        // '-' stands for a base that a shorter one lacks in front.
        auto str = [&](uint64_t k) { std::string x(size_t(L), '-'); for (int j = L; j-- > 0 && k > 1; k >>= 2) x[size_t(j)] = "ACGT"[k & 3]; return x; };
        auto spill = [&](const std::string& w, const std::string& x) {
            // pre[s][j]: probability that bases [0, j) of x copy w shifted by s - 1; suf likewise for [j, L)
            double pre[3][32], suf[3][32];
            for (int s = 0; s < 3; ++s) {
                auto q = [&](int j) {
                    const int i = j + s - 1; const bool out = i < 0 || i >= L;
                    if (x[size_t(j)] == '-') return out || w[size_t(i)] == '-' ? 1.0 : indel;
                    return out ? 0.25 : w[size_t(i)] == '-' ? 0.25 * indel : sub[code(w[size_t(i)])][code(x[size_t(j)])];
                };
                pre[s][0] = 1; for (int j = 0; j < L; ++j) pre[s][j + 1] = pre[s][j] * q(j);
                suf[s][L] = 1; for (int j = L; j-- > 0;) suf[s][j] = suf[s][j + 1] * q(j);
            }
            double q = pre[1][L];
            for (int j = 0; j < L; ++j) q += 0.5 * indel * (pre[1][j] * suf[2][j] + pre[1][j + 1] * suf[0][j + 1] + pre[2][j] * suf[1][j + 1] + pre[0][j + 1] * suf[1][j + 1]);
            return q;
        };
        double left = tot; const double tests = double(v.size()); std::vector<std::string> known; std::unordered_set<std::string> cut;
        for (const auto& [k, c] : v) {
            if (c < 2) break;
            const std::string x = str(k), bases = x.substr(std::min(x.find_first_not_of('-'), x.size()));
            if (cut.count(bases)) continue;                            // a commoner well whose first bases the read lacks
            double lam = left / std::pow(4.0, double(bases.size()));
            for (size_t w = 0; w < known.size(); ++w) lam += p.wells[w].count * spill(known[w], x);
            if (pois_upper(c, lam) * tests > 0.01) continue;
            Well w; w.seq = bases; w.count = c; p.wells.push_back(w); known.push_back(x); left -= c;
            for (size_t j = 1; j < bases.size(); ++j) cut.insert(bases.substr(j));
        }
        build_table(p);
    }
    static double pois_upper(double c, double lam) {       // P(X >= c)
        if (lam <= 0) return 0;
        if (c <= lam) return 1;
        double lt = -lam + c * std::log(lam) - std::lgamma(c + 1), t = 1, s = 1;
        for (int i = 1; i < 2000; ++i) { t *= lam / (c + i); s += t; if (t < 1e-12 * s) break; }
        return std::min(1.0, std::exp(lt) * s);
    }
    static double log_pois_upper(double c, double lam) {   // log P(X >= c)
        if (lam <= 0) return -1e300;
        if (c <= lam) return 0;
        double t = 1, s = 1;
        for (int i = 1; i < 2000; ++i) { t *= lam / (c + i); s += t; if (t < 1e-12 * s) break; }
        return std::min(0.0, -lam + c * std::log(lam) - std::lgamma(c + 1) + std::log(s));
    }

    // Every string one edit away from a well, with the well most likely to have produced it.
    void build_table(Part& p) const {
        p.table.clear(); p.exact.clear();
        for (int i = 0; i < int(p.wells.size()); ++i) { uint64_t k; if (pack(p.wells[i].seq.data(), int(p.wells[i].seq.size()), k)) p.exact.emplace(k, i); }
        double tot = 0; for (auto& w : p.wells) tot += w.count;
        std::unordered_map<uint64_t, std::vector<std::pair<int, double>>> all;
        for (int i = 0; i < int(p.wells.size()); ++i) {
            const std::string& s = p.wells[i].seq; const int L = int(s.size());
            const double pr = p.wells[i].count / tot;
            std::unordered_map<uint64_t, double> mine; uint64_t k;
            auto add = [&](const std::string& x, double q) { if (pack(x.data(), int(x.size()), k)) mine[k] += pr * q; };
            double q0 = 1 - indel * L; for (char c : s) q0 *= sub[code(c)][code(c)];
            add(s, q0);
            for (int j = 0; j < L; ++j) for (char b : {'A', 'C', 'G', 'T'}) if (b != s[j]) { std::string x = s; x[j] = b; add(x, q0 * sub[code(s[j])][code(b)] / sub[code(s[j])][code(s[j])]); }
            for (int j = 0; j < L; ++j) add(s.substr(0, j) + s.substr(j + 1), indel / 2);
            for (int j = 0; j <= L; ++j) for (char b : {'A', 'C', 'G', 'T'}) add(s.substr(0, j) + b + s.substr(j), indel / 8);
            for (auto& [kk, q] : mine) all[kk].push_back({i, q});
        }
        for (auto& [k, v] : all) {
            Hit h; double sum = 0, best = -1;
            for (auto& [i, q] : v) { sum += q; if (q > best || (q == best && i < h.well)) { best = q; h.well = i; } }
            if (h.well >= 0 && std::isfinite(best) && std::isfinite(sum) && best > 0.0 && best > 0.5 * sum) {
                h.cost = float(-std::log2(best)); h.other = float(std::max(0.0, sum - best));
                if (std::isfinite(h.cost) && std::isfinite(h.other)) p.table.emplace(k, h);
            }
        }
    }

    // Wells of one read, and where its UMI lies. A part that is near no well, or as near to two, keeps the read's own bases (-1).
    // False if the read does not follow the template.
    bool decode(const char* s, int n, Work& w, std::vector<uint8_t>& buf, int* well, int& u0, int& u1) const {
        if (is_v2) return v2.decode(s, n, w.v2w, buf, well, u0, u1);
        if (T <= 0) return false;
        // Every part of an in-phase read is exactly a well: nothing is left for an alignment to improve.
        {
            bool all = n >= T; uint64_t k;
            for (size_t pi = 0; all && pi < parts.size(); ++pi) {
                const Part& p = parts[pi];
                all = pack(s + p.a, p.b - p.a, k);
                if (!all) break;
                auto it = p.exact.find(k);
                if (it == p.exact.end()) all = false; else well[pi] = p.wells[it->second].same_as >= 0 ? p.wells[it->second].same_as : it->second;
            }
            if (all) { u0 = ua; u1 = ub; return true; }
        }
        buf.resize(n);
        for (int i = 0; i < n; ++i) buf[i] = code(s[i]);
        if (align(buf.data(), n, w) <= 0) return false;
        auto edge = [&](int col, int step) {                 // read position just inside column `col`, from the nearest placed column on its side
            for (int j = col; j >= 0 && j < T; j += step) if (w.at[j] >= 0) return w.at[j] + (col - j);
            return -1000000;
        };
        u0 = u1 = 0;
        std::vector<std::pair<int, int>>& span = spans_tls(); span.clear();
        for (size_t pi = 0; pi < parts.size(); ++pi) {
            const Part& p = parts[pi];
            const int L = p.b - p.a;
            if (!placed(p, [&](int j) { return w.at[j]; })) return false;
            // The part starts right after the nearest placed column on its left and ends right before the one on its right;
            // a base lost or gained inside it shows as a length off by one.
            int l, r; anchored(p, [&](int j) { return w.at[j]; }, l, r);
            if (l < 0 && r < 0) return false;
            if (l < 0) l = pi ? r - L : std::max(0, r - L);
            if (r < 0) r = l + L;
            struct Cand { int well, a, b; double q; } cand[8]; int nc = 0; double other = 0; uint64_t k;
            auto attempt = [&](int a, int b) {
                if (a < 0 || b > n || b <= a) return;
                for (int c = 0; c < nc; ++c) if (cand[c].a == a && cand[c].b == b) return;
                if (!pack(s + a, b - a, k)) return;
                auto it = p.table.find(k);
                if (it == p.table.end()) return;
                other += it->second.other;
                cand[nc++] = {it->second.well, a, b, std::exp2(-double(it->second.cost))};
            };
            attempt(l, r);
            for (int e = -1; e <= 1; ++e) { attempt(l, l + L + e); attempt(r - L - e, r); }
            int bi = -1;
            for (int c = 0; c < nc; ++c) if (bi < 0 || cand[c].q > cand[bi].q) bi = c;
            for (int c = 0; c < nc; ++c) if (cand[c].well != cand[bi].well) other += cand[c].q;
            if (bi >= 0 && cand[bi].q > other) {
                const int bw = cand[bi].well;
                well[pi] = p.wells[bw].same_as >= 0 ? p.wells[bw].same_as : bw;
                span.push_back({cand[bi].a, cand[bi].b});
            } else if (l >= 0 && r <= n && r - l == L) {
                well[pi] = -1;
                span.push_back({l, r});
            } else return false;
        }
        if (ub > ua) {
            const int U = ub - ua;
            int l = -1, r = -1;
            for (size_t pi = 0; pi < parts.size(); ++pi) { if (parts[pi].b == ua) l = span[pi].second; if (parts[pi].a == ub) r = span[pi].first; }
            if (l < 0 && ua > 0) l = edge(ua - 1, -1) + 1;
            if (r < 0 && ub < T) r = edge(ub, +1);
            if (r < 0) r = l + U;
            if (l < 0) l = r - U;
            u0 = std::max(0, std::max(l, r - U)); u1 = std::min(n, r);
            if (u1 <= u0) return false;
        }
        return true;
    }
    static std::vector<std::pair<int, int>>& spans_tls() { thread_local std::vector<std::pair<int, int>> v; return v; }

    // A cell primed with both oligo-dT and random hexamers carries two barcodes that differ in one part. Seen from the other
    // parts, two such wells hold the same cells, in like amounts: more often than chance has it, and by the Bhattacharyya
    // coefficient of their molecules more alike than not. Partners take one name, so that a cell is one row.
    bool merge_partners_from_counts(const std::vector<std::pair<std::vector<int>, double>>& tuple_counts) {
        const size_t P = parts.size();
        if (P < 2 || tuple_counts.empty()) return false;
        bool any_merged = false;
        int rounds = 0;
        for (bool changed = true, last = false; changed && !last;) {
            changed = false;
            last = ++rounds >= 8;
            for (size_t x = 0; x < P; ++x) {
                const size_t W = parts[x].wells.size();
                if (W < 2) continue;
                auto name = [&](size_t y, int k) { const int g = parts[y].wells[size_t(k)].same_as; return g >= 0 ? g : k; };
                std::map<std::vector<int>, std::map<int, double>> cells;
                std::vector<double> full_cnt(W, 0.0);
                double deepest = 1.0;
                for (const auto& [wt, cnt] : tuple_counts) {
                    if (wt.size() != P || cnt < 1.0) continue;
                    bool ok = true;
                    for (size_t y = 0; y < P; ++y) if (wt[y] < 0 || size_t(wt[y]) >= parts[y].wells.size()) { ok = false; break; }
                    if (!ok) continue;
                    std::vector<int> k;
                    k.reserve(P - 1);
                    for (size_t y = 0; y < P; ++y) if (y != x) k.push_back(name(y, wt[y]));
                    const int wx = name(x, wt[x]);
                    double& v = cells[k][wx];
                    v += cnt;
                    full_cnt[size_t(wx)] += cnt;
                    deepest = std::max(deepest, v);
                }
                if (cells.empty()) continue;
                const int levels = 1 + int(std::log2(std::max(1.0, deepest)));
                const double limit = std::log(0.01 / (0.5 * double(W) * double(W) * double(levels)));
                std::vector<double> best_p(W, 0.0);
                std::vector<int> best(W, -1);
                const bool dense = (W <= 1024);
                std::vector<double> both_d, bhatt_d;
                if (dense) { both_d.resize(W * W, 0.0); bhatt_d.resize(W * W, 0.0); }
                for (int lv = 0; lv < levels; ++lv) {
                    const double thr = double(size_t(1) << lv);
                    // Fast O(N) pre-pass: skip saturated low-threshold levels where many distinct cells collide on k.
                    double est_all = 0.0, est_pairs = 0.0;
                    for (const auto& [k, v] : cells) {
                        size_t m_here = 0;
                        for (const auto& [i, c] : v) if (c >= thr) ++m_here;
                        if (m_here > 0) {
                            est_all += double(m_here);
                            if (m_here > 1) est_pairs += 0.5 * double(m_here) * double(m_here - 1);
                        }
                    }
                    if (est_all <= 0.0 || est_pairs <= 0.0) continue;
                    if (est_pairs > 2000000.0) continue;
                    std::vector<double> seen(W, 0.0), tot_mass(W, 0.0);
                    double all = 0.0, pairs = 0.0;
                    std::vector<std::pair<int, double>> here;
                    std::vector<size_t> touched;
                    std::unordered_map<uint64_t, std::pair<double, double>> sparse_pairs;
                    if (dense) touched.reserve(std::min<size_t>(W * W, size_t(est_pairs) + 16));
                    else sparse_pairs.reserve(std::min<size_t>(size_t(est_pairs) * 2 + 16, 4000000));
                    for (const auto& [k, v] : cells) {
                        here.clear();
                        for (const auto& [i, c] : v) if (c >= thr) here.emplace_back(i, c);
                        for (size_t i = 0; i < here.size(); ++i) {
                            const int wi = here[i].first;
                            const double ci = here[i].second;
                            seen[size_t(wi)] += 1.0;
                            tot_mass[size_t(wi)] += ci;
                            all += 1.0;
                            for (size_t j = i + 1; j < here.size(); ++j) {
                                const int wj = here[j].first;
                                const double cj = here[j].second;
                                const double sc = std::sqrt(ci * cj);
                                if (dense) {
                                    const size_t idx = size_t(wi) * W + size_t(wj);
                                    if (both_d[idx] == 0.0) touched.push_back(idx);
                                    both_d[idx] += 1.0;
                                    bhatt_d[idx] += sc;
                                } else {
                                    const uint64_t pk = (uint64_t(uint32_t(wi)) << 32) | uint32_t(wj);
                                    auto& pr = sparse_pairs[pk];
                                    pr.first += 1.0;
                                    pr.second += sc;
                                }
                                pairs += 1.0;
                            }
                        }
                    }
                    auto eval_pair = [&](size_t a, size_t b, double t, double bn) {
                        if (t < 5.0) return;
                        const double chance = 2.0 * pairs * seen[a] * seen[b] / (all * all);
                        const double lp = log_pois_upper(t, chance);
                        if (lp > limit) return;
                        const double excess_frac = std::max(0.0, 1.0 - chance / t);
                        const double bhatt = bn / std::sqrt(std::max(1e-12, tot_mass[a] * tot_mass[b]));
                        if (excess_frac * bhatt <= 0.5) return;
                        if (lp < best_p[a] || (lp == best_p[a] && (best[a] < 0 || parts[x].wells[b].seq < parts[x].wells[size_t(best[a])].seq))) { best_p[a] = lp; best[a] = int(b); }
                        if (lp < best_p[b] || (lp == best_p[b] && (best[b] < 0 || parts[x].wells[a].seq < parts[x].wells[size_t(best[b])].seq))) { best_p[b] = lp; best[b] = int(a); }
                    };
                    if (dense) {
                        for (size_t idx : touched) {
                            eval_pair(idx / W, idx % W, both_d[idx], bhatt_d[idx]);
                            both_d[idx] = 0.0;
                            bhatt_d[idx] = 0.0;
                        }
                    } else {
                        for (const auto& [pk, pr] : sparse_pairs) eval_pair(size_t(pk >> 32), size_t(pk & 0xffffffffULL), pr.first, pr.second);
                    }
                }
                std::vector<int> root(W);
                for (size_t a = 0; a < W; ++a) root[a] = parts[x].wells[a].same_as >= 0 ? parts[x].wells[a].same_as : int(a);
                auto find = [&](int a) { for (size_t hop = 0; hop <= W && root[size_t(a)] != a; ++hop) a = root[size_t(a)]; return a; };
                // Reciprocal mutual best-partner merges only (no transitive chains collapsing unrelated wells);
                // keep the well with higher full-library count (breaking exact ties lexicographically by sequence).
                for (size_t a = 0; a < W; ++a) {
                    const int b = best[a];
                    if (b < 0 || size_t(b) <= a || best[size_t(b)] != int(a)) continue;
                    const int i = find(int(a)), j = find(b);
                    if (i != j) {
                        const bool i_first = (full_cnt[size_t(i)] != full_cnt[size_t(j)])
                            ? (full_cnt[size_t(i)] > full_cnt[size_t(j)])
                            : (parts[x].wells[size_t(i)].seq <= parts[x].wells[size_t(j)].seq);
                        root[size_t(i_first ? j : i)] = i_first ? i : j;
                    }
                }
                for (size_t a = 0; a < W; ++a) {
                    const int g = find(int(a)), now = g != int(a) ? g : -1;
                    if (parts[x].wells[a].same_as != now) {
                        parts[x].wells[a].same_as = now;
                        changed = true;
                        any_merged = true;
                    }
                }
            }
        }
        if (is_v2) sync_partners_to_v2();
        return any_merged;
    }

    std::string sub_str() const { std::ostringstream o; o.precision(6); for (auto& r : sub) for (double x : r) o << ' ' << x; return o.str(); }
    std::string dump() const {
        if (is_v2) return v2.dump();
        std::ostringstream o; o.precision(6);
        o << "M1 " << T << ' ' << J << ' ' << ins << ' ' << del << ' ' << brk << ' ' << stay << ' ' << err << ' ' << indel << sub_str() << ' ' << ua << ' ' << ub << ' ' << consensus;
        for (float x : start) o << ' ' << x;
        o.precision(4); for (int j = 0; j < T; ++j) { o << ' ' << int(cls[j]); for (int p = 0; p < 5; ++p) for (int b = 0; b < 4; ++b) o << ' ' << lod[j][5 * p + b]; }
        o.precision(6);
        o << ' ' << parts.size();
        for (const auto& p : parts) { o << ' ' << p.a << ' ' << p.b << ' ' << p.wells.size(); for (const auto& w : p.wells) o << ' ' << w.seq << ' ' << w.count << ' ' << w.same_as; }
        return o.str();
    }
    bool parse(const std::string& s) {
        is_v2 = false;
        if (s.rfind("V2 ", 0) == 0) {
            if (!v2.parse(s)) return false;
            is_v2 = true;
            sync_from_v2();
            return true;
        }
        auto ok_log = [](float x, bool strictly_neg) {
            return std::isfinite(x) && x >= -1000.0f && (strictly_neg ? x < 0.0f : x <= 0.0f);
        };
        auto ok_lod = [](float x) { return std::isfinite(x) && x >= -1000.0f && x <= 1000.0f; };
        auto ok_start = [](float x) { return std::isfinite(x) && x >= -1e6f && x <= 0.0f; };
        auto ok_cons = [](const std::string& c, int len) {
            if (int(c.size()) != len) return false;
            for (char ch : c) if (ch != 'A' && ch != 'C' && ch != 'G' && ch != 'T' && ch != 'N') return false;
            return true;
        };
        LinkedLayout tmp;
        std::istringstream i(s); size_t np = 0; int before = 1;                              // written until 0.9: a column's bases alone; now: given each base before, and none
        if (s.rfind("M1 ", 0) == 0) { std::string tag; i >> tag; before = 5; }
        if (!(i >> tmp.T >> tmp.J >> tmp.ins >> tmp.del >> tmp.brk >> tmp.stay >> tmp.err >> tmp.indel
                >> tmp.sub[0][0] >> tmp.sub[0][1] >> tmp.sub[0][2] >> tmp.sub[0][3]
                >> tmp.sub[1][0] >> tmp.sub[1][1] >> tmp.sub[1][2] >> tmp.sub[1][3]
                >> tmp.sub[2][0] >> tmp.sub[2][1] >> tmp.sub[2][2] >> tmp.sub[2][3]
                >> tmp.sub[3][0] >> tmp.sub[3][1] >> tmp.sub[3][2] >> tmp.sub[3][3]
                >> tmp.ua >> tmp.ub >> tmp.consensus)) return false;
        if (tmp.T < 1 || tmp.T > 1000 || tmp.J < 1 || tmp.J > 100) return false;
        if (!ok_log(tmp.ins, true) || !ok_log(tmp.del, true) || !ok_log(tmp.brk, true) || !ok_log(tmp.stay, false)) return false;
        if (!std::isfinite(tmp.err) || tmp.err < 0.0 || tmp.err >= 1.0) return false;
        if (!std::isfinite(tmp.indel) || tmp.indel < 0.0 || tmp.indel >= 1.0) return false;
        for (int a = 0; a < 4; ++a) {
            for (int b = 0; b < 4; ++b) {
                if (!std::isfinite(tmp.sub[a][b]) || tmp.sub[a][b] <= 0.0 || tmp.sub[a][b] > 1.0) return false;
            }
        }
        if (!ok_cons(tmp.consensus, tmp.T)) return false;
        if (tmp.ua > tmp.ub || !((tmp.ua == 0 && tmp.ub == 0) || (tmp.ua >= 0 && tmp.ub <= tmp.T))) return false;
        tmp.start.resize(size_t(2 * tmp.J + 1));
        for (float& x : tmp.start) if (!(i >> x) || !ok_start(x)) return false;
        tmp.lod.assign(size_t(tmp.T), {}); tmp.cls.assign(size_t(tmp.T), 0);
        for (int j = 0; j < tmp.T; ++j) {
            int c = -1;
            if (!(i >> c) || c < 0 || c > 3) return false;
            tmp.cls[size_t(j)] = uint8_t(c);
            auto& v = tmp.lod[size_t(j)];
            for (int p = 0; p < before; ++p) for (int b = 0; b < 4; ++b) if (!(i >> v[size_t(5 * p + b)]) || !ok_lod(v[size_t(5 * p + b)])) return false;
            for (int p = before; p < 5; ++p) std::copy(v.begin(), v.begin() + 4, v.begin() + 5 * p);
        }
        if (!(i >> np) || np < 1 || np > 16) return false;
        tmp.parts.assign(np, {});
        for (auto& p : tmp.parts) {
            size_t nw = 0;
            if (!(i >> p.a >> p.b >> nw) || p.a < 0 || p.a >= p.b || p.b > tmp.T || nw > 1000000) return false;     // nw = 0: open
            const int plen = p.b - p.a;
            if (plen < 1 || plen > 28) return false;
            if (!(tmp.indel * double(plen) < 1.0)) return false;
            p.wells.resize(nw);
            double tot = 0.0;
            for (auto& w : p.wells) {
                if (!(i >> w.seq >> w.count >> w.same_as)) return false;
                if (w.seq.empty() || int(w.seq.size()) > plen || (int(w.seq.size()) < plen && &p != &tmp.parts[0]) || !std::isfinite(w.count) || w.count <= 0.0 || w.count > 1e15 || w.same_as < -1 || w.same_as >= int(nw)) return false;
                for (char ch : w.seq) if (ch != 'A' && ch != 'C' && ch != 'G' && ch != 'T') return false;
                tot += w.count;
            }
            if (nw && (!std::isfinite(tot) || tot <= 0.0)) return false;
            for (size_t a = 0; a < nw; ++a) {                // reject cycles and path-compress acyclic chains
                int cur = p.wells[a].same_as, root = -1;
                for (size_t hop = 0; cur >= 0 && hop <= nw; ++hop) {
                    if (cur == int(a)) return false;
                    root = cur;
                    cur = p.wells[size_t(cur)].same_as;
                }
                if (cur >= 0) return false;
                p.wells[a].same_as = root;
            }
        }
        std::string extra;
        if (!i || (i >> extra)) return false;
        for (auto& p : tmp.parts) tmp.build_table(p);
        tmp.finish_profile();
        *this = std::move(tmp);
        return true;
    }
};

} // namespace vernier
