// vernier_layout.hpp - where the reads of a library name the cell and the molecule, and where the transcript begins.
//
// One principle: a layout is the shortest way to write the reads down. Everything is measured in bits (nats inside)
// against writing each base given the one before it in the same column. A stretch of columns may be
//   a name    its values are repeats of cells, and each part of a cell's name is a repeat of a list;
//   an insert the read is a piece of another cell's read, wherever that lies and whichever way round: a transcript;
//   a linker  its bases are known: by the column, by the base beside them, or by how far the read was moved;
//   an index  nothing tells its bases; it lies beside the name and ends where copies of one molecule stop agreeing.
// Beads of some kits begin with a few extra bases. Such reads are moved until their linkers lie in the same columns, if
// that, with what the moves take to write, is shorter.
//
// No list of barcodes, kit or linker is known here. The numbers below are shares and lengths that hold for all.
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <numeric>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>
#include "vernier_team.hpp"

namespace vernier {
namespace layout {

inline PacketTeam*& current_team() {
    static thread_local PacketTeam* t = nullptr;
    return t;
}

template <typename F>
inline void par_for(size_t n, F&& fn) {
    PacketTeam* t = current_team();
    if (!t || n <= 1) {
        for (size_t i = 0; i < n; ++i) fn(i);
        return;
    }
    std::atomic<size_t> next{0};
    t->run([&](int) {
        for (;;) {
            const size_t i = next.fetch_add(1, std::memory_order_relaxed);
            if (i >= n) break;
            fn(i);
        }
    });
}

template <typename F>
inline void par_for_static(size_t n, F&& fn) {
    PacketTeam* t = current_team();
    if (!t || n <= 1) {
        for (size_t i = 0; i < n; ++i) fn(i);
        return;
    }
    const int nw = t->size();
    t->run([&](int w) {
        const size_t lo = (n * size_t(w)) / size_t(nw);
        const size_t hi = (n * size_t(w + 1)) / size_t(nw);
        for (size_t i = lo; i < hi; ++i) fn(i);
    });
}

template <typename F>
inline void par_workers(F&& fn) {
    PacketTeam* t = current_team();
    if (!t) {
        fn(0, 1);
        return;
    }
    const int nw = t->size();
    t->run([&](int w) { fn(w, nw); });
}

using Vec = std::vector<double>;
using Ids = std::vector<int32_t>;  // by read: the number of its value, or -1
using Flags = std::vector<uint8_t>;  // by read: does it count?

constexpr size_t PILOT = 40000;  // reads a layout is read from
constexpr size_t MOLECULE = 1600;  // bases of a long cDNA: a read that holds many counts as many, so a pilot has fewer of them
constexpr int WIDTH = 160;  // columns looked at
constexpr double LN2 = 0.69314718055994530942;
constexpr double ERROR = 0.01;  // chance to take chance for structure
constexpr double HALF = 0.625;  // half way between even use of four bases and one base only
constexpr double NEARLY = 0.9;  // a sample's index: told by other cells nearly as well as by the cell itself
constexpr double KNOWN = 0.8;  // known but for reading errors
constexpr double LIST =
    0.25;  // words of a list differ from each other in two bases or more, so it holds at most a quarter of all words
constexpr double FEW = 0.02;  // share of the reads that makes a phase, and that one sequence may speak for
constexpr int STAGGER = 8;  // reads begin at most so many bases apart
constexpr int NEAR = 8;  // an index of molecules lies at most so many bases from the name
constexpr int INDEX = 3;  // the shortest index of molecules
constexpr int SEED = 16;  // bases that name a place: 4^16 words, far more than a pilot holds
constexpr int LOW = 10;  // a seed with one base so often says little: runs of A and their like
enum : uint8_t {
    PAD = 4,
    NONE = 5,
    END = 6
};  // beside the four bases: before the read begins (a letter of its own); a base not read; after the read's end

// The same read of every spot, column by column.
struct Segment {
    int64_t n = 0;
    int L = 0;
    std::vector<uint8_t> x;
    std::vector<int32_t> shift;  // by read, the column it begins at, if reads were moved
    const uint8_t* col(int j) const { return x.data() + size_t(j) * size_t(n); }
    uint8_t at(int64_t i, int j) const { return x[size_t(j) * size_t(n) + size_t(i)]; }
};
struct Column {
    double f[5] = {0, 0, 0, 0, 0};  // shares of the four bases and of PAD
    double none = 1, bits = 0, same = 1,
           top = 1;  // reads with nothing here; entropy; chance that two reads agree; share of the commonest letter
    double left = 0, right = 0;  // share of the commonest letter given the one before, and the one behind
    bool told = true, staged = false,
         failed = false;  // known; known by how far the read was moved; a cycle that failed: most bases not read
};
struct Code {  // nats of a letter in a column: alone, and given the one before it
    std::vector<std::array<double, 5>> one;
    std::vector<std::array<std::array<double, 5>, 5>> two;
};
struct Word {  // a stretch of columns whose values repeat
    int seg = 0, a = 0, b = 0;
    Ids id;  // by read
    Vec info;  // by value: nats base by base
    int32_t values = 0;
    double own = 0;  // nats saved by writing it as repeats of a list
};
struct Places {  // by read: names of the place its insert comes from, the best first, and where in the read each lies
    std::vector<std::array<int32_t, 4>> id;
};

inline uint64_t mix(uint64_t x) {
    x ^= x >> 33;
    x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33;
    x *= 0xc4ceb9fe1a85ec53ULL;
    return x ^ (x >> 33);
}
inline uint64_t pair_key(int32_t a, int32_t b) { return uint64_t(uint32_t(a)) << 32 | uint32_t(b); }

struct Seen {  // a set of keys that is emptied at no cost
    std::vector<uint64_t> key;
    std::vector<uint32_t> when;
    uint32_t now = 1;
    int shift = 0;
    explicit Seen(size_t n) {
        int b = 4;
        while ((size_t(1) << b) < 2 * n) ++b;
        key.resize(size_t(1) << b);
        when.assign(size_t(1) << b, 0);
        shift = 64 - b;
    }
    void clear() { ++now; }
    bool add(uint64_t k) {
        size_t s = (k * 0x9E3779B97F4A7C15ULL) >> shift;
        while (when[s] == now) {
            if (key[s] == k) return false;
            s = (s + 1) & (key.size() - 1);
        }
        when[s] = now;
        key[s] = k;
        return true;
    }
};
struct Names {  // numbers for keys, by first appearance
    std::unordered_map<uint64_t, int32_t> of;
    explicit Names(size_t n) { of.reserve(n); }
    int32_t operator()(uint64_t k) { return of.emplace(k, int32_t(of.size())).first->second; }
    int32_t size() const { return int32_t(of.size()); }
};

// --------------------------------------------------------------------------------------------------------------- lists

inline double digamma(double x) {
    double r = 0;
    while (x < 6) {
        r -= 1 / x;
        x += 1;
    }
    const double f = 1 / (x * x);
    return r + std::log(x) - 0.5 / x - f * (1.0 / 12 - f * (1.0 / 120 - f / 252));
}
inline double log_factorial(int64_t n) {
    static const Vec table = [] {
        Vec t(1 << 17, 0.0);
        for (size_t i = 2; i < t.size(); ++i) t[i] = t[i - 1] + std::log(double(i));
        return t;
    }();
    return n < int64_t(table.size()) ? table[size_t(n)] : std::lgamma(double(n) + 1);
}
// Log-probability that n things fall into these K groups when each joins a group in proportion to its size or opens a
// new one (Chinese restaurant process, of the best concentration). s: the sum of log (size - 1)! over the groups.
inline double partition(double n, double K, double s) {
    if (K >= n || n < 2) return 0;
    if (K <= 1) return s - std::lgamma(n);
    double u = std::log(K);
    for (int it = 0; it < 60; ++it) {  // Newton's steps on the log concentration
        const double t = std::exp(u), m = t * (digamma(t + n) - digamma(t)), h = 1e-4;
        const double t2 = std::exp(u + h), m2 = t2 * (digamma(t2 + n) - digamma(t2));
        const double d = std::clamp((K - m) / std::max(1e-9, (m2 - m) / h), -2.0, 2.0);
        u = std::min(u + d, 40.0);
        if (std::fabs(d) < 1e-6) break;
    }
    const double t = std::exp(u);
    return K * u + std::lgamma(t) - std::lgamma(t + n) + s;
}
inline double partition(const Ids& size) {
    double n = 0, K = 0, s = 0;
    for (int32_t v : size)
        if (v > 0) {
            n += v;
            K += 1;
            s += log_factorial(v - 1);
        }
    return partition(n, K, s);
}
inline Ids count(const Ids& id) {
    Ids c;
    for (int32_t v : id)
        if (v >= 0) {
            if (size_t(v) >= c.size()) c.resize(size_t(v) + 1, 0);
            ++c[size_t(v)];
        }
    return c;
}
inline Ids join(const std::vector<const Ids*>& ids, size_t n) {  // one name for all of these values together
    Ids o(n, -1);
    Names name(n);
    for (size_t i = 0; i < n; ++i) {
        uint64_t h = 77;
        bool ok = true;
        for (const Ids* q : ids) {
            ok &= (*q)[i] >= 0;
            h = mix(h * 1000003 + uint64_t((*q)[i]));
        }
        if (ok) o[i] = name(h);
    }
    return o;
}

// ------------------------------------------------------------------------------------------------------------- columns

// Composition of every column of the reads kept, and whether it is told. Columns that only tell each other, with none
// among them that both sides tell, are as free as others.
// Equal-cluster-weight test: distinguishes a high-cardinality cell-barcode pool masked by 1..4 dominant
// clones (48%..90% of reads) from (i) a 1..4-version constant linker and (ii) a full-read TSO concatemer.
//   1. Greedily cluster repeated (count >= 2) packed sequences on candidate window `cols` (merging HD <= max_hd
//      or +-1/+-2 indel shifts into earlier centers). A 1..4-version linker has <= 4 clusters; a real barcode pool has >= 8.
//   2. Give EACH distinct repeated cluster ONE equal vote (1.0) per column in `cols`: if every `told` column in
//      `cols` drops to equal-cluster-weight top < HALF (0.50), the raw dominance came purely from clone-size skew.
//   3. Require reads belonging to the dominant cluster (cluster 0) to remain genuinely diverse (top < 0.60 on
//      >= 4 columns) outside `cols` (their random UMIs / other barcode parts) — ruling out TSO concatemers at
//      every concentration (50%..100%).
//   4. Reject if the dominant cluster's reads fall into many cells by another stretch: then it is a linker or an adapter.
inline bool is_equal_cluster_diverse_pool(
    const Segment& s, const Flags* keep, const std::vector<int>& cols, const std::vector<Column>& C
) {
    // Verify the told columns themselves carry >= 5 distinct repeated sequences (never unmark a 1..4-version outer adapter!)
    {
        std::vector<int> tcols;
        for (int z : cols) if (C[size_t(z)].told) tcols.push_back(z);
        if (int(tcols.size()) >= 3) {
            const int Lt = std::min(int(tcols.size()), 16);
            std::unordered_map<uint64_t, uint32_t> tcnt;
            for (int64_t i = 0; i < s.n; ++i) {
                if (keep && !(*keep)[size_t(i)]) continue;
                uint64_t k = 0; bool ok = true;
                for (int t = 0; t < Lt; ++t) { const uint8_t b = s.at(i, tcols[size_t(t)]); if (b >= 4) { ok = false; break; } k = (k << 2) | b; }
                if (ok) ++tcnt[k];
            }
            int n_rep_t = 0;
            for (const auto& [k, c] : tcnt) if (c >= 2) ++n_rep_t;
            if (n_rep_t < 5) return false;
        }
    }
    const int W = int(cols.size());
    if (W < 6 || W > 24 || s.n < 40) return false;
    const int Lc = std::min(W, 16);
    const int off = (W - Lc) / 2;
    std::unordered_map<uint64_t, uint32_t> counts;
    counts.reserve(std::min<size_t>(size_t(s.n), 8192));
    std::vector<uint64_t> keys(size_t(s.n), UINT64_MAX);
    uint64_t tot = 0;
    for (int64_t i = 0; i < s.n; ++i) {
        if (keep && !(*keep)[size_t(i)]) continue;
        uint64_t k = 0;
        bool ok = true;
        for (int t = 0; t < Lc; ++t) {
            const uint8_t b = s.at(i, cols[size_t(off + t)]);
            if (b >= 4) { ok = false; break; }
            k = (k << 2) | uint64_t(b);
        }
        if (ok) { keys[size_t(i)] = k; ++counts[k]; ++tot; }
    }
    if (tot < 40) return false;
    std::vector<std::pair<uint32_t, uint64_t>> ord;
    ord.reserve(counts.size());
    for (const auto& [k, c] : counts) if (c >= 2) ord.emplace_back(c, k);
    if (ord.size() < 8) return false;
    std::sort(ord.begin(), ord.end(), [](const auto& a, const auto& b) {
        return a.first != b.first ? a.first > b.first : a.second < b.second;
    });
    const int max_hd = std::max(1, Lc / 8);
    const uint64_t mask_s1 = (Lc >= 32) ? ~0ULL : ((1ULL << (2 * (Lc - 1))) - 1ULL);
    const uint64_t mask_s2 = (Lc >= 32) ? ~0ULL : ((1ULL << (2 * (Lc - 2))) - 1ULL);
    const uint64_t mask_s3 = (Lc >= 32) ? ~0ULL : ((1ULL << (2 * (Lc - 3))) - 1ULL);
    auto pop_hd = [](uint64_t x) {
        uint64_t m = (x | (x >> 1)) & 0x5555555555555555ULL;
        return __builtin_popcountll(m);
    };
    auto near_center = [&](uint64_t a, uint64_t b) {
        if (pop_hd(a ^ b) <= max_hd) return true;
        if (Lc >= 8) {
            if (pop_hd(((a >> 2) ^ b) & mask_s1) <= max_hd) return true;
            if (pop_hd((a ^ (b >> 2)) & mask_s1) <= max_hd) return true;
        }
        if (Lc >= 10) {
            if (pop_hd(((a >> 4) ^ b) & mask_s2) <= max_hd) return true;
            if (pop_hd((a ^ (b >> 4)) & mask_s2) <= max_hd) return true;
        }
        if (Lc >= 12) {
            if (pop_hd(((a >> 6) ^ b) & mask_s3) <= max_hd) return true;
            if (pop_hd((a ^ (b >> 6)) & mask_s3) <= max_hd) return true;
        }
        return false;
    };
    std::vector<uint64_t> centers;
    centers.reserve(256);
    for (const auto& [c, k] : ord) {
        (void)c;
        bool matched = false;
        for (uint64_t ctr : centers) if (near_center(k, ctr)) { matched = true; break; }
        if (!matched) {
            centers.push_back(k);
            if (centers.size() >= 256) break;
        }
    }
    if (centers.size() < 8) return false;
    // Count ALL reads (including c==1 sequencing-error singletons!) within the top-4 center error clouds;
    // require >= 5% of total reads outside top-4 clouds so a 3%-error 1..4-version spacer never triggers!
    uint64_t top4_mass = 0;
    const size_t n4 = std::min<size_t>(centers.size(), 4);
    for (const auto& [k, c] : counts) {
        for (size_t ci = 0; ci < n4; ++ci) {
            if (near_center(k, centers[ci])) { top4_mass += c; break; }
        }
    }
    if (double(tot - top4_mass) < 0.05 * double(tot)) return false;
    // Check 1: Equal-cluster-weight marginals across sampled window cols[off..off+Lc) — every told column < HALF!
    const double inv_nc = 1.0 / double(centers.size());
    for (int t = 0; t < Lc; ++t) {
        if (!C[size_t(cols[size_t(off + t)])].told) continue;
        int bc[4] = {0, 0, 0, 0};
        const int sh = 2 * (Lc - 1 - t);
        for (uint64_t ctr : centers) ++bc[(ctr >> sh) & 3ULL];
        const int mx = std::max({bc[0], bc[1], bc[2], bc[3]});
        if (double(mx) * inv_nc >= HALF) return false;
    }
    // Check 2: Reads belonging to cluster 0 (the dominant clone) MUST carry diverse bases outside `cols`
    // (their random UMIs / other barcode parts) — ruling out TSO concatemers at every concentration (50%..100%)!
    std::vector<uint8_t> in_w(size_t(s.L), 0);
    for (int z : cols) in_w[size_t(z)] = 1;
    int n_out_cols = 0;
    for (int j = 0; j < s.L; ++j) if (!in_w[size_t(j)]) ++n_out_cols;
    if (n_out_cols < 4) return false;
    std::vector<std::array<uint32_t, 4>> c0_out(size_t(s.L), {0, 0, 0, 0});
    uint32_t c0_reads = 0;
    const uint64_t ctr0 = centers[0];
    for (int64_t i = 0; i < s.n; ++i) {
        if (keys[size_t(i)] == UINT64_MAX || !near_center(keys[size_t(i)], ctr0)) continue;
        ++c0_reads;
        for (int j = 0; j < s.L; ++j) {
            if (in_w[size_t(j)]) continue;
            const uint8_t b = s.at(i, j);
            if (b < 4) ++c0_out[size_t(j)][b];
        }
    }
    if (c0_reads < 10) return false;
    int div_out = 0, co_const = 0;
    for (int j = 0; j < s.L; ++j) {
        if (in_w[size_t(j)]) continue;
        const uint32_t tot_j = c0_out[size_t(j)][0] + c0_out[size_t(j)][1] + c0_out[size_t(j)][2] + c0_out[size_t(j)][3];
        if (tot_j * 2 < c0_reads) continue;
        const uint32_t mx = std::max({c0_out[size_t(j)][0], c0_out[size_t(j)][1], c0_out[size_t(j)][2], c0_out[size_t(j)][3]});
        const double f0 = double(mx) / double(tot_j);
        if (f0 < 0.60) ++div_out;
        if (f0 >= 0.90 && C[size_t(j)].top < 0.90 && f0 - C[size_t(j)].top >= 0.12) ++co_const;
    }
    if (co_const >= 4 || div_out < 4) return false;
    // Check 3: the dominant sequence is one cell's barcode only if its reads do not fall into many cells elsewhere. Behind a
    // linker they do: another stretch repeats from molecule to molecule far more often than its bases alone would. A UMI
    // repeats only among copies of one molecule, which agree in all other free bases but for read errors.
    std::vector<int> open_cols;
    for (int j = 0; j < s.L; ++j) if (!in_w[size_t(j)] && !C[size_t(j)].told && C[size_t(j)].none <= 0.5) open_cols.push_back(j);
    for (size_t p = 0, e; p < open_cols.size(); p = e) {
        for (e = p + 1; e < open_cols.size() && open_cols[e] == open_cols[e - 1] + 1; ++e) {}
        const int R = int(e - p), Lk = std::min(R, 16);
        if (R < 6 || R > 24 || open_cols.size() - size_t(R) < 6) continue;
        std::unordered_map<uint64_t, std::vector<int64_t>> seen;          // value -> one read of each of its molecules
        std::vector<std::array<double, 4>> f(size_t(Lk), {0, 0, 0, 0});
        double molecules = 0;
        for (int64_t i = 0; i < s.n; ++i) {
            if (keys[size_t(i)] == UINT64_MAX || !near_center(keys[size_t(i)], ctr0)) continue;
            uint64_t k = 0; bool ok = true;
            for (int t = 0; t < Lk && ok; ++t) { const uint8_t b = s.at(i, open_cols[p + size_t(t)]); ok = b < 4; k = (k << 2) | b; }
            if (!ok) continue;
            // A read is a copy of a molecule already seen with this value if it agrees with one of them elsewhere.
            auto& of_value = seen[k];
            const bool copy = std::any_of(of_value.begin(), of_value.end(), [&](int64_t other) {
                int differ = 0;
                for (size_t q = 0; q < open_cols.size() && differ < 4; ++q) if (q < p || q >= e) {
                    const uint8_t x = s.at(i, open_cols[q]), y = s.at(other, open_cols[q]);
                    differ += x < 4 && y < 4 && x != y;
                }
                return differ < 4;
            });
            if (copy) continue;
            of_value.push_back(i);
            ++molecules;
            for (int t = 0; t < Lk; ++t) ++f[size_t(t)][(k >> (2 * (Lk - 1 - t))) & 3ULL];
        }
        if (molecules < 2) continue;
        double pairs = 0, chance = molecules * (molecules - 1);
        for (const auto& [k, v] : seen) pairs += double(v.size()) * double(v.size() - 1);
        for (const auto& q : f) chance *= (q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]) / (molecules * molecules);
        if (molecules >= 2.0 * double(seen.size()) && pairs >= 4.0 * chance) return false;
    }
    return true;
}

inline std::vector<Column> columns(const Segment& s, const Flags* keep = nullptr) {
    std::vector<Column> C(size_t(s.L));
    par_for(size_t(s.L), [&](size_t _idx_j) {
        const auto j = static_cast<std::remove_cvref_t<decltype(s.L)>>(_idx_j);
        Column& c = C[size_t(j)];
        double all = 0, have = 0, lost = 0, before[5][5] = {}, behind[5][5] = {}, nb = 0, nh = 0;
        std::map<int, std::array<double, 4>> phase;
        for (int64_t i = 0; i < s.n; ++i) {
            if (keep && !(*keep)[size_t(i)]) continue;
            all += 1;
            const uint8_t x = s.at(i, j);
            if (x > PAD) {
                lost += x == NONE;
                continue;
            }
            c.f[x] += 1;
            have += 1;
            if (j > 0 && s.at(i, j - 1) <= PAD) {
                ++before[s.at(i, j - 1)][x];
                nb += 1;
            }
            if (j + 1 < s.L && s.at(i, j + 1) <= PAD) {
                ++behind[s.at(i, j + 1)][x];
                nh += 1;
            }
            if (x < PAD && !s.shift.empty()) ++phase[s.shift[size_t(i)]][x];
        }
        c.failed = 2 * lost > all;
        if (have == 0) return;
        c.none = 1 - have / all;
        c.same = c.top = 0;
        for (double& v : c.f) {
            v /= have;
            if (v > 0) c.bits -= v * std::log2(v);
            c.same += v * v;
            c.top = std::max(c.top, v);
        }
        for (int p = 0; p < 5; ++p) {
            c.left += *std::max_element(before[p], before[p] + 5) / std::max(1.0, nb);
            c.right += *std::max_element(behind[p], behind[p] + 5) / std::max(1.0, nh);
        }
        if (c.f[PAD] > 0) {
            double top = 0, sum = 0;
            for (auto& [d, v] : phase) {
                top += *std::max_element(v.begin(), v.end());
                sum += v[0] + v[1] + v[2] + v[3];
            }
            c.staged = sum > 0 && top >= KNOWN * sum;
        }
    });
    auto alone = [&](int j) { return C[size_t(j)].top >= HALF || C[size_t(j)].staged; };
    auto known = [&](int j) { return alone(j) || C[size_t(j)].left >= KNOWN || C[size_t(j)].right >= KNOWN; };
    for (int j = 0; j < s.L;) {
        if (!known(j)) {
            C[size_t(j++)].told = false;
            continue;
        }
        bool core = false;
        int e = j;
        for (; e < s.L && known(e); ++e) core |= alone(e) || (C[size_t(e)].left >= KNOWN && C[size_t(e)].right >= KNOWN);
        for (; j < e; ++j) C[size_t(j)].told = core;
    }
    // Equal-cluster-weight dominant-clone unmarking: group nearby soft-told columns (top < 0.95, bridging
    // internal non-told gaps <= 3 bp inside a <= 24-bp window so even 48% clones with 3..5 scattered told
    // columns are evaluated as one full barcode window!). Full-read TSO concatemers have 0 non-told columns
    // and/or zero cluster-0 outside diversity and are never unmarked.
    int n_free_cols = 0;
    for (int j = 0; j < s.L; ++j) if (!C[size_t(j)].told && C[size_t(j)].none <= 0.5) ++n_free_cols;
    if (n_free_cols >= 4) {
        auto soft_told = [&](int j) { return C[size_t(j)].told && C[size_t(j)].top >= HALF && C[size_t(j)].top < 0.95 && !C[size_t(j)].staged && C[size_t(j)].none <= 0.5; };
        for (int a = 0; a < s.L;) {
            if (!C[size_t(a)].told) { ++a; continue; }
            int b = a;
            int n_st = 0;
            bool has_hard = false;
            while (b < s.L) {
                if (C[size_t(b)].told) {
                    if (soft_told(b)) ++n_st; else has_hard = true;
                    ++b;
                    continue;
                }
                // Bridge up to 3 non-told interior columns inside a soft-only dominant-clone barcode window
                if (!has_hard) {
                    int nxt = b + 1;
                    while (nxt < s.L && nxt - b <= 3 && !C[size_t(nxt)].told) ++nxt;
                    if (nxt < s.L && nxt - a <= 24 && soft_told(nxt)) { b = nxt; continue; }
                }
                break;
            }
            if (!has_hard && n_st >= 3 && b - a <= 24) {
                int wa = a, wb = b;
                if (wb - wa < 6) while (wb - wa < 8) {
                    bool moved = false;
                    if (wa > 0 && !C[size_t(wa - 1)].told && C[size_t(wa - 1)].none <= 0.5) { --wa; moved = true; }
                    if (wb - wa < 8 && wb < s.L && !C[size_t(wb)].told && C[size_t(wb)].none <= 0.5) { ++wb; moved = true; }
                    if (!moved) break;
                }
                if (wb - wa >= 6 && wb - wa <= 24) {
                    std::vector<int> win;
                    win.reserve(size_t(wb - wa));
                    for (int z = wa; z < wb; ++z) win.push_back(z);
                    if (is_equal_cluster_diverse_pool(s, keep, win, C)) {
                        for (int z = a; z < b; ++z) if (soft_told(z)) C[size_t(z)].told = false;
                    }
                }
            }
            a = b;
        }
    }
    return C;
}
inline Code code(const Segment& s) {
    Code c;
    c.one.resize(size_t(s.L));
    c.two.resize(size_t(s.L));
    par_for_static(size_t(s.L), [&](size_t _idx_j) {
        const auto j = static_cast<std::remove_cvref_t<decltype(s.L)>>(_idx_j);
        double one[5] = {1, 1, 1, 1, 1e-3}, two[5][5];
        for (auto& r : two)
            for (int b = 0; b < 5; ++b) r[b] = b < PAD ? 0.25 : 1e-3;
        for (int64_t i = 0; i < s.n; ++i) {
            const uint8_t x = s.at(i, j);
            if (x > PAD) continue;
            ++one[x];
            if (j > 0 && s.at(i, j - 1) <= PAD) ++two[s.at(i, j - 1)][x];
        }
        const double t = std::accumulate(one, one + 5, 0.0);
        for (int b = 0; b < 5; ++b) c.one[size_t(j)][size_t(b)] = -std::log(one[b] / t);
        for (int p = 0; p < 5; ++p) {
            const double q = std::accumulate(two[p], two[p] + 5, 0.0);
            for (int b = 0; b < 5; ++b) c.two[size_t(j)][size_t(p)][size_t(b)] = -std::log(two[p][b] / q);
        }
    });
    return c;
}
inline double nats(const Segment& s, const Code& W, int64_t i, int j) {
    const uint8_t x = s.at(i, j), p = j > 0 ? s.at(i, j - 1) : uint8_t(NONE);
    return x > 3 ? 0 : p <= PAD ? W.two[size_t(j)][p][x] : W.one[size_t(j)][x];
}

// -------------------------------------------------------------------------------------------------- places and pieces

// The seeds of one read of a spot, in either direction alike: f(first column, code, hash, forward). Columns that `skip` names end a seed.
template <class Skip, class F> void seeds(const Segment& s, int64_t i, Skip skip, F&& f) {
    constexpr uint64_t mask = (uint64_t(1) << (2 * SEED)) - 1;
    uint64_t fwd = 0, rev = 0;
    int run = 0, in[4] = {0, 0, 0, 0};
    for (int j = 0; j < s.L; ++j) {
        const uint8_t c = s.at(i, j);
        if (c > 3 || skip(j)) {
            run = 0;
            in[0] = in[1] = in[2] = in[3] = 0;
            continue;
        }
        fwd = ((fwd << 2) | c) & mask;
        rev = (rev >> 2) | (uint64_t(3 - c) << (2 * (SEED - 1)));
        ++in[c];
        if (run >= SEED) --in[s.at(i, j - SEED)];
        if (++run < SEED || std::max({in[0], in[1], in[2], in[3]}) >= LOW) continue;
        const uint64_t k = std::min(fwd, rev);
        f(j + 1 - SEED, k, mix(k + 1), fwd <= rev);
    }
}

// Names of the place an insert comes from: of its eight seeds with the smallest hashes the four that most reads share. An
// insert too short for a seed is its own name. What all reads share says no place, unless an insert holds nothing else: then
// few transcripts, each read from one base on, make up the library.
inline Places places(const Segment& m, const std::vector<Column>& C) {
    constexpr int R = 8;
    const size_t n = size_t(m.n);
    std::vector<std::array<uint64_t, R>> least(n);
    par_for_static(size_t(n), [&](size_t _idx_i) {
        const auto i = static_cast<std::remove_cvref_t<decltype(n)>>(_idx_i);
        std::array<uint64_t, R> h;
        h.fill(~uint64_t(0));
        least[i].fill(0);
        auto keep = [&](int, uint64_t k, uint64_t x, bool) {
            if (x >= h[R - 1] || std::find(h.begin(), h.end(), x) != h.end()) return;
            int p = R - 1;
            while (p > 0 && h[size_t(p - 1)] > x) {
                h[size_t(p)] = h[size_t(p - 1)];
                least[i][size_t(p)] = least[i][size_t(p - 1)];
                --p;
            }
            h[size_t(p)] = x;
            least[i][size_t(p)] = k + 1;
        };
        seeds(m, int64_t(i), [&](int j) { return C[size_t(j)].told; }, keep);
        if (least[i][0]) return;
        uint64_t all = 7;
        int have = 0;
        for (int j = 0; j < m.L; ++j)
            if (m.at(int64_t(i), j) < 4 && !C[size_t(j)].told) {
                all = mix(all * 5 + m.at(int64_t(i), j));
                ++have;
            }
        if (have >= SEED / 2)
            least[i][0] = all | uint64_t(1) << 63;
        else
            seeds(m, int64_t(i), [](int) { return false; }, keep);
    });
    Names name(4 * n);
    Ids many;
    auto call = [&](uint64_t k) {
        const int32_t v = name(k);
        if (size_t(v) >= many.size()) many.push_back(0);
        ++many[size_t(v)];
        return v;
    };
    std::vector<std::array<int32_t, R>> id(n);
    for (size_t i = 0; i < n; ++i)
        for (size_t q = 0; q < R; ++q) id[i][q] = least[i][q] ? call(least[i][q]) : -1;
    Places P;
    P.id.resize(n);
    for (size_t i = 0; i < n; ++i) {
        auto reads = [&](int32_t v) { return v >= 0 ? many[size_t(v)] : 0; };
        std::stable_sort(id[i].begin(), id[i].end(), [&](int32_t a, int32_t b) { return reads(a) > reads(b); });
        std::copy(id[i].begin(), id[i].begin() + 4, P.id[i].begin());
    }
    return P;
}
inline bool one_place(const Places& P, size_t a, size_t b) {
    for (int32_t x : P.id[a])
        for (int32_t y : P.id[b])
            if (x >= 0 && x == y) return true;
    return false;
}

// Reads whose first L free bases are those of an earlier read, but for one error and one more in every fifty. By read:
// that earlier read, or -1.
inline std::vector<int64_t> twins(const std::vector<std::pair<const Segment*, int>>& free, size_t L, int64_t n) {
    std::vector<int64_t> of(size_t(n), -1);
    const int most = 1 + int(L) / 50;
    const size_t parts = size_t(most) + 1;  // one of the parts is free of errors
    std::vector<uint8_t> x(size_t(n) * L);
    for (size_t j = 0; j < L; ++j)
        for (int64_t i = 0; i < n; ++i) x[size_t(i) * L + j] = free[j].first->at(i, free[j].second);
    std::vector<std::unordered_map<uint64_t, std::vector<int64_t>>> at(parts);
    for (int64_t i = 0; i < n; ++i) {
        const uint8_t* r = &x[size_t(i) * L];
        uint64_t key[8];
        for (size_t p = 0; p < parts; ++p) {
            key[p] = 5;
            for (size_t j = p * L / parts; j < (p + 1) * L / parts; ++j) key[p] = mix(key[p] * 7 + r[j]);
        }
        for (size_t p = 0; p < parts && of[size_t(i)] < 0; ++p) {
            auto it = at[p].find(key[p]);
            if (it == at[p].end()) continue;
            const auto& v = it->second;
            for (size_t q = v.size() > 512 ? v.size() - 512 : 0; q < v.size(); ++q) {  // the last 512 are enough
                const uint8_t* t = &x[size_t(v[q]) * L];
                int bad = 0;
                for (size_t j = 0; j < L && bad <= most; ++j) bad += r[j] != t[j];
                if (bad <= most) {
                    of[size_t(i)] = v[q];
                    break;
                }
            }
        }
        if (of[size_t(i)] < 0)
            for (size_t p = 0; p < parts; ++p) at[p][key[p]].push_back(i);
    }
    return of;
}

// The segments of the reads as pieces of earlier reads.
struct Pieces {
    std::vector<float> saves;  // by read and by column asked for: nats saved when the read from there on is a piece
    std::vector<Vec> cover;  // by column asked for, by column: reads whose best piece from there on covers it
    double found = 0, in_place = 0;
    int free =
        0;  // share of the reads that are pieces; share that lies in the same columns, of the pieces of this same segment; free bases of the median piece
};
// To say which piece takes the log of all places it could begin at, and one bit for its direction; a base that differs,
// the log of three hundred. Bases that their column tells say nothing: a linker is no insert. from: the columns asked for,
// 0 first. A source that is alike in the same columns from within the first word on says nothing: it is a copy, or a read of
// the same cell. So may be one that is alike from the first base on, in other columns: behind column 0 it says nothing.
inline std::vector<Pieces> pieces(const std::vector<Segment>& S, const std::vector<std::vector<Column>>& C,
                                  const std::vector<Code>& W, const std::vector<int64_t>& R,
                                  const std::vector<std::vector<int>>& from) {
    struct Hit {
        uint64_t h;
        uint32_t r;
        int16_t at;
        uint8_t s, forward;
    };  // a seed of a read
    struct Source {
        uint32_t r;
        int16_t d;
        uint8_t s, turned;
    };  // an earlier read, and how it lies
    constexpr size_t BINS = 256;
    const double miss = std::log(3 / ERROR), hit = -std::log(1 - ERROR);
    const size_t m = S.size(), N = R.size();
    double width = 0;
    for (auto& s : S) width += s.L;
    // One seed in four, by its hash; of the earlier reads that hold it the first and the last are asked.
    std::vector<std::vector<Hit>> bin(BINS);
    {
        const int nw = current_team() ? current_team()->size() : 1;
        std::vector<std::vector<std::vector<Hit>>> per_w(static_cast<size_t>(nw), std::vector<std::vector<Hit>>(BINS));
        par_workers([&](int w, int n_w) {
            auto& mine = per_w[size_t(w)];
            const size_t lo = (N * size_t(w)) / size_t(n_w);
            const size_t hi = (N * size_t(w + 1)) / size_t(n_w);
            for (size_t r = lo; r < hi; ++r)
                for (size_t s = 0; s < m; ++s)
                    seeds(
                        S[s], R[r], [](int) { return false; },
                        [&](int j, uint64_t, uint64_t x, bool forward) {
                            if (x % 4 == 0)
                                mine[(x >> 2) % BINS].push_back({x, uint32_t(r), int16_t(j), uint8_t(s), uint8_t(forward)});
                        });
        });
        for (int w = 0; w < nw; ++w)
            for (size_t q = 0; q < BINS; ++q) bin[q].insert(bin[q].end(), per_w[size_t(w)][q].begin(), per_w[size_t(w)][q].end());
    }
    std::vector<std::vector<std::pair<uint64_t, Source>>> found(BINS);
    par_for(size_t(BINS), [&](size_t _idx_q) {
        const auto q = static_cast<std::remove_cvref_t<decltype(BINS)>>(_idx_q);
        auto& B = bin[q];
        std::sort(B.begin(), B.end(),
                  [](const Hit& a, const Hit& b) { return std::tie(a.h, a.r, a.s, a.at) < std::tie(b.h, b.r, b.s, b.at); });
        for (size_t a = 0, e = 0; a < B.size(); a = e) {
            size_t last = a;  // one behind the seed's last hit in an earlier read
            for (e = a; e < B.size() && B[e].h == B[a].h; ++e) {
                if (e > a && B[e].r != B[e - 1].r) last = e;
                if (last == a) continue;
                for (size_t v : {last - 1, a}) {
                    const Hit &x = B[e], &y = B[v];
                    const bool turned = x.forward != y.forward;
                    found[q].push_back({uint64_t(x.r) * m + x.s,
                                        {y.r, int16_t(turned ? y.at + SEED - 1 + x.at : y.at - x.at), y.s, uint8_t(turned)}});
                    if (last - 1 == a) break;
                }
            }
        }
        std::vector<Hit>().swap(B);
    });
    std::vector<size_t> first(N * m + 1, 0);
    for (auto& v : found)
        for (auto& p : v) ++first[p.first + 1];
    std::partial_sum(first.begin(), first.end(), first.begin());
    std::vector<Source> F(first.back());
    {
        auto at = first;
        for (auto& v : found) {
            for (auto& p : v) F[at[p.first]++] = p.second;
            std::vector<std::pair<uint64_t, Source>>().swap(v);
        }
    }

    std::vector<Pieces> out(m);
    std::vector<int> free(N * m, -1);
    std::vector<uint8_t> still(N * m, 0);
    for (size_t s = 0; s < m; ++s) {
        out[s].saves.assign(N * from[s].size(), 0.0f);
        out[s].cover.assign(from[s].size(), Vec(size_t(S[s].L) + 1, 0.0));
    }
    {
        const int nw = current_team() ? current_team()->size() : 1;
        std::vector<std::vector<std::vector<Vec>>> per_cover(static_cast<size_t>(nw));
        for (int w = 0; w < nw; ++w)
            for (auto& p : out) per_cover[size_t(w)].push_back(p.cover);
        std::atomic<size_t> next_r{0};
        par_workers([&](int w, int) {
            Vec top, now;
            std::vector<std::array<int, 2>> span, here;
            auto& cover = per_cover[size_t(w)];
            for (;;) {
                const size_t r0 = next_r.fetch_add(256, std::memory_order_relaxed);
                if (r0 >= N) break;
                const size_t r1 = std::min(N, r0 + 256);
                for (size_t r = r0; r < r1; ++r)
            for (size_t s = 0; s < m; ++s) {
                const auto a = F.begin() + std::ptrdiff_t(first[r * m + s]), b = F.begin() + std::ptrdiff_t(first[r * m + s + 1]);
                if (a == b) continue;
                auto order = [](const Source& x, const Source& y) {
                    return std::tie(x.r, x.s, x.turned, x.d) < std::tie(y.r, y.s, y.turned, y.d);
                };
                std::sort(a, b, order);
                std::array<std::pair<std::ptrdiff_t, const Source*>, 6> best{};  // the six sources with most seeds
                for (auto p = a, q = a; p < b; p = q) {
                    while (q < b && !order(*p, *q)) ++q;
                    std::pair<std::ptrdiff_t, const Source*> v{q - p, &*p};
                    for (auto& t : best)
                        if (v.first > t.first) std::swap(v, t);
                }
                const int L = S[s].L;
                const double where = std::log(2.0 * double(r + 1) * width);
                top.assign(size_t(L), 0.0);
                span.assign(size_t(L), {0, 0});
                double most = 0;
                int lo = 0, hi = 0;
                for (auto& [seeds_shared, f] : best)
                    if (seeds_shared > 0) {
                        // now[j]: the best stretch of this source from column j on, less what it takes to name it
                        const Segment& t = S[f->s];
                        double e = 0, sum = -1e300;
                        int end = 0, l = 0, h = 0;
                        now.assign(size_t(L), 0.0);
                        here.assign(size_t(L), {0, 0});
                        for (int j = L - 1; j >= 0; --j) {
                            const int z = f->turned ? f->d - j : j + f->d;
                            const bool inside = z >= 0 && z < t.L;
                            const uint8_t x = S[s].at(R[r], j), y = inside ? t.at(R[f->r], z) : uint8_t(NONE);
                            if (!inside || x == PAD || y == PAD)
                                e = 0;
                            else if (x < PAD && y < PAD && !C[s][size_t(j)].told) {
                                if (e <= 0) {
                                    e = 0;
                                    end = j + 1;
                                }
                                e += nats(S[s], W[s], R[r], j) - (x == (f->turned ? 3 - y : y) ? hit : miss);
                                if (e > sum) {
                                    sum = e;
                                    l = j;
                                    h = end;
                                }
                            }
                            now[size_t(j)] = sum - where;
                            here[size_t(j)] = {l, h};
                        }
                        if (now[0] > most) {
                            most = now[0];
                            lo = l;
                            hi = h;
                            still[r * m + s] = f->s != s ? 0 : !f->turned && f->d == 0 ? 2 : 1;
                        }
                        const bool same = f->s == s && !f->turned && f->d == 0 && from[s].size() > 1 && l < from[s][1];
                        for (int j = 0; j < L && !same; ++j)
                            if ((j == 0 || l > 0) && now[size_t(j)] > top[size_t(j)]) {
                                top[size_t(j)] = now[size_t(j)];
                                span[size_t(j)] = here[size_t(j)];
                            }
                    }
                for (size_t c = 0; c < from[s].size(); ++c)
                    if (from[s][c] < L) {
                        const size_t j = size_t(from[s][c]);
                        out[s].saves[r * from[s].size() + c] = float(top[j]);
                        if (top[j] > 0) {
                            auto [a, b] = span[j];
                            double by_chance = std::log(
                                double(best.size()));  // the source that agrees farthest does so by chance in its last bases
                            if (a > int(j))
                                for (; a < b && by_chance > 0; ++a)
                                    if (S[s].at(R[r], a) < PAD && !C[s][size_t(a)].told) by_chance -= nats(S[s], W[s], R[r], a);
                            cover[s][c][size_t(a)] += 1;
                            cover[s][c][size_t(b)] -= 1;
                        }
                    }
                if (most > 0) {
                    int& f = free[r * m + s];
                    f = 0;
                    for (int j = lo; j < hi; ++j) f += !C[s][size_t(j)].told && C[s][size_t(j)].none <= 0.5;
                }
            }
            }
        });
        for (int w = 0; w < nw; ++w)
            for (size_t s = 0; s < m; ++s)
                for (size_t c = 0; c < per_cover[size_t(w)][s].size(); ++c)
                    for (size_t j = 0; j < per_cover[size_t(w)][s][c].size(); ++j)
                        out[s].cover[c][j] += per_cover[size_t(w)][s][c][j];
    }
    for (Pieces& p : out)
        for (Vec& c : p.cover) std::partial_sum(c.begin(), c.end(), c.begin());
    for (size_t s = 0; s < m; ++s) {
        std::vector<int> f;
        double in_place = 0, here = 0;
        for (size_t r = 0; r < N; ++r)
            if (free[r * m + s] >= 0) {
                f.push_back(free[r * m + s]);
                in_place += still[r * m + s] == 2;
                here += still[r * m + s] > 0;
            }
        if (f.empty()) continue;
        std::nth_element(f.begin(), f.begin() + std::ptrdiff_t(f.size() / 2), f.end());
        out[s].found = double(f.size()) / double(N);
        out[s].in_place = here > 0 ? in_place / here : 0;
        out[s].free = f[f.size() / 2];
    }
    return out;
}

// --------------------------------------------------------------------------------------------------------------- words

// Nats saved by writing the stretch [from + a, from + b] as repeats of a list, for every a and b of a run of L columns.
// Reads of one place that share the value count once.
inline Vec gains(const Segment& s, const Code& W, const Places& P, const Flags& use, int from, int L) {
    const size_t n = size_t(s.n);
    Vec out(size_t(L) * size_t(L), 0.0);
    {
        std::atomic<int> next_a{0};
        par_workers([&](int, int) {
            Ids g(n), child, size;
            Vec I, I2;
            std::vector<uint8_t> last, last2;
            Seen seen(n);  // the values so far: nats and last letter of each
            for (;;) {
                const int a = next_a.fetch_add(1, std::memory_order_relaxed);
                if (a >= L) break;
            for (size_t i = 0; i < n; ++i) g[i] = use[i] ? 0 : -1;
            I.assign(1, 0.0);
            last.assign(1, 0);
            for (int b = a; b < L; ++b) {
                const uint8_t* x = s.col(from + b);
                const auto& one = W.one[size_t(from + b)];
                const auto& two = W.two[size_t(from + b)];
                child.assign(I.size() * 5, -1);
                size.clear();
                I2.clear();
                last2.clear();
                seen.clear();
                double m = 0;
                for (size_t i = 0; i < n; ++i) {
                    if (g[i] < 0) continue;
                    if (x[i] > PAD) {
                        g[i] = -1;
                        continue;
                    }
                    const size_t v = size_t(g[i]);
                    int32_t& t = child[v * 5 + x[i]];
                    if (t < 0) {
                        t = int32_t(size.size());
                        size.push_back(0);
                        I2.push_back(I[v] + (b == a ? one[x[i]] : two[last[v]][x[i]]));
                        last2.push_back(x[i]);
                    }
                    g[i] = t;
                    if (seen.add(pair_key(t, P.id[i][0]))) {
                        ++size[size_t(t)];
                        m += 1;
                    }
                }
                I.swap(I2);
                last.swap(last2);
                double s1 = 0, saved = 0;
                const double K = double(size.size());
                for (size_t v = 0; v < size.size(); ++v) {
                    s1 += log_factorial(size[v] - 1);
                    saved += (size[v] - 1) * I[v];
                }
                out[size_t(a) * size_t(L) + size_t(b)] = partition(m, K, s1) + saved;
                if (K >= m - 1) break;  // no value is left that repeats
            }
            }
        });
    }
    return out;
}
inline std::vector<std::pair<int, int>> cut(const Vec& G, int L, double cost) {  // the stretches that save most together
    Vec best(size_t(L) + 1, 0.0);
    std::vector<int> from(size_t(L) + 1, -1);
    for (int b = 1; b <= L; ++b) {
        best[size_t(b)] = best[size_t(b - 1)];
        for (int a = 0; a < b; ++a) {
            const double g = G[size_t(a) * size_t(L) + size_t(b - 1)] - cost;
            if (g > 0 && best[size_t(a)] + g > best[size_t(b)]) {
                best[size_t(b)] = best[size_t(a)] + g;
                from[size_t(b)] = a;
            }
        }
    }
    std::vector<std::pair<int, int>> o;
    for (int b = L; b > 0;) {
        if (from[size_t(b)] < 0)
            --b;
        else {
            o.push_back({from[size_t(b)], b});
            b = from[size_t(b)];
        }
    }
    std::reverse(o.begin(), o.end());
    return o;
}
inline void read_values(const Segment& s, const Code& W, Word& w) {
    const size_t n = size_t(s.n);
    Names name(n);
    w.id.assign(n, -1);
    w.info.clear();
    for (size_t i = 0; i < n; ++i) {
        uint64_t h = 1469598103934665603ULL;
        double I = 0;
        bool ok = true;
        for (int j = w.a; j < w.b && ok; ++j) {
            const uint8_t x = s.at(int64_t(i), j);
            ok = x <= PAD;
            if (ok) {
                h = mix(h * 7 + x);
                I += j == w.a ? W.one[size_t(j)][x] : W.two[size_t(j)][s.at(int64_t(i), j - 1)][x];
            }
        }
        if (!ok) continue;
        w.id[i] = name(h);
        if (size_t(w.id[i]) == w.info.size()) w.info.push_back(I);
    }
    w.values = name.size();
}
// One read for every pair of value and place, if any of the place's names tells.
inline Flags once(const Ids& t, const Places& P, const Flags& use) {
    Flags k(t.size(), 0);
    Seen seen(4 * t.size());
    for (size_t i = 0; i < t.size(); ++i)
        if (t[i] >= 0 && use[i]) {
            k[i] = 1;
            for (int32_t p : P.id[i])
                if (p >= 0 && !seen.add(pair_key(t[i], p))) k[i] = 0;
        }
    return k;
}
// Nats saved by a name made of these words, on the reads k: its values t are repeats of cells, and a cell's words are
// repeats of lists.
inline double evidence(const std::vector<const Word*>& w, const Ids& t, const Flags& k) {
    Ids size;
    std::vector<size_t> first;
    for (size_t i = 0; i < t.size(); ++i) {
        if (t[i] < 0 || !k[i]) continue;
        const size_t v = size_t(t[i]);
        if (v >= size.size()) {
            size.resize(v + 1, 0);
            first.resize(v + 1, 0);
        }
        if (!size[v]++) first[v] = i;
    }
    double e = partition(size);
    for (const Word* v : w) {
        Ids list(size_t(v->values), 0);
        for (size_t a = 0; a < size.size(); ++a)
            if (size[a] > 0) {
                const size_t x = size_t(v->id[first[a]]);
                e += (size[a] - 1) * v->info[x];
                if (w.size() > 1 && list[x]++) e += v->info[x];
            }
        if (w.size() > 1) e += partition(list);
    }
    return e;
}
// Nats that a group (reads of one place, or of one name) tells about a value: a read repeats the value of an earlier read
// of its group, or draws one from the list, at the best of all rates.
inline double tells(const Ids& group, const Ids& id, const Flags& k, double* could = nullptr) {
    Ids have(id.size(), -1);
    double n = 0;
    for (size_t i = 0; i < id.size(); ++i)
        if (k[i] && id[i] >= 0) {
            have[i] = id[i];
            n += 1;
        }
    const Ids size = count(have);
    std::unordered_map<uint64_t, int32_t> same;
    std::unordered_map<int32_t, int32_t> all;
    std::vector<std::array<double, 3>> draw;
    for (size_t i = 0; i < id.size(); ++i)
        if (have[i] >= 0 && group[i] >= 0) {
            const double s = same[pair_key(id[i], group[i])]++, a = all[group[i]]++;
            draw.push_back({s, a, n / size[size_t(id[i])]});
        }
    double top = 0;
    for (int q = -6; q <= 20; ++q) {
        const double u = std::exp2(q);
        double e = 0;
        for (auto& [s, a, rare] : draw) e += std::log((s * rare + u) / (a + u));
        top = std::max(top, e);
    }
    if (could) {
        *could = 0;
        for (auto& [s, a, rare] : draw)
            if (a > 0) *could += std::log(rare);
    }
    return top;
}
// The same if a read takes a value that other groups hold beside that of an earlier read of its group: the values of a
// group's kind.
inline double tells_by_kind(const Ids& group, const Ids& id, const Flags& k) {
    Ids have(id.size(), -1);
    double n = 0;
    for (size_t i = 0; i < id.size(); ++i)
        if (k[i] && id[i] >= 0) {
            have[i] = id[i];
            n += 1;
        }
    const Ids size = count(have);
    std::unordered_map<int32_t, Ids> all;
    for (size_t i = 0; i < id.size(); ++i)
        if (have[i] >= 0 && group[i] >= 0) all[group[i]].push_back(id[i]);
    std::unordered_map<uint64_t, double> beside;
    std::unordered_map<int32_t, double> held;  // pairs of values in one group; reads of each value in groups of two or more
    for (auto& [g, v] : all)
        if (v.size() > 1)
            for (size_t i = 0; i < v.size(); ++i) {
                held[v[i]] += 1;
                for (size_t j = 0; j < v.size(); ++j)
                    if (i != j) beside[pair_key(v[i], v[j])] += 1 / double(v.size() - 1);
            }
    constexpr int GRID = 27;
    Vec e(GRID, 0.0);
    for (auto& [g, v] : all)
        if (v.size() > 1) {
            std::map<int32_t, double> here;
            for (int32_t x : v) here[x] += 1;  // this group's own part is taken out
            for (size_t j = 1; j < v.size(); ++j) {
                const double p = size[size_t(v[j])] / n;
                std::array<double, GRID> s{};
                for (size_t i = 0; i < j; ++i) {
                    const double own = here[v[i]],
                                 both = beside[pair_key(v[i], v[j])] - own * (here[v[j]] - (v[i] == v[j])) / double(v.size() - 1),
                                 of = held[v[i]] - own;
                    for (int q = 0; q < GRID; ++q) {
                        const double u = std::exp2(q - 6);
                        s[size_t(q)] += (std::max(0.0, both) / p + u) / (of + u);
                    }
                }
                for (int q = 0; q < GRID; ++q) e[size_t(q)] += std::log(s[size_t(q)] / double(j));
            }
        }
    return std::max(0.0, *std::max_element(e.begin(), e.end()));
}
// Of the pairs of these reads with the same value, which share is alike by chance? Judged from the pairs that differ in
// one column only. The commonest values, up to a tenth of the reads, have no say: one adapter read over and over is no
// list. none: the answer if no pair is left.
inline double chance(const Segment& s, const std::vector<Column>& C, const Word& w, const std::vector<int64_t>& reads,
                     double none) {
    Ids size(size_t(w.values), 0), order(size_t(w.values));
    std::iota(order.begin(), order.end(), 0);
    for (int64_t i : reads) ++size[size_t(w.id[size_t(i)])];
    std::sort(order.begin(), order.end(), [&](int32_t a, int32_t b) {
        return size[size_t(a)] != size[size_t(b)] ? size[size_t(a)] > size[size_t(b)] : a < b;
    });
    Flags out(size.size(), 0);
    double gone = 0, same = 0;
    for (int32_t v : order) {
        if (gone >= 0.1 * double(reads.size())) break;
        gone += size[size_t(v)];
        out[size_t(v)] = 1;
    }
    for (size_t v = 0; v < size.size(); ++v)
        if (!out[v]) same += 0.5 * size[v] * (size[v] - 1.0);
    if (same < 1) return none;
    std::vector<int64_t> R;
    for (int64_t i : reads)
        if (!out[size_t(w.id[size_t(i)])]) R.push_back(i);
    const int len = w.b - w.a;
    Vec by(size_t(len), -1.0);
    par_for(size_t(len), [&](size_t _idx_j) {
        const auto j = static_cast<std::remove_cvref_t<decltype(len)>>(_idx_j);
        const Column& c = C[size_t(w.a + j)];
        if (c.bits < 1) return;  // a column that hardly varies is no judge
        std::unordered_map<uint64_t, double> rest;
        rest.reserve(R.size());
        double pairs = 0;
        for (int64_t i : R) {
            uint64_t h = 99;
            for (int z = 0; z < len; ++z)
                if (z != j) h = mix(h * 7 + s.at(i, w.a + z));
            pairs += rest[h]++;
        }
        by[size_t(j)] = (pairs - same) * c.same / (1 - c.same);
    });
    double t = 0, m = 0;
    for (double v : by)
        if (v >= 0) {
            t += v;
            m += 1;
        }
    return m > 0 ? std::min(1.0, t / m / same) : 1;
}
// Do these reads agree in column j when they share the value t? 0: no more than chance, 1: always. PAD counts as a letter
// (letters: 5) or not at all (4). A read that has ended agrees with none.
inline double agree(const Segment& s, int j, const Ids& t, const Flags* k, int letters) {
    std::vector<std::array<int32_t, 6>> c(count(t).size(), {0, 0, 0, 0, 0, 0});
    for (int64_t i = 0; i < s.n; ++i)
        if (t[size_t(i)] >= 0 && (!k || (*k)[size_t(i)])) {
            const uint8_t x = s.at(i, j);
            if (x < letters || x == END) ++c[size_t(t[size_t(i)])][x == END ? 5 : x];
        }
    double sum = 0, m = 0, f[5] = {0, 0, 0, 0, 0};
    for (auto& v : c) {
        const double q = std::accumulate(v.begin(), v.end(), 0.0);
        if (q < 2) continue;
        for (int b = 0; b < 5; ++b) {
            sum += v[size_t(b)] * (v[size_t(b)] - 1.0) / (q - 1);
            f[b] += v[size_t(b)];
        }
        m += q;
    }
    double by_chance = 0;
    for (double v : f) by_chance += (v / std::max(1.0, m)) * (v / std::max(1.0, m));
    return m >= 20 && by_chance < 0.98 ? (sum / m - by_chance) / (1 - by_chance) : 0;
}
// How many reads of these groups are copies that go on to agree in column j? Reads of a group agree so far; what they agree
// in by chance is learned from all reads that hold the same three letters before it. noise: three standard errors.
inline double copies(const Segment& s, int j, const Ids& t, const std::vector<int>& before, double* noise) {
    std::vector<std::array<int32_t, 5>> c(count(t).size(), {0, 0, 0, 0, 0});
    std::array<std::array<double, 4>, 64> f{};
    for (int64_t i = 0; i < s.n; ++i)
        if (t[size_t(i)] >= 0 && s.at(i, j) < PAD) {
            int w = 0;
            for (int b : before) w = w * 4 + (s.at(i, b) & 3);
            auto& v = c[size_t(t[size_t(i)])];
            ++v[s.at(i, j)];
            v[4] = w;
            f[size_t(w)][s.at(i, j)] += 1;
        }
    double agree = 0, chance = 0, reads = 0, groups = 0;
    for (auto& v : c) {
        const double q = v[0] + v[1] + v[2] + v[3];
        if (q < 2) continue;
        const auto& p = f[size_t(v[4])];
        const double all = p[0] + p[1] + p[2] + p[3];
        double same = 0;
        for (size_t b = 0; b < 4; ++b) {
            agree += v[b] * (v[b] - 1.0) / (q - 1);
            same += p[b] * p[b] / (all * all);
        }
        chance += q * same;
        reads += q;
        groups += 1;
    }
    *noise = 3 * std::sqrt(groups);
    return reads > chance ? (agree - chance) / (1 - chance / reads) : 0;
}
// Nats saved on a column of the reads R when the cell tells its bases.
inline double told_by_cell(const Segment& s, const Code& W, int j, const Ids& t, size_t cells, const std::vector<int64_t>& R) {
    double p[5] = {0.25, 0.25, 0.25, 0.25, 0.25}, n = 1.25, e = 0;
    for (int64_t i : R)
        if (t[size_t(i)] >= 0 && s.at(i, j) <= PAD) {
            ++p[s.at(i, j)];
            n += 1;
        }
    std::vector<std::array<int32_t, 6>> c(cells, {0, 0, 0, 0, 0, 0});
    for (int64_t i : R) {
        const uint8_t x = s.at(i, j);
        if (t[size_t(i)] < 0 || x > PAD) continue;
        auto& v = c[size_t(t[size_t(i)])];
        e += std::log((v[x] + p[x] / n) / (v[5] + 1.0)) + nats(s, W, i, j);
        ++v[x];
        ++v[5];
    }
    return std::max(0.0, e);
}

// --------------------------------------------------------------------------------------------------------------- moves

// Reads whose layout begins later or earlier than others': the constant bases tell. A phase is the number of bases a read
// has in excess of the shortest beginning.
class Phases {
    static constexpr int K = 4, WORDS = 256;  // a linker shows by words of four bases
    struct Model {
        Vec bits;
        std::map<int, double> prior;
    };  // bits a base gains in a column given the one before it, against two bits a base; log2 share of each phase
    const Segment& s;
    const int view;
    std::vector<int64_t> R;  // ten thousand reads are enough to learn from

    uint8_t at(int64_t i, int j) const { return j < s.L && s.at(i, j) < PAD ? s.at(i, j) : uint8_t(PAD); }
    Model learn(const std::vector<int>& phase) const {
        Model q;
        Vec c(size_t(view) * 25, 0.0);
        double all = 0;
        for (size_t r = 0; r < R.size(); ++r)
            if (phase[r] >= 0) {
                q.prior[phase[r]] += 1;
                all += 1;
                for (int j = 0, p = PAD; j < view; ++j) {
                    const int x = at(R[r], phase[r] + j);
                    if (x < PAD) c[size_t(j * 25 + p * 5 + x)] += 1;
                    p = x;
                }
            }
        q.bits.assign(c.size(), 0.0);
        for (int j = 0; j < view; ++j) {
            double a[4] = {0.25, 0.25, 0.25, 0.25}, t = 1;
            for (int p = 0; p < 5; ++p)
                for (int b = 0; b < 4; ++b) {
                    a[b] += c[size_t(j * 25 + p * 5 + b)];
                    t += c[size_t(j * 25 + p * 5 + b)];
                }
            for (int p = 0; p < 5; ++p) {
                const double* v = &c[size_t(j * 25 + p * 5)];
                const double u = v[0] + v[1] + v[2] + v[3] + 4;
                for (int b = 0; b < 4; ++b) q.bits[size_t(j * 25 + p * 5 + b)] = std::log2((v[b] + 4 * a[b] / t) / u) + 2;
            }
        }
        for (auto& [o, v] : q.prior) v = std::log2(v / all);
        return q;
    }
    double score(const Model& q, int64_t i, int phase) const {
        double e = 0;
        for (int j = 0, p = PAD; j < view; ++j) {
            const int x = at(i, phase + j);
            if (x < PAD) e += q.bits[size_t(j * 25 + p * 5 + x)];
            p = x;
        }
        return e;
    }
    std::pair<double, int> best(const Model& q, int64_t i) const {
        std::pair<double, int> top{-1e300, 0};
        for (auto [o, v] : q.prior) {
            const double e = v + score(q, i, o);
            if (e > top.first) top = {e, o};
        }
        return top;
    }
    struct Anchor {
        double reads = 0;
        int word = 0;
        std::vector<int> places;
    };  // a word that lies at two or more places, each beyond chance in two reads of a hundred
    std::vector<Anchor> anchors(Vec& N) const {
        const double M = double(R.size());
        N.assign(size_t(WORDS * view), 0.0);
        Vec f(size_t(view) * 4, 0.0);
        for (int64_t i : R)
            for (int j = 0, w = 0, run = 0; j < view; ++j) {
                const uint8_t x = at(i, j);
                if (x > 3) {
                    run = 0;
                    continue;
                }
                f[size_t(j * 4 + x)] += 1 / M;
                w = ((w << 2) | x) & (WORDS - 1);
                if (++run >= K) N[size_t(w * view + j + 1 - K)] += 1;
            }
        std::vector<Anchor> o;
        for (int w = 0; w < WORDS; ++w) {
            Anchor a;
            a.word = w;
            double most = 0;
            for (int p = 0; p + K <= view; ++p) {
                double e = M;
                for (int j = 0; j < K; ++j) e *= f[size_t((p + j) * 4 + (w >> (2 * (K - 1 - j)) & 3))];
                const double d = N[size_t(w * view + p)] - e;
                if (d > FEW * M && d > e) {
                    a.reads += d;
                    most = std::max(most, d);
                    a.places.push_back(p);
                }
            }
            if (a.places.size() > 1 && most < 0.95 * a.reads && a.places.back() - a.places.front() <= STAGGER)
                o.push_back(std::move(a));
        }
        std::sort(o.begin(), o.end(),
                  [](const Anchor& a, const Anchor& b) { return a.reads != b.reads ? a.reads > b.reads : a.word < b.word; });
        if (o.size() > 16) o.resize(16);
        return o;
    }

public:
    // The reads learned from are spread as evenly as can be over the places they come from: one transcript read over and
    // over, always from the same base on, is no linker.
    Phases(const Segment& segment, const Places& P) : s(segment), view(std::min(segment.L, 100)) {
        std::unordered_map<int32_t, int32_t> seen;
        std::vector<std::array<uint64_t, 3>> order;
        for (int64_t i = 0; i < s.n; ++i)
            order.push_back({uint64_t(seen[P.id[size_t(i)][0]]++), mix(uint64_t(i) + 1), uint64_t(i)});
        if (order.size() > 10000) {
            std::nth_element(order.begin(), order.begin() + 10000, order.end());
            order.resize(10000);
        }
        for (const auto& o : order) R.push_back(int64_t(o[2]));
        std::sort(R.begin(), R.end());
    }
    // The phase of every read, or nothing if the reads are written shortest as they are.
    std::vector<int> find() const {
        if (view < 3 * K) return {};
        Vec N;
        const std::vector<Anchor> candidates = anchors(N);
        const Model still = learn(std::vector<int>(R.size(), 0));
        double least = 0, most = -1e300;
        for (int64_t i : R) least += score(still, i, 0);
        Model take;
        for (const Anchor& a : candidates) {
            std::vector<int> phase(R.size(), -1);
            for (size_t r = 0; r < R.size(); ++r) {
                double top = -1;
                for (int p : a.places) {
                    bool is = true;
                    for (int j = 0; j < K; ++j) is &= at(R[r], p + j) == (a.word >> (2 * (K - 1 - j)) & 3);
                    if (is && N[size_t(a.word * view + p)] > top) {
                        top = N[size_t(a.word * view + p)];
                        phase[r] = p - a.places.front();
                    }
                }
            }
            Model q;
            double e = 0;
            for (int it = 0; it < 8; ++it) {
                q = learn(phase);
                bool moved = false;
                e = 0;
                for (size_t r = 0; r < R.size(); ++r) {
                    const auto [v, o] = best(q, R[r]);
                    moved |= o != phase[r];
                    phase[r] = o;
                    e += v;
                }
                if (!moved) break;
            }
            for (int o : phase) e -= q.prior[o];  // the moves are paid by the cell, later
            if (e > std::max(least, most)) {
                most = e;
                take = std::move(q);
            }
        }
        if (take.prior.empty()) return {};
        std::vector<int> phase(size_t(s.n), 0);
        auto assign = [&] {
            par_for_static(size_t(s.n), [&](size_t _idx_i) { const auto i = static_cast<std::remove_cvref_t<decltype(s.n)>>(_idx_i); phase[size_t(i)] = best(take, i).second; });
        };
        assign();
        std::map<int, double> size;
        for (int o : phase) size[o] += 1;
        for (auto it = take.prior.begin(); it != take.prior.end();)
            it = size[it->first] < FEW * double(s.n) ? take.prior.erase(it) : std::next(it);
        if (take.prior.size() < 2) return {};
        assign();
        return phase;
    }
};
// The segment with its reads moved until all phases lie in step. Reads are moved for a linker: at least four columns must
// then hold one base in most reads.
inline bool move(Segment& s, const std::vector<int>& phase) {
    const int hi = *std::max_element(phase.begin(), phase.end()), spread = hi - *std::min_element(phase.begin(), phase.end()), size = s.L + spread;
    std::vector<uint8_t> y(size_t(size) * size_t(s.n), END);
    std::vector<int32_t> shift(size_t(s.n), 0);
    par_for_static(size_t(s.n), [&](size_t _idx_i) {
        const auto i = static_cast<std::remove_cvref_t<decltype(s.n)>>(_idx_i);
        const int d = shift[size_t(i)] = hi - phase[size_t(i)];
        for (int j = 0; j < size && j < d + s.L; ++j)
            y[size_t(j) * size_t(s.n) + size_t(i)] = j < d ? uint8_t(PAD) : s.at(i, j - d);
    });
    int shared = 0;
    for (int j = 0; j < std::min(s.L, 100) + spread; ++j) {
        double c[7] = {};
        for (int64_t i = 0; i < s.n; ++i) ++c[y[size_t(j) * size_t(s.n) + size_t(i)]];
        const double t = c[0] + c[1] + c[2] + c[3];
        shared += 2 * t >= double(s.n) && *std::max_element(c, c + 4) >= HALF * t;
    }
    if (shared < 4) return false;
    s.x.swap(y);
    s.shift.swap(shift);
    s.L = size;
    return true;
}
// Nats to say how far each of these reads was moved: once a cell, if its reads agree.
inline double moves_by_cell(const std::vector<Segment>& S, const Ids& t, const std::vector<int64_t>& R) {
    const size_t n = t.size();
    Ids d(n, 0);
    std::map<std::vector<int32_t>, int32_t> name;
    for (size_t i = 0; i < n; ++i) {
        std::vector<int32_t> v;
        for (const Segment& s : S) v.push_back(s.shift.empty() ? 0 : s.shift[i]);
        d[i] = name.emplace(v, int32_t(name.size())).first->second;
    }
    const Ids size = count(d);
    std::unordered_map<uint64_t, int32_t> same;
    std::unordered_map<int32_t, int32_t> all;
    double e = 0;
    for (int64_t r : R) {
        const size_t i = size_t(r);
        const double p = size[size_t(d[i])] / double(n);
        if (t[i] < 0) {
            e -= std::log(p);
            continue;
        }
        e -= std::log((same[pair_key(t[i], d[i])]++ + p) / (all[t[i]]++ + 1.0));
    }
    return e;
}

// ------------------------------------------------------------------------------------------------------------- reading

struct Reading {
    int insert = -1;  // the segment taken for the transcript's
    std::vector<std::array<int, 3>> name;  // the cell: segment, first column, end
    std::array<int, 3> index{-1, 0, 0};  // the molecule, likewise; segment -1: none
    Ids cell;
    Flags use;  // by read: its cell; does it have a say
    double sure =
        0;  // agreement in the name's columns of reads that share the rest of it: 0 no more than chance, 1 always; -1: too few to tell
    double cells = 0, saved = 0;  // entropy (bits) of the names seen twice or more; nats a read saved by the name
    double found = 0, in_place = 0;
    int free = 0;  // of the insert's own segment, see Pieces
    std::vector<std::string>
        bases;  // by segment: the base each column tells, '.' where it is free, '|' where a neighbour tells it

    // What names cells: a cell's molecules are counted by an index beside its name, so a reading with an index comes first,
    // then the one that tells more cells apart, then, and without an index, the one whose name saves more.
    std::array<double, 4> rank() const {
        const bool counts = index[0] >= 0;
        return {double(!name.empty()), double(counts), counts ? cells : 0, saved};
    }
};

class Reader {
    struct Run {
        int s, a, b;
    };
    const std::vector<Segment>& S;
    const Places& P;
    const int mate, m;
    const size_t n;
    std::vector<std::vector<Column>> C;
    std::vector<Code> W;
    double cost = 0;
    std::vector<Run> runs;  // stretches of free columns outside the insert's segment
    Flags use;
    std::vector<int64_t> used;  // the reads that have a say
    std::vector<Word> V;
    std::vector<int> A, N, dropped,
        sample;  // words; those that may name something, and those of them that name the cell; transcript; the sample's
    std::vector<std::vector<int>> from;
    std::vector<Pieces> piece;  // by segment: 0 and the ends of its words; reads as pieces from there on
    std::vector<Flags> is;  // by segment and column: part of the cell's name
    Reading R;

    const Segment& seg(int s) const { return S[size_t(s)]; }
    const Column& col(int s, int j) const { return C[size_t(s)][size_t(j)]; }
    Word& word(int k) { return V[size_t(k)]; }
    bool open(int s, int j) const { return !col(s, j).told && col(s, j).none <= 0.5; }
    static bool has(const std::vector<int>& v, int x) { return std::find(v.begin(), v.end(), x) != v.end(); }
    static void drop(std::vector<int>& v, int x) { v.erase(std::find(v.begin(), v.end(), x)); }
    Ids value(const std::vector<int>& M) const {
        std::vector<const Ids*> q;
        for (int k : M) q.push_back(&V[size_t(k)].id);
        return join(q, n);
    }
    double alone(int k, const Flags& reads) const {
        const Word& w = V[size_t(k)];
        return evidence({&w}, w.id, once(w.id, P, reads));
    }
    double together(const std::vector<int>& M, const Flags& reads) const {
        std::vector<const Word*> q;
        for (int k : M) q.push_back(&V[size_t(k)]);
        return M.empty() ? 0 : evidence(q, value(M), reads);
    }
    // The same over all reads: what is heard on one read of every value and place stands for all, so that a list and a name
    // of several, which are heard on different reads, compare.
    double over_all(const std::vector<int>& M) const {
        const Flags one = once(value(M), P, use);
        const double n_one = std::accumulate(one.begin(), one.end(), 0.0);
        return n_one > 0 ? together(M, one) * double(used.size()) / n_one : 0;
    }

    void look() {
        double total = 0;
        for (int s = 0; s < m; ++s) {
            C.push_back(columns(seg(s)));
            W.push_back(code(seg(s)));
            if (s != mate) total += seg(s).L;
        }
        cost = std::log(0.5 * total * total + 1) - std::log(ERROR);  // to say which of all stretches it is
        for (int s = 0; s < m; ++s)
            if (s != mate)
                for (int a = 0, b; a < seg(s).L; a = b) {
                    for (b = a; b < seg(s).L && open(s, b); ++b) {}
                    if (b > a)
                        runs.push_back({s, a, b});
                    else
                        ++b;
                }
    }
    // Reads that come from nowhere have no say.
    void all_placed() {
        use.assign(n, 0);
        for (size_t i = 0; i < n; ++i) use[i] = P.id[i][0] >= 0;
    }
    // Reads that agree in their first free bases are reads of one cell or, if these reach into the index of molecules, copies
    // of one molecule, which come from one place more often. The more bases are compared, the more of the twins are copies.
    // If place tells two numbers of bases apart, the closest twins stand for copies and the farthest for reads of a cell; as
    // many bases are taken as find most copies for the fewest cells lost. Only the first of the copies has a say.
    void leave_out_copies() {
        struct Level {
            std::vector<int64_t> of;
            double twins = 0, near = 0;
            double share() const { return near / std::max(1.0, twins); }
        };
        std::vector<std::pair<const Segment*, int>> free;
        std::vector<Level> level;
        for (const Run& r : runs)
            for (int j = r.a; j < r.b && free.size() < 60; ++j) free.push_back({&seg(r.s), j});
        if (free.empty()) return;
        for (size_t L : {8, 12, 18, 24, 36, 60}) {
            Level v;
            v.of = twins(free, std::min(L, free.size()), int64_t(n));
            for (size_t i = 0; i < n; ++i)
                if (v.of[i] >= 0 && use[i] && use[size_t(v.of[i])]) {
                    v.twins += 1;
                    v.near += one_place(P, i, size_t(v.of[i]));
                }
            level.push_back(std::move(v));
            if (L >= free.size()) break;
        }
        auto split = [](double a, double t) {
            return a > 0 && a < t ? a * std::log(a / t) + (t - a) * std::log(1 - a / t) : 0.0;
        };
        double lo = 0, hi = 0;
        for (size_t p = 0; p < level.size(); ++p)
            for (size_t q = p + 1; q < level.size(); ++q) {
                const Level &x = level[p], &y = level[q];
                const double g = split(x.near, x.twins) + split(y.near, y.twins) - split(x.near + y.near, x.twins + y.twins);
                if (x.twins > 0 && y.twins > 0 && g > cost && y.share() - x.share() > hi - lo) {
                    lo = x.share();
                    hi = y.share();
                }
            }
        const Level* take = nullptr;
        double top = 0;
        if (hi > lo)
            for (const Level& v : level) {
                const double g = v.twins * (2 * std::clamp((v.share() - lo) / (hi - lo), 0.0, 1.0) - 1);
                if (g > top) {
                    top = g;
                    take = &v;
                }
            }
        if (take)
            for (size_t i = 0; i < n; ++i)
                if (take->of[i] >= 0) use[i] = 0;
    }
    void find_words() {
        V.clear();
        A.clear();
        used.clear();
        for (size_t i = 0; i < n; ++i)
            if (use[i]) used.push_back(int64_t(i));
        for (const Run& r : runs)
            for (auto [a, b] : cut(gains(seg(r.s), W[size_t(r.s)], P, use, r.a, r.b - r.a), r.b - r.a, cost))
                if (b - a >= 3) {
                    Word w;
                    w.seg = r.s;
                    w.a = r.a + a;
                    w.b = r.a + b;
                    V.push_back(std::move(w));
                }
        for (int k = 0; k < int(V.size()); ++k) {
            Word& w = word(k);
            const Segment& s = seg(w.seg);
            read_values(s, W[size_t(w.seg)], w);
            for (
                bool cut = true;
                cut &&
                w.b - w.a >
                    3;) {  // a word ends where reads that share its rest stop agreeing: at half of what they do in its other columns
                const int len = w.b - w.a;
                Vec g(static_cast<size_t>(len));
                par_for(size_t(len), [&](size_t _idx_j) {
                    const auto j = static_cast<std::remove_cvref_t<decltype(len)>>(_idx_j);
                    Ids rest(n, -1);
                    Names name(n);
                    for (int64_t i : used)
                        if (w.id[size_t(i)] >= 0) {
                            uint64_t h = 5;
                            for (int z = 0; z < len; ++z)
                                if (z != j) h = mix(h * 7 + s.at(i, w.a + z));
                            rest[size_t(i)] = name(h);
                        }
                    const Flags one = once(rest, P, use);
                    g[size_t(j)] = agree(s, w.a + j, rest, &one, 5);
                });
                Vec z = g;
                std::nth_element(z.begin(), z.begin() + len / 2, z.end());
                const double half = 0.5 * z[size_t(len / 2)];
                int a = 0, b = len;
                while (a < b && g[size_t(a)] < half) ++a;
                while (b > a && g[size_t(b - 1)] < half) --b;
                cut = b - a < len && b - a >= 3;
                if (cut) {
                    w.b = w.a + b;
                    w.a += a;
                    read_values(s, W[size_t(w.seg)], w);
                }
            }
            const Flags one = once(w.id, P, use);
            std::vector<int64_t> r;
            for (size_t i = 0; i < n; ++i)
                if (one[i]) r.push_back(int64_t(i));
            if (chance(s, C[size_t(w.seg)], w, r, 1) > 0.5) continue;  // mostly alike by chance
            w.own = over_all({k});
            if (w.own >= cost) A.push_back(k);
        }
        if (A.size() > 16) {
            std::sort(A.begin(), A.end(), [&](int p, int q) { return word(p).own > word(q).own; });
            A.resize(16);
            std::sort(A.begin(), A.end());
        }
        from.assign(size_t(m), {0});
        for (int k : A) from[size_t(word(k).seg)].push_back(word(k).b);
        piece = pieces(S, C, W, used, from);
    }
    // The words that name one thing together. Those of one read do: a read holds the parts of one barcode. Another read joins
    // them if cells made of the lists of both save more than cells and lists apart, on the same reads.
    std::vector<int> naming(const std::vector<int>& A) {
        std::vector<std::vector<int>> of(static_cast<size_t>(m));
        for (int k : A) of[size_t(word(k).seg)].push_back(k);
        std::vector<int> best;
        double top = -1e300;
        for (auto& M : of)
            if (!M.empty()) {
                const double e = over_all(M);
                if (e > top) {
                    top = e;
                    best = M;
                }
            }
        if (!best.empty()) of[size_t(word(best[0]).seg)].clear();
        for (std::vector<int>* add = best.empty() ? nullptr : &best; add;) {
            add = nullptr;
            double most = cost;
            std::vector<int> both;
            for (auto& M : of)
                if (!M.empty()) {
                    std::vector<int> q = best;
                    q.insert(q.end(), M.begin(), M.end());
                    std::sort(q.begin(), q.end());
                    const Flags one = once(value(q), P, use);
                    const double n_one = std::accumulate(one.begin(), one.end(), 0.0);
                    const double e = n_one > 0 ? (together(q, one) - together(best, one) - together(M, one)) *
                                                     double(used.size()) / n_one
                                               : 0;
                    if (e > most) {
                        most = e;
                        add = &M;
                        both = q;
                    }
                }
            if (add) {
                best = both;
                add->clear();
            }
        }
        return best;
    }
    // Of what a group (reads of one place, or of one name) could tell about a word, the share that it tells; 0 if that may be chance.
    double share(const Ids& group, int k, const Flags& reads) const {
        double could;
        const double told = tells(group, V[size_t(k)].id, reads, &could);
        return told > cost ? told / could : 0;
    }
    // A word that is no list, judged by one read of every name, and of which the rest of the name tells nothing is free.
    bool chance_leaves() {
        const Ids t = value(N);
        const Flags one = once(t, P, use);
        std::vector<int64_t> r;
        Flags have(n, 0);
        bool out = false;
        for (size_t i = 0; i < n; ++i)
            if (t[i] >= 0 && !have[size_t(t[i])]) {
                have[size_t(t[i])] = 1;
                r.push_back(int64_t(i));
            }
        for (int k : N)
            if (chance(seg(word(k).seg), C[size_t(word(k).seg)], word(k), r, 0) > LIST) {
                std::vector<int> rest = N;
                drop(rest, k);
                if (rest.empty() || share(value(rest), k, one) < FEW) {
                    drop(A, k);
                    out = true;
                }
            }
        return out;
    }
    // From the end of which word on is a segment shorter as pieces of other reads than as words? What lies behind is transcript.
    // Both are heard on the same reads: the first of every name and place.
    bool pieces_leave() {
        const Flags first = N.empty() ? use : once(value(N), P, use);
        bool out = false;
        for (int s = 0; s < m && !out; ++s)
            if (s != mate) {
                std::vector<int> mine;
                for (int k : A)
                    if (word(k).seg == s) mine.push_back(k);
                const Pieces& p = piece[size_t(s)];
                const auto& cols = from[size_t(s)];
                double top = -1e300;
                size_t keep = mine.size();
                for (size_t c = mine.size() + 1; c-- > 0;) {
                    const size_t at = size_t(std::find(cols.begin(), cols.end(), c ? word(mine[c - 1]).b : 0) - cols.begin());
                    double e = 0;
                    std::vector<int> M;
                    for (size_t r = 0; r < used.size(); ++r)
                        if (first[size_t(used[r])]) e += double(p.saves[r * cols.size() + at]);
                    for (int k : A)
                        if (word(k).seg != s ||
                            std::find(mine.begin(), mine.begin() + std::ptrdiff_t(c), k) != mine.begin() + std::ptrdiff_t(c)) {
                            if (has(N, k))
                                M.push_back(k);
                            else
                                e += alone(k, first);
                        }
                    e += together(M, first);
                    if (e > top) {
                        top = e;
                        keep = c;
                    }
                }
                for (size_t c = keep; c < mine.size(); ++c) {
                    dropped.push_back(mine[c]);
                    drop(A, mine[c]);
                    out = true;
                }
            }
        return out;
    }
    // Of a read of the spot that holds words of the name and nothing that these do not tell: do other cells tell its value nearly as well
    // as the cell itself does? Then it names the sample, by one sequence or a set of them. If the rest of the name leaves
    // several cells, each with a value of its own, only their own reads tell them. The one with fewest values leaves first.
    bool samples_leave() {
        std::vector<int> out;
        size_t fewest = 0;
        for (int s = 0; s < m; ++s)
            if (s != mate) {
                std::vector<int> here, rest;
                for (int k : N) (word(k).seg == s ? here : rest).push_back(k);
                if (here.empty() || rest.empty()) continue;
                const Ids group = value(rest), id = value(here);
                bool only = true;
                for (int j = 0; j < seg(s).L && only; ++j)
                    only = !open(s, j) ||
                           std::any_of(here.begin(), here.end(), [&](int k) { return j >= word(k).a && j < word(k).b; }) ||
                           agree(seg(s), j, id, &use, 5) >= KNOWN;
                if (!only) continue;
                Flags one = once(value(N), P, use);
                Ids seen(n, 0);
                for (size_t i = 0; i < n; ++i)
                    if (one[i]) one[i] = group[i] >= 0 && seen[size_t(group[i])]++ < 64;
                size_t values = 0;
                for (int32_t v : count(id)) values += v >= 40;
                if ((out.empty() || values < fewest) && tells_by_kind(group, id, one) >= NEARLY * tells(group, id, one)) {
                    fewest = values;
                    out = here;
                }
            }
        for (int k : out) {
            sample.push_back(k);
            drop(A, k);
        }
        return !out.empty();
    }
    // Does the place of a read tell more of a word of the name than the rest of the name does? Then it is transcript. The one
    // it tells most goes first. A share below FEW does not count: copies misread, or mixed up between cells.
    bool place_leaves() {
        if (N.size() < 2) return false;
        const Ids t = value(N);
        const Flags one = once(t, P, use);
        std::vector<int64_t> r;
        Flags have(n, 0);
        for (size_t i = 0; i < n; ++i)
            if (t[i] >= 0 && !have[size_t(t[i])]) {
                have[size_t(t[i])] = 1;
                r.push_back(int64_t(i));
            }
        Ids place(n);
        for (size_t i = 0; i < n; ++i) place[i] = P.id[i][0];
        int out = -1;
        double top = FEW;
        for (int k : N) {
            // A discrete barcode well list (chance <= LIST) can correlate weakly with transcript place
            // on multiplexed multi-tissue or twin-primer libraries, whereas recurrent 5' TSS or bulk-RNA
            // cDNA on the barcode mate is deterministically predicted by transcript place (by_place > HALF).
            const bool is_list = N.size() >= 3 && chance(seg(word(k).seg), C[size_t(word(k).seg)], word(k), r, 0) <= LIST;
            std::vector<int> rest = N;
            drop(rest, k);
            const double by_place = share(place, k, one);
            const double floor_place = is_list ? std::max(top, HALF) : top;
            if (by_place > floor_place && by_place > share(value(rest), k, one)) {
                top = by_place;
                out = k;
            }
        }
        if (out >= 0) {
            dropped.push_back(out);
            drop(A, out);
        }
        return out >= 0;
    }

    // By read: the number of its value in all columns of the name but (s, j).
    Ids named(int s, int j) const {
        Names name(n);
        Ids t(n, -1);
        std::vector<std::pair<int, int>> at;
        for (int q = 0; q < m; ++q)
            for (int z = 0; z < seg(q).L; ++z)
                if (is[size_t(q)][size_t(z)] && !(q == s && z == j)) at.push_back({q, z});
        for (size_t i = 0; i < n; ++i) {
            uint64_t h = 5;
            bool ok = true;
            for (auto [q, z] : at) {
                const uint8_t x = seg(q).at(int64_t(i), z);
                ok &= x <= PAD;
                h = mix(h * 7 + x);
            }
            if (ok) t[i] = name(h);
        }
        return t;
    }
    // Columns between a stretch and the name; segments lie one behind the other, without the insert's.
    int gap(const Run& r, bool* before = nullptr) const {
        int d = 1 << 20, start = 0, at = 0;
        for (int s = 0; s < r.s; ++s)
            if (s != mate) start += seg(s).L;
        for (int s = 0; s < m; ++s)
            if (s != mate) {
                for (int j = 0; j < seg(s).L; ++j)
                    if (is[size_t(s)][size_t(j)]) {
                        const int p = at + j, e = p < start + r.a ? start + r.a - p - 1 : p - start - r.b;
                        if (e < d) {
                            d = e;
                            if (before) *before = p < start + r.a;
                        }
                    }
                at += seg(s).L;
            }
        return d;
    }
    // Is a stretch a linker, that holds the parts beside it in place? Then most reads hold none of its versions by chance at
    // another of the places that a stagger allows. A shorter one, or one of too many versions, names the cell with them.
    bool holds(int s, int a, int b, const Flags& reads) const {
        Names name(n);
        Ids t(n, -1);
        for (size_t i = 0; i < n; ++i) {
            uint64_t h = 3;
            bool ok = use[i] && reads[i];
            for (int j = a; j < b; ++j) {
                const uint8_t x = seg(s).at(int64_t(i), j);
                ok &= x < PAD;
                h = mix(h * 7 + x);
            }
            if (ok) t[i] = name(h);
        }
        const Ids size = count(t);
        const double all = std::accumulate(size.begin(), size.end(), 0.0);
        double says = 2 * (b - a);
        for (int32_t v : size) says += v / all * std::log2(v / all);
        return says > std::log2(2 * 2 * STAGGER);
    }
    // The name's own columns. One stays if reads that share the rest of the name agree there at least half as well as they do
    // in its other columns; one beside it joins if they agree there but for reading errors.
    void settle_name() {
        is.clear();
        for (int s = 0; s < m; ++s) is.push_back(Flags(size_t(seg(s).L), 0));
        for (int k : N)
            for (int j = word(k).a; j < word(k).b; ++j) is[size_t(word(k).seg)][size_t(j)] = 1;
        auto shared = [&](int s, int j, int letters) {
            const Ids t = named(s, j);
            Flags read = use;
            for (size_t i = 0; i < n; ++i)
                if (seg(s).at(int64_t(i), j) == NONE) read[i] = 0;
            const Flags one = once(t, P, read);
            return agree(seg(s), j, t, &one, letters);
        };
        for (bool cut = true; cut;) {
            cut = false;
            std::vector<std::pair<int, int>> at;
            for (int s = 0; s < m; ++s)
                for (int j = 0; j < seg(s).L; ++j)
                    if (is[size_t(s)][size_t(j)]) at.push_back({s, j});
            if (at.size() < 3) break;
            Vec g(at.size());
            par_for(size_t(g.size()), [&](size_t _idx_q) { const auto q = static_cast<decltype(g.size())>(_idx_q); g[q] = shared(at[q].first, at[q].second, 5); });
            Vec z = g;
            std::nth_element(z.begin(), z.begin() + std::ptrdiff_t(z.size() / 2), z.end());
            for (size_t q = 0; q < g.size(); ++q) {
                auto& row = is[size_t(at[q].first)];
                const size_t j = size_t(at[q].second);
                const bool edge = j == 0 || j + 1 == row.size() || !row[j - 1] || !row[j + 1];
                if (edge && row[j] && g[q] < 0.5 * z[z.size() / 2]) {
                    row[j] = 0;
                    cut = true;
                }
            }
        }
        auto by_cell = [&](int s, int j) { return col(s, j).told && shared(s, j, 4) >= KNOWN; };                  // as the cell does
        auto varies = [&](int s, int j) { return col(s, j).top >= HALF && col(s, j).top < KNOWN && by_cell(s, j); };  // and little
        for (int s = 0; s < m; ++s)
            if (s != mate)
                for (int step : {1, -1})
                    for (int j = step > 0 ? 1 : seg(s).L - 2; j >= 0 && j < seg(s).L; j += step) {
                        auto& row = is[size_t(s)];
                        if (row[size_t(j)] || col(s, j).none > 0.5 || col(s, j).staged) continue;
                        auto told = [&](int z) { return z >= 0 && z < seg(s).L && col(s, z).told; };
                        int from = j - step;
                        if (!told(j))
                            while (std::abs(j - from) <= 2 && told(from) && !row[size_t(from)])
                                from -= step;  // a free base may lie behind one or two constant ones
                        if (from < 0 || from >= seg(s).L || !row[size_t(from)]) continue;
                        if (told(j)) {  // bases that vary little belong to a list with few values, unless they are a linker
                            int to = j;
                            while (told(to) && !row[size_t(to)] && varies(s, to)) to += step;
                            row[size_t(j)] = to != j && !holds(s, std::min(j, to + 1), std::max(j + 1, to), use);
                        } else
                            row[size_t(j)] = shared(s, j, 4) >= KNOWN;
                    }
        // Within-cell agreement rescue for low-cardinality / imbalanced split-pool blocks (W = 2..8 wells, e.g.
        // sample multiplexing or 65%-imbalanced wells) whose raw base frequencies exceeded HALF and got marked `told`.
        // Columns belonging to a cell barcode agree across distinct transcripts of the same cell (Cohen's kappa >= 0.15)
        // while staying below the KNOWN (0.80) constant-linker threshold; 1..2 interior shared-base columns (top >= KNOWN)
        // are bridged cleanly under normal sequencing error (0%..4%).
        {
            constexpr double LINK_MIN = 0.15;
            for (int s = 0; s < m; ++s) {
                if (s == mate) continue;
                auto& row = is[size_t(s)];
                const int L = seg(s).L;
                // Count existing barcode blocks and record their [ba, bb) bounds
                std::vector<std::pair<int, int>> ex_blocks;
                for (int j = 0; j < L;) {
                    if (!row[size_t(j)]) { ++j; continue; }
                    int e = j; while (e < L && row[size_t(e)]) ++e;
                    ex_blocks.push_back({j, e});
                    j = e;
                }
                if (ex_blocks.empty()) continue;
                const bool multi_part = ex_blocks.size() >= 2;
                std::vector<uint8_t> cell_col(size_t(L), 0);
                for (int j = 0; j < L; ++j) {
                    if (row[size_t(j)] || col(s, j).none > 0.5 || col(s, j).staged) continue;
                    if (col(s, j).top >= KNOWN) continue;
                    if (shared(s, j, 4) >= LINK_MIN) cell_col[size_t(j)] = 1;
                }
                for (int a = 0; a < L;) {
                    if (!cell_col[size_t(a)]) { ++a; continue; }
                    int b = a;
                    while (b < L) {
                        if (cell_col[size_t(b)]) { ++b; continue; }
                        // Bridge 1..2 interior shared-base columns (top >= KNOWN = 0.80, zero dead-band under 2..4% error!)
                        int gap_len = 0;
                        while (gap_len < 2 && b + gap_len < L && !row[size_t(b + gap_len)]
                               && !col(s, b + gap_len).staged && col(s, b + gap_len).none <= 0.5
                               && col(s, b + gap_len).top >= KNOWN) ++gap_len;
                        if (gap_len > 0 && b + gap_len < L && cell_col[size_t(b + gap_len)]) {
                            b += gap_len;
                            continue;
                        }
                        break;
                    }
                    int n_agree = 0, n_told = 0;
                    for (int z = a; z < b; ++z) {
                        if (cell_col[size_t(z)]) ++n_agree;
                        if (col(s, z).told) ++n_told;
                    }
                    const bool touches_left = (a > 0 && row[size_t(a - 1)]);
                    const bool touches_right = (b < L && row[size_t(b)]);
                    // (i) Complete a partially recovered split-pool block (e.g. bal_W5 [10..13) -> [10..18), bal_W6 [15..18) -> [10..18))
                    //     ONLY when multi_part && the touched block is genuinely partial (< 8 bp) and the completed block stays <= 10 bp
                    //     (protects 1-block outer_2ver_adapter AND complete 8-bp microSPLiT blocks!).
                    bool accept = false;
                    if (multi_part && (touches_left ^ touches_right) && n_agree >= 2 && n_told >= 1) {
                        for (const auto& [ba, bb] : ex_blocks) {
                            const bool match_l = (touches_left && bb == a);
                            const bool match_r = (touches_right && ba == b);
                            if ((match_l || match_r) && (bb - ba) < 8 && (bb - ba) + (b - a) <= 10) {
                                // Never extend into an adjacent interior linker (check other side isn't another block within 2 bp)
                                accept = true;
                                break;
                            }
                        }
                    }
                    // (ii) Rescue a detached low-cardinality barcode block (left, middle, OR right; e.g. bal_W2/W3/W5,
                    //      middle_W2 W=2..5, right_W3 W=2, bal_W2_sharedcol at 0..4% err)!
                    if (!accept && !touches_left && !touches_right && (b - a >= 4) && n_agree >= 3 && n_told >= 3) {
                        // Reject segments buried inside a wider multi-version constant linker (>= 4 non-agreeing told cols on BOTH sides!)
                        int left_told = 0, right_told = 0;
                        for (int z = a - 1; z >= 0 && col(s, z).told && !cell_col[size_t(z)] && !row[size_t(z)]; --z) ++left_told;
                        for (int z = b; z < L && col(s, z).told && !cell_col[size_t(z)] && !row[size_t(z)]; ++z) ++right_told;
                        // A true middle split-pool barcode sits between two *constant* linkers (top >= KNOWN), NOT inside one 4-ver linker
                        // (whose flanking bases have top < KNOWN!). So only treat *non-constant* (top < KNOWN) flanking told runs as buried_in_linker!
                        int left_mv = 0, right_mv = 0;
                        for (int z = a - 1; z >= 0 && col(s, z).told && col(s, z).top < KNOWN && !cell_col[size_t(z)] && !row[size_t(z)]; --z) ++left_mv;
                        for (int z = b; z < L && col(s, z).told && col(s, z).top < KNOWN && !cell_col[size_t(z)] && !row[size_t(z)]; ++z) ++right_mv;
                        const bool buried_in_mv_linker = (left_mv >= 3 && right_mv >= 3);
                        (void)left_told; (void)right_told;
                        // On 1-block libraries (e.g. 10x + outer 2-ver adapter), require !holds() so a 2-version adapter is never absorbed!
                        if (!buried_in_mv_linker && (multi_part || !holds(s, a, b, use))) accept = true;
                    }
                    if (accept) {
                        for (int z = a; z < b; ++z) row[size_t(z)] = 1;
                    }
                    a = b;
                }
            }
        }
        // What lies between two parts and is no linker is written with the name, as are up to three constant bases before the
        // first. Judged on reads whose name is seen again.
        const Ids t = named(-1, -1), size = count(t);
        Flags again(n, 0);
        for (size_t i = 0; i < n; ++i) again[i] = t[i] >= 0 && size[size_t(t[i])] > 1;
        for (int s = 0; s < m; ++s) {
            auto& row = is[size_t(s)];
            if (std::find(row.begin(), row.end(), 1) == row.end()) continue;
            const auto D = columns(seg(s), &again);
            for (int j = 0, last = -1; j < seg(s).L; ++j)
                if (row[size_t(j)]) {
                    bool fixed = last < 0 ? j <= 3 : !holds(s, last + 1, j, again);
                    for (int z = last + 1; fixed && z < j; ++z)
                        fixed = (D[size_t(z)].top >= KNOWN && D[size_t(z)].f[PAD] < 0.5 && !D[size_t(z)].failed) || (last < 0 ? varies(s, z) : by_cell(s, z));
                    if (fixed)
                        for (int z = last + 1; z < j; ++z) row[size_t(z)] = 1;
                    last = j;
                }
        }
        std::vector<std::pair<int, int>> free;
        for (int s = 0; s < m; ++s)
            for (int a = 0, b; a < seg(s).L; a = b) {
                for (b = a; b < seg(s).L && is[size_t(s)][size_t(b)]; ++b)
                    if (!col(s, b).told) free.push_back({s, b});
                if (b > a)
                    R.name.push_back({s, a, b});
                else
                    ++b;
            }
        Vec g(free.size(), 0.0);
        par_for(size_t(g.size()), [&](size_t _idx_q) { const auto q = static_cast<decltype(g.size())>(_idx_q); g[q] = shared(free[q].first, free[q].second, 5); });
        R.cell = named(-1, -1);
        double twice = 0;
        const Ids cells = count(R.cell);
        for (int32_t v : cells)
            if (v > 1) twice += v;
        Ids heard = R.cell;
        const Flags one = once(R.cell, P, use);
        double places = 0;
        for (size_t i = 0; i < n; ++i)
            if (!one[i]) heard[i] = -1;
        for (int32_t v : count(heard))
            if (v > 1) places += v;
        R.sure = g.empty() || places < 20 ? -1 : std::accumulate(g.begin(), g.end(), 0.0) / double(g.size());
        for (int32_t v : cells)
            if (v > 1) R.cells -= v / twice * std::log2(v / twice);
        std::vector<Word> f;
        for (auto& b : R.name) {
            Word w;
            w.seg = b[0];
            w.a = b[1];
            w.b = b[2];
            read_values(seg(w.seg), W[size_t(w.seg)], w);
            f.push_back(std::move(w));
        }
        std::vector<const Word*> q;
        for (const Word& w : f) q.push_back(&w);
        R.saved = evidence(q, R.cell, use) / double(used.size());
    }
    // The molecule: free columns near the name that neither the cell, nor a list, nor an insert claims. It ends where copies
    // stop agreeing: of the reads of one cell and one place that agree in the index so far, the copies agree up to its end
    // and no further.
    void find_index() {
        auto taken = is;
        const Flags one = once(R.cell, P, use);
        for (int k : A)
            if (!has(N, k))
                for (int j = word(k).a; j < word(k).b; ++j) taken[size_t(word(k).seg)][size_t(j)] = 1;
        for (int k : sample)
            for (int j = word(k).a; j < word(k).b; ++j) taken[size_t(word(k).seg)][size_t(j)] = 1;
        for (int k : dropped)
            for (int j = word(k).a; j < seg(word(k).seg).L; ++j) taken[size_t(word(k).seg)][size_t(j)] = 1;
        for (int s = 0; s < m; ++s)
            if (s != mate)
                for (int j = 0; j < seg(s).L; ++j)
                    if (open(s, j) && agree(seg(s), j, R.cell, &one, 5) >= 0.5) taken[size_t(s)][size_t(j)] = 1;
        // Behind the name, a segment is insert as well from where pieces of other reads are a quarter as common as in the
        // insert's own: at the first base of an insert, half of the pieces reach.
        for (int s = 0; s < m; ++s)
            if (s != mate) {
                const int L = seg(s).L;
                int end = 0;
                for (int j = 0; j < L; ++j)
                    if (is[size_t(s)][size_t(j)]) end = j + 1;
                size_t c = 0;
                for (size_t q = 0; q < from[size_t(s)].size(); ++q)
                    if (from[size_t(s)][q] <= end && from[size_t(s)][q] >= from[size_t(s)][c]) c = q;
                const Vec& cover = piece[size_t(s)].cover[c];
                const double found = piece[size_t(mate)].found;
                if (found < FEW) continue;
                while (end < L && cover[size_t(end)] < 0.25 * found * double(used.size())) ++end;
                std::fill(taken[size_t(s)].begin() + end, taken[size_t(s)].end(), uint8_t(1));
            }
        Names pair(n);
        Ids twins(n, -1);
        for (size_t i = 0; i < n; ++i)
            if (R.cell[i] >= 0 && P.id[i][0] >= 0) twins[i] = pair(pair_key(R.cell[i], P.id[i][0]));
        std::vector<Run> free;
        for (int s = 0; s < m; ++s)
            if (s != mate)
                for (int a = 0, b; a < seg(s).L; a = b) {
                    for (b = a; b < seg(s).L && !taken[size_t(s)][size_t(b)] && (open(s, b) || col(s, b).failed); ++b) {
                    }  // a failed cycle does not end it
                    if (b == a) {
                        ++b;
                        continue;
                    }
                    Run u{s, a, b};
                    while (u.a < u.b && !open(s, u.a)) ++u.a;
                    while (u.b > u.a && !open(s, u.b - 1)) --u.b;
                    bool before = true;
                    auto eff_gap = [&](const Run& r, bool* bef = nullptr) -> int {
                        int d = gap(r, bef);
                        if (d <= NEAR) return d;
                        int lp = -1, rp = seg(r.s).L;
                        for (int j = 0; j < r.a; ++j) if (is[size_t(r.s)][size_t(j)]) lp = j;
                        for (int j = seg(r.s).L - 1; j >= r.b; --j) if (is[size_t(r.s)][size_t(j)]) rp = j;
                        if (lp < 0 || rp >= seg(r.s).L) return d;
                        int dl = 0, dr = 0;
                        for (int j = lp + 1; j < r.a; ++j) if (open(r.s, j)) ++dl;
                        for (int j = r.b; j < rp; ++j) if (open(r.s, j)) ++dr;
                        if (bef) *bef = (dl <= dr);
                        return std::min(dl, dr);
                    };
                    if (u.a == u.b || eff_gap(u, &before) > NEAR) continue;
                    const auto cell_n = count(R.cell);
                    Ids t = twins, cm(n, -1);
                    for (size_t i = 0; i < n; ++i)
                        if (R.cell[i] >= 0 && cell_n[size_t(R.cell[i])] >= 2) cm[i] = R.cell[i];
                    double so_far = 0, noise_then = 0, core_f[4] = {0, 0, 0, 0}, core_m = 0;
                    int q = 0;
                    std::vector<int> last;
                    const int len = u.b - u.a;
                    for (; len > 4 && q < len; ++q) {
                        const int j = before ? u.a + q : u.b - 1 - q;
                        if (!open(s, j)) continue;
                        Flags seen_m(n, 0);
                        double mc[4] = {0, 0, 0, 0}, mt = 0;
                        for (size_t i = 0; i < n; ++i)
                            if (cm[i] >= 0 && !seen_m[size_t(cm[i])]) {
                                seen_m[size_t(cm[i])] = 1;
                                const uint8_t x = seg(s).at(int64_t(i), j);
                                if (x < 4) { mc[x] += 1; mt += 1; }
                            }
                        if (last.size() > 3) {
                            if (mt > 0 && core_m > 0) {
                                double top_m = 0, kl = 0;
                                for (int b = 0; b < 4; ++b) if (mc[b] > 0) {
                                    const double pm = mc[b] / mt, pc = (core_f[b] + 1.0) / (core_m + 4.0);
                                    top_m = std::max(top_m, pm);
                                    kl += mc[b] * std::log(pm / pc);
                                }
                                if (top_m >= 0.5 && kl > cost) break;  // a linker or oligo base tells most cellular molecules
                            }
                            last.erase(last.begin());
                            double noise;
                            const double go_on = copies(seg(s), j, t, last, &noise);
                            if (so_far > 40 && so_far - go_on > std::hypot(noise, noise_then) && go_on < HALF * so_far)
                                break;  // too few to tell from chance: as long as it is free
                            so_far = go_on;
                            noise_then = noise;
                        } else if (mt > 0) {
                            for (int b = 0; b < 4; ++b) core_f[b] += mc[b];
                            core_m += mt;
                        }
                        Names name(n), cell_mol(n);
                        for (size_t i = 0; i < n; ++i) {
                            const uint8_t x = seg(s).at(int64_t(i), j);
                            if (t[i] >= 0) t[i] = x > 3 ? -1 : name(pair_key(t[i], x));
                            if (cm[i] >= 0) cm[i] = x > 3 ? -1 : cell_mol(pair_key(cm[i], x));
                        }
                        last.push_back(j);
                    }
                    if (len > 4) {
                        if (before)
                            u.b = u.a + q;
                        else
                            u.a = u.b - q;
                    }
                    while (u.b > u.a && !open(s, u.b - 1)) --u.b;
                    while (u.a < u.b && !open(s, u.a)) ++u.a;
                    free.push_back(u);
                }
        const Run* best = nullptr;  // the nearest, and of the nearest the longest; four bases or more before shorter ones
        for (const Run& u : free) {
            auto rank = [&](const Run& x) {
                const int len = x.b - x.a;
                int gd = gap(x);
                if (gd > NEAR) {
                    int lp = -1, rp = seg(x.s).L;
                    for (int j = 0; j < x.a; ++j) if (is[size_t(x.s)][size_t(j)]) lp = j;
                    for (int j = seg(x.s).L - 1; j >= x.b; --j) if (is[size_t(x.s)][size_t(j)]) rp = j;
                    if (lp >= 0 && rp < seg(x.s).L) {
                        int dl = 0, dr = 0;
                        for (int j = lp + 1; j < x.a; ++j) if (open(x.s, j)) ++dl;
                        for (int j = x.b; j < rp; ++j) if (open(x.s, j)) ++dr;
                        gd = std::min(dl, dr);
                    }
                }
                return len < 4 ? std::array<int, 3>{1, -len, 0} : std::array<int, 3>{0, gd, -len};
            };
            if (u.b - u.a >= INDEX && (!best || rank(u) < rank(*best))) best = &u;
        }
        if (best) R.index = {best->s, best->a, best->b};
    }

public:
    Reader(const std::vector<Segment>& segments, int insert, const Places& places)
        : S(segments), P(places), mate(insert), m(int(segments.size())), n(size_t(segments[0].n)) {}
    Reading read() {
        R.insert = mate;
        look();
        all_placed();
        leave_out_copies();
        find_words();
        N = naming(A);
        int room = 0;
        for (const Run& r : runs) room += r.b - r.a;
        for (int k : N) room -= word(k).b - word(k).a;
        if (room < INDEX) {  // reads that agree in every base are no copies then, but reads of a cell
            all_placed();
            find_words();
        }
        do N = naming(A);
        while (chance_leaves() || samples_leave() || pieces_leave() || place_leaves());
        if (!N.empty()) {
            const Reading blank = R;
            settle_name();
            find_index();
            // What the place of a read tells is no cell: it is transcript, however often it is seen. Copies of a molecule come from one
            // place as well: one read each.
            Flags one = use;
            Ids place(n);
            for (size_t i = 0; i < n; ++i) place[i] = P.id[i][0];
            if (R.index[0] >= 0) {
                Seen seen(n);
                for (size_t i = 0; i < n; ++i)
                    if (one[i]) {
                        uint64_t h = pair_key(R.cell[i], place[i]);
                        for (int j = R.index[1]; j < R.index[2]; ++j) h = mix(h * 7 + seg(R.index[0]).at(int64_t(i), j));
                        one[i] = seen.add(h);
                    }
            }
            double could;
            const double told = tells(place, R.cell, one, &could);
            // Nor is it a name if its bases do not tell one another: one sequence in many reads, and beside it none that comes back.
            if (told > 0.5 * could || (R.sure >= 0 && R.sure < 0.5)) R = blank;
        }
        if (R.cell.empty()) R.cell.assign(n, -1);
        R.use = use;
        R.found = piece[size_t(mate)].found;
        R.in_place = piece[size_t(mate)].in_place;
        R.free = piece[size_t(mate)].free;
        for (int s = 0; s < m; ++s) {
            std::string z;
            for (int j = 0; j < seg(s).L; ++j) {
                const Column& c = col(s, j);
                z += c.none > 0.5 ? ' ' : !c.told ? '.' : c.top >= HALF ? "ACGT^"[std::max_element(c.f, c.f + 5) - c.f] : '|';
            }
            R.bases.push_back(z);
        }
        return std::move(R);
    }
};

// ------------------------------------------------------------------------------------------------------------- library

// These spots only, in this order.
inline void pick(std::vector<Segment>& S, const std::vector<size_t>& r) {
    for (Segment& s : S) {
        std::vector<uint8_t> y(size_t(s.L) * r.size());
        for (int j = 0; j < s.L; ++j)
            for (size_t i = 0; i < r.size(); ++i) y[size_t(j) * r.size() + i] = s.at(int64_t(r[i]), j);
        s.x.swap(y);
        s.n = int64_t(r.size());
    }
}
// At most PILOT spots, in an order that their bases alone decide: no reading may hang on how a file is sorted.
inline std::vector<size_t> put_in_order(std::vector<Segment>& S) {
    std::vector<std::array<uint64_t, 3>> h(size_t(S[0].n));
    par_for_static(size_t(h.size()), [&](size_t _idx_i) {
        const auto i = static_cast<decltype(h.size())>(_idx_i);
        h[i] = {0, 0, i};
        for (const Segment& s : S) {
            uint64_t x = 1;
            for (int j = 0; j < s.L; ++j) x = mix(x * 7 + s.at(int64_t(i), j));
            h[i][0] += x;
            h[i][1] = mix(h[i][1] * 7 + x);
        }  // whichever read of the spot comes first
    });
    std::sort(h.begin(), h.end());
    if (h.size() > PILOT) h.resize(PILOT);
    std::vector<size_t> r;
    for (auto& x : h) r.push_back(size_t(x[2]));
    pick(S, r);
    return r;
}
// Spots whose free technical bases are one base over and over carry no signal: they are left out. Returns those that stay.
inline std::vector<size_t> leave_out_blank(std::vector<Segment>& S, int insert) {
    const int64_t n = S[0].n;
    std::vector<std::pair<const Segment*, int>> vary;
    std::vector<size_t> r;
    for (size_t s = 0; s < S.size(); ++s)
        if (int(s) != insert)
            for (int j = 0; j < S[s].L && vary.size() < 60; ++j) {
                double c[7] = {};
                for (int64_t i = 0; i < n; ++i) ++c[S[s].at(i, j)];
                const double t = c[0] + c[1] + c[2] + c[3];
                if (2 * t >= double(n) && *std::max_element(c, c + 4) < 0.95 * t) vary.push_back({&S[s], j});
            }
    for (int64_t i = 0; i < n; ++i) {
        int c[7] = {};
        for (auto [s, j] : vary) ++c[s->at(i, j)];
        const int t = c[0] + c[1] + c[2] + c[3];
        if (vary.size() < 6 || t == 0 || *std::max_element(c, c + 4) < KNOWN * t) r.push_back(size_t(i));
    }
    if (r.size() < 100) {
        r.resize(size_t(n));
        std::iota(r.begin(), r.end(), size_t(0));
    }
    if (r.size() < size_t(n)) pick(S, r);
    return r;
}
// Nats that the first `before` bases of these reads take in a reading: the names, the other columns base by base or as
// the cell tells them, and the moves.
inline double takes(const std::vector<Segment>& S, const Reading& R, const std::vector<int64_t>& reads,
                    const std::vector<int>& before) {
    const size_t n = size_t(S[0].n);
    Flags use(n, 0);
    for (int64_t i : reads) use[size_t(i)] = 1;
    double e = std::min(moves_by_cell(S, Ids(n, -1), reads), moves_by_cell(S, R.cell, reads));
    const size_t cells = count(R.cell).size();
    std::vector<Word> f;
    std::vector<const Word*> q;
    for (auto& b : R.name) {
        Word w;
        w.seg = b[0];
        w.a = b[1];
        w.b = b[2];
        read_values(S[size_t(w.seg)], code(S[size_t(w.seg)]), w);
        f.push_back(std::move(w));
    }
    for (const Word& w : f) q.push_back(&w);
    if (!q.empty()) e -= evidence(q, R.cell, use);
    for (int s = 0; s < int(S.size()); ++s)
        if (s != R.insert) {
            const Segment& g = S[size_t(s)];
            const Code W = code(g);
            Flags in(size_t(g.L), 0);
            for (auto& b : R.name)
                if (b[0] == s) std::fill(in.begin() + b[1], in.begin() + b[2], 1);
            Vec by(size_t(g.L), 0.0);
            par_for(size_t(g.L), [&](size_t _idx_j) {
                const auto j = static_cast<std::remove_cvref_t<decltype(g.L)>>(_idx_j);
                std::vector<int64_t> r;
                for (int64_t i : reads)
                    if (j < before[size_t(s)] + (g.shift.empty() ? 0 : g.shift[size_t(i)])) r.push_back(i);
                for (int64_t i : r) by[size_t(j)] += nats(g, W, i, j);
                if (cells && !in[size_t(j)]) by[size_t(j)] -= told_by_cell(g, W, j, R.cell, cells, r);
            });
            for (double v : by) e += v;
        }
    return e;
}

struct Layout : Reading {
    std::vector<Segment> reads;  // the pilot in the frame of the reading: moved, if its reads were
    std::vector<size_t> spots;  // the spots they are of
    bool moved() const {
        return std::any_of(reads.begin(), reads.end(), [](const Segment& s) { return !s.shift.empty(); });
    }
};
// The reads with this segment as the insert's: as they are or, if their linkers show phases, moved into step, whichever is
// shorter. Both are judged by the same bases of the same reads, up to where the longer layout ends.
inline Layout read_as(std::vector<Segment> S, int insert, bool in_step) {
    const std::vector<size_t> spots = leave_out_blank(S, insert);
    const Places P = places(S[size_t(insert)], columns(S[size_t(insert)]));
    const size_t m = S.size(), n = size_t(S[0].n);
    std::vector<Segment> M = S;
    bool any = false;
    for (size_t s = 0; s < m; ++s)
        if (int(s) != insert && !in_step) {
            const std::vector<int> phase = Phases(S[s], P).find();
            any |= !phase.empty() && move(M[s], phase);
        }
    std::vector<Layout> o(any ? 2 : 1);
    std::vector<int> before(m, 0);
    std::vector<int64_t> reads;
    for (size_t k = 0; k < o.size(); ++k) {
        static_cast<Reading&>(o[k]) = Reader(k ? M : S, insert, P).read();
        o[k].reads = std::move(k ? M : S);
        o[k].spots = spots;
        for (auto& b : o[k].name) before[size_t(b[0])] = std::max(before[size_t(b[0])], b[2]);
        if (o[k].index[0] >= 0) before[size_t(o[k].index[0])] = std::max(before[size_t(o[k].index[0])], o[k].index[2]);
    }
    if (!any) return std::move(o[0]);
    for (size_t s = 0; s < m; ++s) before[s] = std::min(before[s], o[0].reads[s].L);
    for (size_t i = 0; i < n; ++i)
        if (o[0].use[i] && o[1].use[i]) reads.push_back(int64_t(i));
    return std::move(o[takes(o[1].reads, o[1], reads, before) < takes(o[0].reads, o[0], reads, before)]);
}
// The reads of a library. Either of the two longest segments may be the insert. Stretches cut out of long reads behind an
// adapter are in step, and the last of them is the insert.
inline Layout read_library(std::vector<Segment> S, const std::vector<int>& length, bool cut) {
    std::vector<int> order(S.size());
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return length[size_t(a)] > length[size_t(b)]; });
    Layout best;
    best.insert = order.empty() ? -1 : order[0];
    const std::vector<size_t> spot = put_in_order(S);
    for (size_t k = 0; k < 2 && S.size() > 1; ++k)
        if (length[size_t(order[k])] >= SEED && (!cut || order[k] == int(S.size()) - 1)) {
            Layout x = read_as(S, order[k], cut);
            if (best.reads.empty() || x.rank() > best.rank()) best = std::move(x);
        }
    for (size_t& i : best.spots) i = spot[i];
    return best;
}
}  // namespace layout
}  // namespace vernier
