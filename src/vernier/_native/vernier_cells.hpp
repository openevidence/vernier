// Which barcodes hold a cell.
//
// A droplet takes up some of the soup, the RNA that lysed cells left, and may hold a cell or debris as well. A barcode is therefore of the soup alone (empty droplets, and barcodes misread from others), or
// it holds, besides the soup, debris or a cell of one of the library's types of RNA:
//
//   chance of a cell = P(more than soup | RNA, size) x P(its type of RNA is not the soup) x P(a cell, not debris | size, type)
//
//   Soup.   The histogram of sizes has humps: misread barcodes, empty droplets, cells. All readings of the humps are weighed against each other, by how usual the sizes and numbers would be, and by RNA:
//           the soup is what cells left, so the types of RNA among larger barcodes explain most of it, few types are as small, and single droplets are like their hump as a whole.
//   Types.  Barcodes are divided in two by RNA for as long as the usual one of either part is told from the other part by a hundred to one, and the two parts together predict their barcodes better than the
//           whole does, beyond what so many barcodes would show by chance (Dirichlet-multinomial likelihoods, every barcode judged by compositions learned without it).
//   Test.   A barcode of N molecules in a library whose empty droplets have S holds S of the soup and N - S of its type. The evidence that it holds more than soup is the likelihood of that over the
//           likelihood of soup alone. A type is not the soup if its usual barcode shows so, or would if it had a thousand molecules; or if the soup holds more RNA of other cells than the type does, as for
//           the type that left most of the soup.
//   Size.   Debris gets rarer with size, and cells have a size of their own. What rises above the shelf between the two is cells. The shelf itself may be either, and is weighed by what is known of any
//           library: the more RNA, the likelier a cell, at even odds for 1000 molecules, or for fewer where few were sequenced.
//
// All of this needs counts of molecules. Of a matrix that was scaled, of the logarithms of such, or of one that only tells which features barcodes have, the counts are worked out first.
//
// No random numbers, and no sum that depends on the order of rows, columns or threads: sums over barcodes or features are sums of whole numbers.
#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#else
#include <chrono>
#ifndef VERNIER_OMP_SHIM_DEFINED
#define VERNIER_OMP_SHIM_DEFINED
static inline int omp_get_max_threads() { return 1; }
static inline int omp_get_thread_num() { return 0; }
static inline double omp_get_wtime() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
#endif
#endif

namespace vernier::cells {

struct Counts { const int64_t* ptr; const int32_t* idx; const float* val; int64_t n; int32_t F; };       // CSR, barcodes x features
struct Calls { std::vector<float> p_cell; int64_t called = 0; double soup = 0; int types = 0; };         // soup: molecules of the usual empty droplet (0: none seen)
using Vec = std::vector<double>;
constexpr double NEVER = -1e300;

// What is known of any library before it is seen, read off some 500 real ones. A size or a number: its logarithm follows a logistic distribution about the median, wider below than above; the value is a
// log-density
struct Usual {
    double median, below, above;
    double operator()(double x) const { const double d = std::log(std::max(x, 1.0) / median); return -2 * std::log(std::cosh(0.5 * d / (d < 0 ? below : above))) - std::log(2 * (below + above)); }
};
constexpr Usual STRAY{1, 0, 0.35}, EMPTY{77, 0.95, 0.8}, CELL{8000, 0.75, 0.53};                        // molecules of a misread barcode, of an empty droplet, of a cell
constexpr Usual DEBRIS{1, 0, 1.1};                                                                       // of what else is smaller than an empty droplet, where there is any
constexpr Usual EMPTIES{53000, 0.9, 0.4}, LARGE{8600, 1, 0.46};                                         // how many empty droplets there are, and barcodes of three times their size or more
inline const double RARE = std::log(100.0), NO_SOUP = std::log(200.0), HIDDEN = std::log(20.0);          // one library in a hundred has no cells, one in so many shows no soup; in one of twenty, either makes no hump
inline const double ANY = std::log(8.0);                                                                 // for a number that may be any
constexpr double EVEN = 1000, SLOPE = 5, FEW = 0.05, LENT = 30, UNSEEN = 0.25;                           // cell or debris: see the last part of call_cells

// Sums that do not depend on order are sums of whole numbers: multiples of 2^-B
template <int B> inline int64_t fix(double v) {                // to the nearest whole number, the even one of two
    const double x = std::clamp(v * double(int64_t(1) << B), -0x1p58, 0x1p58);
    return std::fabs(x) < 0x1p51 ? std::bit_cast<int64_t>(x + 0x1.8p52) - std::bit_cast<int64_t>(0x1.8p52) : std::llrint(x);
}
template <int B> inline double unfix(int64_t v) { return double(v) / double(int64_t(1) << B); }
constexpr int COUNT = 18, LIKE = 26, UNIT = 34;                                                         // for counts, log-likelihoods, and numbers of about one

inline double log_gamma(double x) {
    double shift = 1;
    while (x < 8) shift *= x++;
    const double y = 1 / (x * x);
    return (x - 0.5) * std::log(x) - x + 0.91893853320467274 + (1.0 / 12 - y * (1.0 / 360 - y * (1.0 / 1260 - y / 1680))) / x - std::log(shift);
}
// The logarithm of a (a + 1) ... (a + x - 1) and, if SLOPES, its first two derivatives in log a. A part of a molecule counts for that part of the next factor, so that a molecule shared by several
// features is no more surprising than one that is not
struct Rise { double value, slope, bend; };
template <bool SLOPES> inline Rise rise(double x, double a) {
    if (x == 1) return {std::log(a), 1, 0};
    const double k = std::floor(x), part = x - k;
    double v = 0, d = 0, dd = 0;
    if (k <= 12) {
        double p = 1;
        for (int j = 0; j < int(k); ++j) { p *= a + j; if constexpr (SLOPES) { const double r = a / (a + j); d += r; dd += r * r; } }
        v = std::log(p);
    } else for (double sign : {1.0, -1.0}) {                  // log-gamma, digamma and trigamma by Stirling's series, from 8 on
        double z = sign > 0 ? k + a : a, shift = 1, r = 0, s = 0;
        for (; z < 8; ++z) { shift *= z; if constexpr (SLOPES) { r -= 1 / z; s += 1 / (z * z); } }
        const double l = std::log(z), i = 1 / z, y = i * i;
        v += sign * ((z - 0.5) * l - z + i * (1.0 / 12 - y * (1.0 / 360 - y * (1.0 / 1260 - y / 1680))) - (shift != 1 ? std::log(shift) : 0));
        if constexpr (SLOPES) {
            d += sign * a * (r + l - 0.5 * i - y * (1.0 / 12 - y * (1.0 / 120 - y / 252)));
            dd -= sign * a * a * (s + i + y / 2 + y * i * (1.0 / 6 - y * (1.0 / 30 - y / 42)));
        }
    }
    if (part > 0) {
        v += part * std::log(a + k);
        if constexpr (SLOPES) { const double r = a / (a + k); d += part * r; dd += part * r * r; }
    }
    return {v, d, d - dd};
}
inline double odds(double log_odds) { return log_odds >= 0 ? 1 / (1 + std::exp(-log_odds)) : std::exp(log_odds) / (1 + std::exp(log_odds)); }
inline thread_local int g_cells_threads = 0;
inline size_t thread_count() {
    if (g_cells_threads > 0) return size_t(g_cells_threads);
    return size_t(std::max(1, omp_get_max_threads()));
}
inline uint64_t scramble(uint64_t k) { k ^= k >> 30; k *= 0xbf58476d1ce4e5b9ULL; k ^= k >> 27; k *= 0x94d049bb133111ebULL; return k ^ k >> 31; }
// The length of a vector: the squares relative to the largest are neither too large nor too small for whole numbers
inline double length(const Vec& a) {
    double most = 0;
    for (double x : a) most = std::max(most, std::fabs(x));
    if (!(most > 0)) return 0;
    int64_t sum = 0;
    for (double x : a) sum += fix<UNIT>(x / most * (x / most));
    return most * std::sqrt(unfix<UNIT>(sum));
}
// The value of the item at which a share of the weight of all is reached; pairs of value and weight
inline double reached(std::vector<std::pair<double, double>>& v, double share = 0.5) {
    std::sort(v.begin(), v.end());
    double all = 0, sum = 0;
    for (const auto& e : v) all += e.second;
    for (const auto& e : v) if ((sum += e.second) >= share * all) return e.first;
    return 0;
}

// ---------------------------------------------------------------------------------------------------------------------------------------------------------------- counts

constexpr double MOST = 1 << 24, LEAST = 0x1p-18;             // no barcode has as many molecules, and what is less than this part of one is none (see fix)
inline double least(const float* x, int64_t n) {              // the smallest above zero
    double one = std::numeric_limits<double>::infinity();
    for (int64_t a = 0; a < n; ++a) if (x[a] > 0) one = std::min(one, double(x[a]));
    return one;
}
// What one molecule counts for in a barcode with these counts: the greatest number of which all are multiples, if that is above one (Euclid's algorithm, for numbers of single precision)
inline double molecule(const float* x, int64_t n) {
    const double smallest = least(x, n);
    double one = smallest;
    for (int64_t a = 0; a < n && one > 1; ++a) if (x[a] > 0) {
        double u = x[a], v = one;
        while (v > 0.01 * one) { const double r = std::fabs(std::remainder(u, v)); u = v; v = r; }
        one = smallest / std::round(smallest / u);
    }
    return one > 1 && std::isfinite(one) ? one : 1;
}
// Whether these are logarithms, of one more than what the counts come to when scaled to some depth: then their exponentials, less one, are multiples of the smallest. -1 if all are the same, which tells nothing
inline int logarithms(const float* x, int64_t n) {
    const double smallest = least(x, n);
    int are = -1;
    for (int64_t a = 0; a < n; ++a) if (x[a] > smallest) {
        const double u = std::expm1(double(x[a])) / std::expm1(smallest);
        if (!(u < MOST && std::fabs(u - std::round(u)) < 0.01)) return 0;
        are = 1;
    }
    return are;
}
// A matrix of ones tells which features barcodes have, not how often. If a barcode has N of the library's T molecules and a feature Q, it has the feature l = N Q / T times on average, and
// l / (1 - exp(-l)) times if at all. Every N and Q is such that as much is seen as expected: Newton's method, for barcodes and for features in turn
inline void how_often(const std::vector<int64_t>& ptr, const std::vector<int32_t>& idx, int F, std::vector<float>& val) {
    const size_t n = ptr.size() - 1;
    const double T = double(idx.size());
    std::vector<int64_t> from(size_t(F) + 1, 0), row(idx.size());                                       // the same matrix by features
    for (int32_t f : idx) ++from[size_t(f) + 1];
    std::partial_sum(from.begin(), from.end(), from.begin());
    std::vector<int64_t> next(from);
    for (size_t i = 0; i < n; ++i) for (int64_t k = ptr[i]; k < ptr[i + 1]; ++k) row[next[idx[k]]++] = int64_t(i);
    Vec N(n), Q(size_t(F), 0.0);
    for (size_t i = 0; i < n; ++i) N[i] = double(ptr[i + 1] - ptr[i]);
    for (size_t f = 0; f < Q.size(); ++f) Q[f] = double(from[f + 1] - from[f]);
    auto fit = [T](const std::vector<int64_t>& ptr, const auto& idx, Vec& x, const Vec& y) {            // x, given y; the largest change
        int64_t all = 0;
        for (double v : y) all += fix<COUNT>(v);
        double most = 0;
        #pragma omp parallel for num_threads(int(thread_count())) schedule(static) reduction(max : most)
        for (int64_t i = 0; i < int64_t(x.size()); ++i) {
            int64_t a = 0, d = 0, seen = 0;
            for (int64_t k = ptr[i]; k < ptr[i + 1]; ++k) {
                const double v = y[idx[k]], l = x[i] * v / T, u = l / std::expm1(l);
                a += fix<LIKE>(u); d += fix<LIKE>(u * (u + l)); seen += fix<COUNT>(v);
            }
            if (a == 0 || d == 0) continue;
            const double up = std::max(0.5, 1 + double(a) / double(d) * std::log(unfix<LIKE>(a) * T / (x[i] * (unfix<COUNT>(all - seen) + 1))));       // one molecule more is of none it has
            x[i] *= up; most = std::max(most, std::fabs(up - 1));
        }
        return most;
    };
    for (int it = 0; it < 100; ++it) if (const double a = fit(ptr, idx, N, Q), b = fit(from, row, Q, N); std::max(a, b) < 1e-3) break;
    for (size_t i = 0; i < n; ++i) for (int64_t k = ptr[i]; k < ptr[i + 1]; ++k) { const double l = N[i] * Q[idx[k]] / T; val[k] = float(l / -std::expm1(-l)); }
}
// The matrix as the caller needs it: a feature listed twice in a barcode is one, what is not a finite number of LEAST or more is none, and no barcode has more than MOST molecules.
// Barcodes scaled to some depth are scaled back if most are scaled, and so are the logarithms of such
struct Matrix {
    const int64_t* ptr; const int32_t* idx; const float* val;
    int64_t n; int32_t F;
    std::vector<int64_t> p; std::vector<int32_t> f; std::vector<float> v;
    explicit Matrix(const Counts& X) : ptr(X.ptr), idx(X.idx), val(X.val), n(X.n), F(X.F) {
        int64_t odd = 0, out = 0, twice = 0, many = 0, scaled = 0, uneven = 0, logs = 0;               // many: barcodes with three features or more; true counts of so few are seldom all multiples of one number
        #pragma omp parallel num_threads(int(thread_count())) reduction(+ : odd, out, twice, many, scaled, uneven, logs)
        {
            std::vector<int64_t> seen(size_t(F), -1);
            #pragma omp for schedule(static)
            for (int64_t i = 0; i < n; ++i) {
                double sum = 0;
                for (int64_t k = ptr[i]; k < ptr[i + 1]; ++k) {
                    if (idx[k] < 0 || idx[k] >= F) { ++out; continue; }
                    odd += !(val[k] >= LEAST) || seen[idx[k]] == i;
                    seen[idx[k]] = i; sum += val[k]; twice += val[k] != 1;
                }
                odd += !(sum <= MOST);
                if (const int64_t m = ptr[i + 1] - ptr[i]; m >= 3) {
                    const int log = logarithms(val + ptr[i], m);
                    ++many; scaled += molecule(val + ptr[i], m) > 1; uneven += log >= 0; logs += log > 0;
                }
            }
        }
        if (out) throw std::invalid_argument("a column number outside the matrix");
        const bool log = 2 * logs > uneven, multiple = !log && 2 * scaled > many;
        if (!odd && !log && !multiple && twice) return;
        std::vector<std::pair<int32_t, float>> row;
        p.assign(1, 0);
        double max_row_sum = 0;
        for (int64_t i = 0; i < n; ++i) {
            row.clear();
            for (int64_t k = ptr[i]; k < ptr[i + 1]; ++k) if (val[k] > 0 && std::isfinite(val[k])) row.push_back({idx[k], val[k]});
            std::sort(row.begin(), row.end());
            for (size_t a = 0; a < row.size();) {
                double s = 0;
                const int32_t at = row[a].first;
                for (; a < row.size() && row[a].first == at; ++a) s += row[a].second;
                f.push_back(at); v.push_back(float(std::min(s, double(std::numeric_limits<float>::max()))));
            }
            const size_t from = size_t(p.back());
            const int64_t m = int64_t(v.size() - from);
            if (log) for (size_t a = from; a < v.size(); ++a) v[a] = float(std::expm1(double(v[a])));
            const double one = log ? least(v.data() + from, m) : multiple ? molecule(v.data() + from, m) : 1;
            double sum = 0;
            for (size_t a = from; a < v.size(); ++a) sum += v[a] = one != 1 ? float(std::round(v[a] / one)) : v[a];
            if (sum > max_row_sum) max_row_sum = sum;
            size_t end = from;
            for (size_t a = from; a < v.size(); ++a) if (v[a] >= LEAST) { f[end] = f[a]; v[end++] = v[a]; }
            f.resize(end); v.resize(end);
            p.push_back(int64_t(end));
        }
        if (max_row_sum > MOST) {
            const double sc = MOST / max_row_sum;
            size_t w = 0;
            for (int64_t i = 0; i < n; ++i) {
                const size_t a0 = size_t(p[i]), a1 = size_t(p[i + 1]);
                p[i] = int64_t(w);
                for (size_t a = a0; a < a1; ++a) {
                    const float nv = float(double(v[a]) * sc);
                    if (nv >= LEAST) { f[w] = f[a]; v[w++] = nv; }
                }
            }
            p[n] = int64_t(w);
            f.resize(w); v.resize(w);
        }
        if (!v.empty() && std::all_of(v.begin(), v.end(), [](float x) { return x == 1; })) {
            how_often(p, f, F, v);
            double max_ho = 0.0;
            for (int64_t i = 0; i < n; ++i) {
                double s_ho = 0.0;
                for (int64_t a = p[i]; a < p[i + 1]; ++a) s_ho += v[size_t(a)];
                if (s_ho > max_ho) max_ho = s_ho;
            }
            if (max_ho > MOST) {
                const double sc = MOST / max_ho;
                size_t w = 0;
                for (int64_t i = 0; i < n; ++i) {
                    const size_t a0 = size_t(p[i]), a1 = size_t(p[i + 1]);
                    p[i] = int64_t(w);
                    for (size_t a = a0; a < a1; ++a) {
                        const float nv = float(double(v[a]) * sc);
                        if (nv >= LEAST) { f[w] = f[a]; v[w++] = nv; }
                    }
                }
                p[n] = int64_t(w);
                f.resize(w); v.resize(w);
            }
        }
        ptr = p.data(); idx = f.data(); val = v.data();
    }
};

// Some barcodes, with the features they hold numbered anew
struct Rows {
    std::vector<int64_t> ptr{0}, row;
    std::vector<int32_t> idx, feature;
    std::vector<float> val;
    std::vector<uint64_t> key;                                // the same for equal barcodes, whatever the order of features
    Vec N;
    int64_t size() const { return int64_t(N.size()); }
    int F() const { return int(feature.size()); }
};
template <class M> Rows pick(const M& X, const std::vector<int64_t>& rows, int F, const std::vector<int32_t>& order = {}) {     // order: that in which features are numbered
    Rows R;
    std::vector<uint8_t> has(size_t(F), 0);
    for (int64_t i : rows) { for (int64_t k = X.ptr[i]; k < X.ptr[i + 1]; ++k) has[X.idx[k]] = 1; R.ptr.push_back(R.ptr.back() + X.ptr[i + 1] - X.ptr[i]); }
    std::vector<int32_t> to(size_t(F), -1);
    for (int o = 0; o < F; ++o) if (const int f = order.empty() ? o : order[size_t(o)]; has[f]) { to[f] = R.F(); R.feature.push_back(f); }
    R.idx.resize(size_t(R.ptr.back())); R.val.resize(size_t(R.ptr.back()));
    #pragma omp parallel for num_threads(int(thread_count())) schedule(static)
    for (int64_t a = 0; a < int64_t(rows.size()); ++a) for (int64_t k = X.ptr[rows[a]], o = R.ptr[a]; k < X.ptr[rows[a] + 1]; ++k, ++o) { R.idx[o] = to[X.idx[k]]; R.val[o] = X.val[k]; }
    return R;
}
inline Rows part(const Rows& X, const std::vector<int64_t>& rows) {
    Rows R = pick(X, rows, X.F());
    for (int32_t& f : R.feature) f = X.feature[f];
    for (int64_t i : rows) { R.N.push_back(X.N[i]); R.row.push_back(X.row[i]); R.key.push_back(X.key[i]); }
    return R;
}
// Molecules by feature of the barcodes i for which on(i)
template <class M, class On> std::vector<int64_t> pooled(const M& X, int64_t n, int F, On on) {
    std::vector<std::vector<int64_t>> each(thread_count());
    std::vector<int64_t> all(size_t(F), 0);
    #pragma omp parallel num_threads(int(thread_count()))
    {
        auto& s = each[size_t(omp_get_thread_num())];
        s.assign(size_t(F), 0);
        #pragma omp for schedule(static)
        for (int64_t i = 0; i < n; ++i) if (on(i)) for (int64_t k = X.ptr[i]; k < X.ptr[i + 1]; ++k) s[X.idx[k]] += fix<COUNT>(X.val[k]);
        #pragma omp for schedule(static)
        for (int f = 0; f < F; ++f) for (const auto& t : each) if (!t.empty()) all[f] += t[f];
    }
    return all;
}

// ------------------------------------------------------------------------------------------------------------------------------------------------------------- types of RNA

constexpr double CHANCE = 0.4549364231195725;                                                            // the median of the square of a normal deviate
constexpr double ALIKE = 1e7;                                                                             // alpha of barcodes of one composition: no more alike than this can be told

// What a group of barcodes holds besides the soup: its molecules by feature. For what it has not shown, the library's composition counts as `unseen` molecules more
struct Profile {
    Vec S;
    double M = 0, unseen = 0, alpha = 1000;                   // of all features; how alike the barcodes are (Dirichlet-multinomial)
    void learn(const std::vector<int64_t>& T, double barcodes, double soup, const Vec& q) {
        S.resize(T.size());
        int64_t all = 0;
        for (size_t f = 0; f < T.size(); ++f) all += fix<COUNT>(S[f] = std::max(0.0, unfix<COUNT>(T[f]) - barcodes * soup * q[f]));
        M = unfix<COUNT>(all);
        if (unseen <= 0) unseen = std::max(1.0, 0.1 * M);
    }
    double share(double s, double base) const { return (s + unseen * base) / (M + unseen); }
    double without(double s, double base, double x, double N) const { return (std::max(0.0, s - x) + unseen * base) / (std::max(0.0, M - N) + unseen); }     // for one of its own
};
// The features at hand: the soup's composition, and the molecules of the whole library, one half more for each feature; all: their sum over all features. soup: molecules of it in every droplet
struct World { double soup = 0, all = 0; Vec q, base; };

// Log-likelihood of barcode i as one of the group p, and with G its first two derivatives in log alpha and in log unseen. own: it is one of them, and judged without what it brought
template <bool G> inline std::array<double, 5> weigh(const Rows& X, int64_t i, const Profile& p, const World& W, bool own) {
    const double N = X.N[i], s = std::min(1.0, W.soup / N), soup = s * N, others = 1 / (W.all - N), whole = 1 / ((own ? std::max(0.0, p.M - (N - soup)) : p.M) + p.unseen), part = p.unseen * whole;
    int64_t l = 0, g = 0, h = 0, u = 0, v = 0;
    for (int64_t k = X.ptr[i]; k < X.ptr[i + 1]; ++k) {
        const int f = X.idx[k];
        const double x = X.val[k], q = W.q[f], b = (W.base[f] - x) * others, c = ((own ? std::max(0.0, p.S[f] - (x - soup * q)) : p.S[f]) + p.unseen * b) * whole, a = s * q + (1 - s) * c;
        const Rise d = rise<G>(x, p.alpha * a);
        l += fix<LIKE>(d.value);
        if constexpr (G) {
            const double r = (1 - s) * part * (b - c) / a;    // what a gains with log unseen, relative to a
            g += fix<LIKE>(d.slope); h += fix<LIKE>(d.bend); u += fix<LIKE>(d.slope * r); v += fix<LIKE>((d.bend - d.slope) * r * r);
        }
    }
    const Rise d = rise<G>(N, p.alpha);
    return {unfix<LIKE>(l) - d.value, unfix<LIKE>(g) - d.slope, unfix<LIKE>(h) - d.bend, unfix<LIKE>(u), unfix<LIKE>(v) + (1 - 2 * part) * unfix<LIKE>(u)};
}

// Newton's step towards the greatest likelihood, of derivatives summed over barcodes
struct Step {
    int64_t g = 0, h = 0, u = 0, v = 0;                       // in log alpha, in log unseen
    void add(const std::array<double, 5>& d) { g += fix<COUNT>(d[1]); h += fix<COUNT>(d[2]); u += fix<COUNT>(d[3]); v += fix<COUNT>(d[4]); }
    void add(const Step& s) { g += s.g; h += s.h; u += s.u; v += s.v; }
    static double move(double& x, int64_t g, int64_t h, double most) {       // the change of log x
        const double was = x;
        x = std::clamp(x * std::exp(h < 0 ? std::clamp(-double(g) / double(h), -1.4, 1.4) : g > 0 ? 1.4 : g < 0 ? -1.4 : 0.0), 1.0, most);
        return std::fabs(std::log(x / was));
    }
    double alpha(double& a) const { return move(a, g, h, ALIKE); }
    double unseen(double& a) const { return move(a, u, v, 1e12); }
};
#pragma omp declare reduction(+ : Step : omp_out.add(omp_in))
inline void disperse(const Rows& X, Profile& p, const World& W) {
    for (int it = 0; it < 25; ++it) {
        Step s;
        #pragma omp parallel for num_threads(int(thread_count())) schedule(dynamic, 64) reduction(+ : s)
        for (int64_t i = 0; i < X.size(); ++i) s.add(weigh<true>(X, i, p, W, true));
        const double a = s.alpha(p.alpha), u = s.unseen(p.unseen);
        if (a < 0.02 && u < 0.05) break;
    }
}

// Where barcodes lie on the axis along which they differ most: the leading eigenvector of the cosines between what each barcode has beyond the composition p expects of it (power iterations; the
// matrix of cosines has no negative eigenvalue, and the start depends on the barcodes' content alone). load: what a molecule of each feature adds to where its barcode lies; then the
// barcodes are taken as they are, not by their cosines, and the axis is that of all together, however little each shows of it
inline Vec axis(const Rows& X, const Profile& p, const World& W, Vec* load = nullptr) {
    const int64_t n = X.size();
    const int F = X.F();
    int64_t mol = 0;
    for (double v : X.N) mol += fix<COUNT>(v);
    const double c = std::max(1e-9, (load ? std::sqrt(double(n)) : double(n)) / unfix<COUNT>(mol));       // features seen less often than in every barcode, or in all together, count for less
    Vec q(F), w(F), v(F), len(n, 1.0), u(n), z(n), s(n);
    double max_w = 0;
    for (int f = 0; f < F; ++f) { q[f] = p.share(p.S[f], W.base[f] / W.all); w[f] = 1 / (q[f] + c); max_w = std::max(max_w, w[f]); }
    const double ws = max_w > 1.0 ? 1.0 / max_w : 1.0;
    int64_t aa = 0, bb = 0, ab = 0;
    for (int f = 0; f < F; ++f) { const double ww = w[f] * ws; aa += fix<UNIT>(W.q[f] * W.q[f] * ww); bb += fix<UNIT>(q[f] * q[f] * ww); ab += fix<UNIT>(W.q[f] * q[f] * ww); }
    const double A = unfix<UNIT>(aa) / ws, B = unfix<UNIT>(bb) / ws, C = unfix<UNIT>(ab) / ws;
    #pragma omp parallel for num_threads(int(thread_count())) schedule(static)
    for (int64_t i = 0; i < n; ++i) {
        const double l = s[i] = std::min(1.0, W.soup / X.N[i]);
        if (!load) {
            int64_t a = 0;
            for (int64_t k = X.ptr[i]; k < X.ptr[i + 1]; ++k) { const int f = X.idx[k]; const double r = X.val[k] / X.N[i]; a += fix<UNIT>((r * r - 2 * r * (l * W.q[f] + (1 - l) * q[f])) * (w[f] * ws)); }
            const double d = unfix<UNIT>(a) / ws + l * l * A + (1 - l) * (1 - l) * B + 2 * l * (1 - l) * C;
            len[i] = d > 1e-9 ? 1 / std::sqrt(d) : 0;
        }
        u[i] = double(X.key[i] >> 11) * 0x1p-53 - 0.5;
    }
    std::vector<std::vector<int64_t>> each(thread_count());
    auto unit = [&](Vec& a) { const double l = length(a); if (l > 0) for (double& x : a) x *= 1 / l; return l > 0; };     // to length one; false if it is nought
    if (!unit(u)) return Vec(n, 0.0);
    for (int it = 0; it < 30; ++it) {
        int64_t ts = 0, tq = 0, os = 0, oq = 0, same = 0;
        #pragma omp parallel num_threads(int(thread_count())) reduction(+ : ts, tq)
        {
            auto& t = each[size_t(omp_get_thread_num())];
            t.assign(size_t(F), 0);
            #pragma omp for schedule(static)
            for (int64_t i = 0; i < n; ++i) {
                const double a = u[i] * len[i];
                ts += fix<UNIT>(a * s[i]); tq += fix<UNIT>(a * (1 - s[i]));
                for (int64_t k = X.ptr[i]; k < X.ptr[i + 1]; ++k) t[X.idx[k]] += fix<UNIT>(a / X.N[i] * X.val[k]);
            }
        }
        double max_v = 0;
        #pragma omp parallel for num_threads(int(thread_count())) schedule(static) reduction(max : max_v)
        for (int f = 0; f < F; ++f) {
            int64_t b = 0;
            for (const auto& t : each) if (!t.empty()) b += t[f];
            v[f] = (unfix<UNIT>(b) - unfix<UNIT>(ts) * W.q[f] - unfix<UNIT>(tq) * q[f]) * w[f];
            max_v = std::max(max_v, std::fabs(v[f]));
        }
        const double vs = max_v > 1.0 ? 1.0 / max_v : 1.0;
        #pragma omp parallel for num_threads(int(thread_count())) schedule(static) reduction(+ : os, oq)
        for (int f = 0; f < F; ++f) {
            const double vf = v[f] * vs;
            os += fix<UNIT>(vf * W.q[f]); oq += fix<UNIT>(vf * q[f]);
        }
        #pragma omp parallel for num_threads(int(thread_count())) schedule(static)
        for (int64_t i = 0; i < n; ++i) {
            int64_t b = 0;
            for (int64_t k = X.ptr[i]; k < X.ptr[i + 1]; ++k) b += fix<UNIT>(X.val[k] / X.N[i] * (v[X.idx[k]] * vs));
            z[i] = ((unfix<UNIT>(b) - s[i] * unfix<UNIT>(os) - (1 - s[i]) * unfix<UNIT>(oq)) / vs) * len[i];
        }
        if (!unit(z)) return Vec(n, 0.0);
        for (int64_t i = 0; i < n; ++i) same += fix<UNIT>(z[i] * u[i]);
        std::swap(u, z);
        if (it > 4 && 1 - unfix<UNIT>(same) < 1e-3) break;
    }
    if (load) *load = std::move(v);
    return u;
}

// How far the usual one of these barcodes lies from the composition of all on the axis along which they differ most, in squares of the distance that chance makes: CHANCE if all have one composition, as
// droplets of soup do but for the few that hold more; cells of even one type differ from one another. The axis is learned from one half of the barcodes and tried on the other. F: features of the library
inline double apart(const Rows& X, int F, const Vec& base, double all) {
    std::vector<int64_t> half[2];
    for (int64_t i = 0; i < X.size(); ++i) half[X.key[i] & 1].push_back(i);
    if (half[0].size() < 2 || half[1].size() < 2) return 0;
    const Rows part_of[2] = {part(X, half[0]), part(X, half[1])};
    std::vector<std::pair<double, double>> far;
    for (int h : {0, 1}) {
        const Rows &A = part_of[h], &B = part_of[1 - h];
        World W;
        W.all = all; W.q.assign(A.feature.size(), 0.0);
        for (int f : A.feature) W.base.push_back(base[f]);
        Profile p;
        p.unseen = 1;
        p.learn(pooled(A, A.size(), A.F(), [](int64_t) { return true; }), 0, 0, W.q);
        Vec v, load(F, 0.0);
        axis(A, p, W, &v);
        for (size_t f = 0; f < v.size(); ++f) load[A.feature[f]] = v[f];
        const std::vector<int64_t> sum = pooled(B, B.size(), B.F(), [](int64_t) { return true; });
        double max_l = 0;
        for (int f = 0; f < B.F(); ++f) max_l = std::max(max_l, std::fabs(load[B.feature[f]]));
        int64_t n = 0, a = 0, b = 0;
        if (max_l > 0) for (int f = 0; f < B.F(); ++f) {
            const double l = load[B.feature[f]] / max_l, x = unfix<COUNT>(sum[f]);
            n += sum[f]; a += fix<COUNT>(x * l); b += fix<COUNT>(x * l * l);
        }
        const double M = unfix<COUNT>(n), mean = M > 0 ? unfix<COUNT>(a) / M : 0.0, var = M > 0 ? unfix<COUNT>(b) / M - mean * mean : 0.0;
        for (int64_t i = 0; i < B.size() && var > 0; ++i) {
            int64_t s = 0;
            for (int64_t k = B.ptr[i]; k < B.ptr[i + 1]; ++k) s += fix<LIKE>(B.val[k] * (load[B.feature[B.idx[k]]] / max_l - mean));
            far.push_back({unfix<LIKE>(s) * unfix<LIKE>(s) / (B.N[i] * var), 1});
        }
    }
    return reached(far);
}

// Barcodes divided in two: by the axis, then every barcode goes where it is likelier until none moves. Empty unless the usual barcode of either part is told from the other by `sure`, and all of them are
// predicted better by the compositions of the parts than by that of the whole, by `need`
struct Parts { std::vector<uint8_t> side; Profile of[2]; };
inline Parts divide(const Rows& X, const Profile& one, const World& W, double sure, double need) {
    const int64_t n = X.size();
    Parts D;
    if (n < 4) return D;
    std::vector<uint8_t>& side = D.side;
    const Vec u = axis(X, one, W);
    Vec s = u;
    std::sort(s.begin(), s.end());
    double all = 0, sum = 0, best = 0, cut = 0;
    for (double v : s) all += v;
    for (int64_t i = 0; i + 1 < n; ++i) {
        sum += s[i];
        const double a = double(i + 1), b = double(n) - a, d = sum / a - (all - sum) / b;
        if (s[i + 1] - s[i] > 1e-9 * std::fabs(s[i]) && a * b * d * d > best) { best = a * b * d * d; cut = 0.5 * (s[i] + s[i + 1]); }
    }
    if (best <= 0) return D;
    side.resize(size_t(n));
    for (int64_t i = 0; i < n; ++i) side[i] = u[i] > cut;
    Profile (&P)[2] = D.of;
    Vec l[2] = {Vec(n), Vec(n)};
    double alpha = one.alpha;
    int64_t big = 0;
    auto told = [&] {                                         // the evidence for its own part of the usual barcode of either part, the lesser
        std::vector<std::pair<double, double>> v[2];
        for (int64_t i = 0; i < n; ++i) v[side[i]].push_back({l[side[i]][i] - l[1 - side[i]][i], X.N[i]});
        return v[0].empty() || v[1].empty() ? NEVER : std::min(reached(v[0]), reached(v[1]));
    };
    double usual = NEVER;
    for (int it = 0; it < 30; ++it) {
        big = std::accumulate(side.begin(), side.end(), int64_t(0));
        for (int h : {0, 1}) { P[h].learn(pooled(X, n, X.F(), [&](int64_t i) { return side[i] == h; }), double(h ? big : n - big), W.soup, W.q); P[h].alpha = alpha; if (P[h].M <= 0) return {}; }
        int64_t moved = 0;
        Step s[2];
        #pragma omp parallel for num_threads(int(thread_count())) schedule(dynamic, 64) reduction(+ : moved, s[ : 2])
        for (int64_t i = 0; i < n; ++i) {
            const int at = side[i];
            const auto a = weigh<true>(X, i, P[at], W, true);
            l[at][i] = a[0]; l[1 - at][i] = weigh<false>(X, i, P[1 - at], W, false)[0];
            s[at].add(a);
            const uint8_t to = l[1][i] > l[0][i];
            moved += to != at; side[i] = to;
        }
        const double u = std::max(s[0].unseen(P[0].unseen), s[1].unseen(P[1].unseen)), was = usual;
        s[0].add(s[1]);
        const bool still = s[0].alpha(alpha) < 0.05 && u < 0.2 && moved * 1000 <= n;
        if (it < 2 && !still) continue;
        usual = told();
        if (usual == NEVER) return {};
        if (still || (it > 2 && usual < 1.01 * was)) break;    // or until the parts get no easier to tell
    }
    if (usual < sure) return {};
    int64_t gain = 0;
    #pragma omp parallel for num_threads(int(thread_count())) schedule(dynamic, 64) reduction(+ : gain)
    for (int64_t i = 0; i < n; ++i) gain += fix<COUNT>(l[side[i]][i] - weigh<false>(X, i, one, W, true)[0]);
    if (unfix<COUNT>(gain) <= need) return {};
    P[0].alpha = P[1].alpha = alpha;
    return D;
}

struct Type { Rows X; World W; Profile p; };
inline Type type_of(Rows X, double soup, const Vec& q, const Vec& base, double all, double unseen, double alpha);

// Cross-validated log-predictive Bayes factor comparing a two-part Dirichlet-multinomial population learned on each hash half
// against one homogeneous Dirichlet-multinomial profile of the same dispersion; <= 0 in expectation when all rows share one profile
inline double cv_structure(const Rows& G, int F, const Vec& base, double all_base) {
    std::vector<int64_t> half[2];
    for (int64_t i = 0; i < G.size(); ++i) half[G.key[i] & 1].push_back(i);
    if (half[0].size() < 4 || half[1].size() < 4) return 0;
    const Vec none(F, 0.0);
    World W;
    W.all = all_base; W.q.assign(size_t(G.F()), 0.0);
    for (int f : G.feature) W.base.push_back(base[f]);
    int64_t total_gain = 0;
    for (int h : {0, 1}) {
        Type TA = type_of(part(G, half[h]), 0, none, base, all_base, 0, 1000);
        Parts DA = divide(TA.X, TA.p, TA.W, NEVER, NEVER);
        if (DA.side.empty()) continue;
        std::vector<int8_t> mark(size_t(G.size()), -1);
        int64_t n1 = 0;
        for (size_t q = 0; q < half[h].size(); ++q) {
            mark[size_t(half[h][q])] = int8_t(DA.side[q]);
            n1 += DA.side[q];
        }
        const double pi1 = std::clamp(double(n1) / double(half[h].size()), 1e-4, 1.0 - 1e-4), pi0 = 1.0 - pi1;
        Profile oneA, PA[2];
        oneA.learn(pooled(G, G.size(), G.F(), [&](int64_t i) { return mark[size_t(i)] >= 0; }), 0, 0, W.q);
        oneA.alpha = TA.p.alpha; oneA.unseen = TA.p.unseen;
        for (int sd : {0, 1}) {
            PA[sd].learn(pooled(G, G.size(), G.F(), [&](int64_t i) { return mark[size_t(i)] == sd; }), 0, 0, W.q);
            PA[sd].alpha = oneA.alpha;
            PA[sd].unseen = DA.of[sd].unseen;
        }
        const int64_t nB = int64_t(half[1 - h].size());
        int64_t h_gain = 0;
        #pragma omp parallel for num_threads(int(thread_count())) schedule(dynamic, 64) reduction(+ : h_gain)
        for (int64_t bi = 0; bi < nB; ++bi) {
            const int64_t ib = half[1 - h][size_t(bi)];
            const double l_one = weigh<false>(G, ib, oneA, W, false)[0];
            const double l0 = weigh<false>(G, ib, PA[0], W, false)[0] + std::log(pi0);
            const double l1 = weigh<false>(G, ib, PA[1], W, false)[0] + std::log(pi1);
            const double m = std::max(l0, l1);
            h_gain += fix<COUNT>((m + std::log(std::exp(l0 - m) + std::exp(l1 - m))) - l_one);
        }
        total_gain += h_gain;
    }
    return unfix<COUNT>(total_gain);
}
inline Type type_of(Rows X, double soup, const Vec& q, const Vec& base, double all, double unseen = 0, double alpha = 1000) {       // unseen, alpha: where to start from
    Type t;
    t.X = std::move(X);
    t.W.soup = soup; t.W.all = all;
    t.p.unseen = unseen; t.p.alpha = alpha;
    for (int f : t.X.feature) { t.W.q.push_back(q[f]); t.W.base.push_back(base[f]); }
    t.p.learn(pooled(t.X, t.X.size(), t.X.F(), [](int64_t) { return true; }), double(t.X.size()), soup, t.W.q);
    disperse(t.X, t.p, t.W);
    return t;
}
inline std::vector<Type> types(Type whole, const Vec& q, const Vec& base, double sure, double need) {
    std::vector<Type> open, done;
    open.push_back(std::move(whole));
    while (!open.empty()) {
        Type t = std::move(open.back());
        open.pop_back();
        const Parts D = divide(t.X, t.p, t.W, sure, need);
        if (D.side.empty()) { done.push_back(std::move(t)); continue; }
        std::vector<int64_t> half[2];
        for (int64_t i = 0; i < t.X.size(); ++i) half[D.side[i]].push_back(i);
        for (int h : {1, 0}) open.push_back(type_of(part(t.X, half[h]), t.W.soup, q, base, t.W.all, D.of[h].unseen, D.of[h].alpha));
    }
    return done;
}

// ------------------------------------------------------------------------------------------------------------------------------------------------------------------ sizes

// Bins of whole numbers from 1 on: one for every number below 8, then four an octave. from: the first number of each bin, and the end; width: in octaves
struct Bins {
    Vec from, width;
    explicit Bins(double top) {
        for (int k = 1; k < 8; ++k) from.push_back(k);
        for (int k = 0; from.back() <= top; ++k) from.push_back(std::ceil(8 * std::exp2(0.25 * k) - 1e-9));
        for (size_t j = 0; j + 1 < from.size(); ++j) width.push_back(std::log2((from[j + 1] - 0.5) / (from[j] - 0.5)));
    }
    int count() const { return int(width.size()); }
    int of(double size) const { return std::clamp(int(std::upper_bound(from.begin(), from.end(), std::floor(size + 0.5)) - from.begin()) - 1, 0, count() - 1); }
};

// size: molecules of its usual barcode (where half of its molecules are reached); n: barcodes within a factor of 1.5 of that; above, beside: types of RNA whose usual barcode is at least twice as large, and
// within a factor of two; far: how far its RNA is from any mixture of the types above it (Kullback-Leibler, a molecule); apart: how far its usual barcode lies from the whole, see apart()
struct Hump { double size, n; int above = 0, beside = 0; double far = 0, apart = 0; };
// Humps of molecules on log size that stand out from the valleys beside them by five standard errors and a tenth of their height
inline std::vector<Hump> humps(const Vec& N, double top) {
    // a histogram as fine as sizes get: whole numbers below 64, then 64 bins an octave
    auto fine = [](double n) { n = std::floor(n + 0.5); return n < 64 ? int(n) : 64 + int(64 * (std::log2(n) - 6) + 1e-9); };
    auto size_of = [](int b) { return b < 64 ? double(b) : 64 * std::exp2((b - 64) / 64.0); };
    std::vector<int64_t> n(size_t(fine(top)) + 2, 0), m(n.size(), 0);
    for (double v : N) if (v >= 0.5) { const int b = fine(v); ++n[b]; m[b] += fix<COUNT>(v); }
    const Bins G(top);
    const int B = G.count();
    Vec c(B, 0.0), d(B, 0.0), se(B);
    for (size_t b = 1; b < n.size(); ++b) if (n[b]) { const int j = G.of(size_of(int(b))); c[j] += double(n[b]); d[j] += unfix<COUNT>(m[b]); }
    for (int j = 0; j < B; ++j) { d[j] /= G.width[j]; se[j] = c[j] > 0 ? d[j] / std::sqrt(c[j]) : std::sqrt(G.from[j] * G.from[j + 1]) / G.width[j]; }
    std::vector<int> peak, keep;
    for (int j = 0; j < B; ++j) if (c[j] > 0 && (j == 0 || d[j] >= d[j - 1]) && (j + 1 == B || d[j] > d[j + 1])) peak.push_back(j);
    std::stable_sort(peak.begin(), peak.end(), [&](int a, int b) { return d[a] > d[b]; });
    auto valley = [&](int a, int b) { return int(std::min_element(d.begin() + std::min(a, b), d.begin() + std::max(a, b) + 1) - d.begin()); };
    for (int j : peak) if (std::all_of(keep.begin(), keep.end(), [&](int q) { const int v = valley(j, q); return d[j] - d[v] >= 5 * std::hypot(se[j], se[v]) && d[v] <= 0.9 * d[j]; })) keep.push_back(j);
    std::sort(keep.begin(), keep.end());
    std::vector<Hump> out;
    for (size_t a = 0; a < keep.size(); ++a) {
        const double at = std::sqrt(G.from[keep[a]] * G.from[keep[a] + 1]), lo = std::max(at / 2, a ? G.from[valley(keep[a - 1], keep[a])] : 1), hi = std::min(at * 2, a + 1 < keep.size() ? G.from[valley(keep[a], keep[a + 1])] : 2 * top + 1);
        std::vector<std::pair<double, double>> v;
        for (size_t b = 1; b < n.size(); ++b) if (n[b] && size_of(int(b)) >= lo && size_of(int(b)) < hi) v.push_back({size_of(int(b)), unfix<COUNT>(m[b])});
        Hump h{std::max(1.0, reached(v)), 0};
        for (size_t b = 1; b < n.size(); ++b) if (size_of(int(b)) >= h.size / 1.5 && size_of(int(b)) <= h.size * 1.5) h.n += double(n[b]);
        if (h.n >= 25) out.push_back(h);
    }
    return out;
}

// Molecules of an empty droplet, 0 if none is seen. From the smallest on, humps are read as misread barcodes, other debris, the soup, and cells, any of which may be missing; the likeliest reading counts.
// hidden: types that may be the soup though it makes no hump; sizes: of all barcodes of three molecules or more, in order
inline double soup_size(const std::vector<Hump>& H, const std::vector<Hump>& hidden, const Vec& sizes) {
    // How likely t of T types of RNA are no larger than the hump if their share follows a beta distribution, over how likely that is if any share is as good as another
    auto share = [](double t, double T, double a, double b) {
        return log_gamma(T + 2) - log_gamma(t + 1) - log_gamma(T - t + 1) + log_gamma(t + a) + log_gamma(T - t + b) - log_gamma(T + a + b) - log_gamma(a) - log_gamma(b) + log_gamma(a + b);
    };
    // The soup is what cells left, and misread barcodes are of both: few types are as small (the first beside a hump is its own), and the types above explain a part exp(-far) of their RNA, the likelier the
    // larger. Cells may be of any type
    auto left = [&](const Hump& h) { const double t = std::max(0, h.beside - 1); return share(t, h.above + t, 1, 20) + (h.above ? std::log(2.5) - 2 * h.far : 0.0); };
    // Droplets of soup are more alike than cells: the odds are as 4 to how far apart they are, or to what chance makes of it. Barcodes of a few molecules cannot show it
    auto alike = [](const Hump& h) { return std::log(4 / std::max(h.apart, CHANCE)) * h.size / (h.size + 10); };
    const size_t J = H.size();
    Vec strays(J + 1, 0.0), cells(J + 1, 0.0);                // of the first j humps as misread barcodes and debris, whose number may be any; of all from the j-th on as cells
    for (size_t j = 0; j < J; ++j) strays[j + 1] = strays[j] + (j ? DEBRIS(H[j].size) : STRAY(H[j].size) - ANY) + left(H[j]);
    for (size_t j = J; j-- > 0;) cells[j] = cells[j + 1] + CELL(H[j].size) + share(H[j].beside, H[j].above + H[j].beside, 2, 1);
    auto above = [&](size_t j, double soup, int types) {      // of all larger barcodes as cells; or there are none, if no type is larger
        const double some = cells[j] + LARGE(double(sizes.end() - std::lower_bound(sizes.begin(), sizes.end(), 3 * soup)));
        return j < J ? some : std::max(some - HIDDEN, types ? NEVER : -RARE);
    };
    double best = NEVER, soup = 0;
    for (size_t j = 0; j <= J; ++j) best = std::max(best, strays[j] + (j ? above(j, H[j - 1].size, H[j - 1].above) : above(0, 1, 0)) - NO_SOUP);
    for (size_t j = 0; j < J; ++j) if (const double v = strays[j] + EMPTY(H[j].size) + EMPTIES(H[j].n) + left(H[j]) + alike(H[j]) + above(j + 1, H[j].size, H[j].above); v > best) { best = v; soup = H[j].size; }
    for (const Hump& h : hidden) {                            // the soup as the barcodes of a type, apart from the humps or as the larger part of some
        size_t j = 0;
        while (j < J && H[j].size < h.size / 1.5) ++j;
        double v = strays[j] + EMPTY(h.size) + EMPTIES(h.n) + left(h) - HIDDEN;
        for (; j < J && H[j].size <= h.size * 1.5 && h.n >= 0.5 * H[j].n; ++j) v += alike(H[j]);
        if (v += above(j, h.size, h.above); v > best) { best = v; soup = h.size; }
    }
    return soup;
}

// Of the barcodes of every size, the part that may be debris, by the histogram w of the sizes of one type of RNA from bin `first` on. Debris only gets rarer with size: before the first valley of the
// histogram all may be debris, and from there on no more than the valley is high. Where sizes rise from the first bin on no debris is seen; a quarter of that bin may be some. Every valley counts by the
// likelihood of the best histogram that has its first one there, each turn being worth what is rare
inline Vec debris(const Vec& w, const Vec& width, int first) {
    struct Block { double w, d; int n; };
    const int n = int(w.size()) - first;
    auto push = [&](std::vector<Block>& P, int j, bool rises) {      // one bin more to a stretch that only falls or rises; the change of its log-likelihood
        auto of = [](const Block& b) { return b.w > 0 ? b.w * std::log(b.w / b.d) : 0.0; };
        Block q{w[first + j], width[first + j], 1};
        double was = 0;
        while (!P.empty() && (rises ? P.back().w * q.d > q.w * P.back().d : P.back().w * q.d < q.w * P.back().d)) { const Block& b = P.back(); was += of(b); q = {q.w + b.w, q.d + b.d, q.n + b.n}; P.pop_back(); }
        P.push_back(q);
        return of(q) - was;
    };
    // of the bins from a to b as one stretch, falling (0) or rising (1); the best of the bins from a on that starts with such a stretch, and where that ends
    std::array<std::vector<Vec>, 2> one{std::vector<Vec>(n, Vec(n + 1, 0.0)), std::vector<Vec>(n, Vec(n + 1, 0.0))};
    std::array<Vec, 2> rest{Vec(n, NEVER), Vec(n, NEVER)};
    std::array<std::vector<int>, 2> end{std::vector<int>(n, n), std::vector<int>(n, n)};
    for (int up : {0, 1}) for (int a = 0; a < n; ++a) { std::vector<Block> P; for (int b = a; b < n; ++b) one[up][a][b + 1] = one[up][a][b] + push(P, b, up); }
    for (int a = n - 1; a >= 0; --a) {
        rest[0][a] = one[0][a][n];
        for (int up : {0, 1}) for (int b = a + 1; b < n; ++b) if (const double l = one[up][a][b] + rest[1 - up][b] - RARE; l > rest[up][a]) { rest[up][a] = l; end[up][a] = b; }
    }
    auto worth = [&](int v) { return v == n ? one[0][0][n] : rest[1][v] + (v ? one[0][0][v] - RARE : 0.0); };      // v: the first valley; n: none
    double top = NEVER, all = 0;
    for (int v = 0; v <= n; ++v) top = std::max(top, worth(v));
    Vec p(w.size(), 0.0), h(n);
    for (int v = 0; v <= n; ++v) if (const double share = std::exp(worth(v) - top); share > 1e-6) {
        for (int a = 0, up = v == 0; a < n; up = 1 - up) {    // the heights of that histogram
            const int b = a < v ? v : end[up][a];
            std::vector<Block> P;
            for (int j = a; j < b; ++j) push(P, j, up);
            for (const Block& q : P) for (int i = 0; i < q.n; ++i) h[a++] = q.w / q.d;
        }
        const double shelf = v == n ? 0 : v ? std::min(h[v - 1], h[v]) : UNSEEN * h[0];
        double part = 1;                                      // no more of the larger barcodes than of the smaller ones
        for (int j = 0; j < n; ++j) { if (j >= v) part = std::min(part, h[j] > 0 ? shelf / h[j] : 1.0); p[first + j] += share * part; }
        all += share;
    }
    for (int j = first; j < int(w.size()); ++j) p[j] /= all;
    for (int j = 0; j < first; ++j) p[j] = 1;
    return p;
}

// -------------------------------------------------------------------------------------------------------------------------------------------------------------------- calls

// The chance that a barcode is one base over and over: a primer that read its own tail, or cycles without signal. Such barcodes, with any number of errors, against barcodes drawn base by base as the
// library shows them, their share by EM. A lane number ("-1") is no part of a barcode; barcodes with no molecule (active: 0) count for nothing
inline std::vector<float> one_base(const std::vector<std::string>& barcode, const std::vector<uint8_t>* active = nullptr) {
    const int64_t n = int64_t(barcode.size());
    auto bases = [&](int64_t i) -> std::string_view {
        if (active && !(*active)[i]) return {};
        std::string_view s = barcode[i];
        const size_t dash = s.rfind('-');
        if (dash != s.npos && dash > 0 && dash + 1 < s.size() && std::all_of(s.begin() + dash + 1, s.end(), [](char c) { return c >= '0' && c <= '9'; })) s = s.substr(0, dash);
        return s.find_first_not_of("ACGT") == s.npos ? s : std::string_view{};
    };
    auto which = [](char c) { return c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : 3; };
    std::vector<std::array<double, 4>> at;                    // by position, the logarithm of how often each base is seen
    double all = 0;
    for (int64_t i = 0; i < n; ++i) {
        all += !active || (*active)[i];
        const std::string_view s = bases(i);
        for (size_t j = 0; j < s.size(); ++j) { if (j == at.size()) at.push_back({1, 1, 1, 1}); ++at[j][which(s[j])]; }
    }
    for (auto& q : at) { const double t = q[0] + q[1] + q[2] + q[3]; for (double& v : q) v = std::log(v / t); }
    Vec evidence(n, NEVER);
    #pragma omp parallel for num_threads(int(thread_count())) schedule(static)
    for (int64_t i = 0; i < n; ++i) {
        const std::string_view s = bases(i);
        if (s.empty()) continue;
        const double L = double(s.size());
        double drawn = 0, most = NEVER, sum = 0;
        std::array<double, 4> k{}, t{};
        for (size_t j = 0; j < s.size(); ++j) { drawn += at[j][which(s[j])]; ++k[which(s[j])]; }
        for (int b = 0; b < 4; ++b) most = std::max(most, t[b] = std::log(0.25 * L) + log_gamma(L - k[b] + 1) + log_gamma(L + k[b]) - log_gamma(2 * L + 1) - (L - k[b]) * std::log(3.0) - drawn);
        for (double v : t) sum += std::exp(v - most);
        evidence[i] = most + std::log(sum);
    }
    std::vector<float> p(n, 0.0f);
    double share = 0.5;
    for (int it = 0; it < 1000 && all > 0; ++it) {
        int64_t s = 0;
        #pragma omp parallel for num_threads(int(thread_count())) schedule(static) reduction(+ : s)
        for (int64_t i = 0; i < n; ++i) if (evidence[i] > NEVER) { const double q = share >= 1 ? 1 : share <= 0 ? 0 : odds(std::log(share) - std::log1p(-share) + evidence[i]); p[i] = float(q); s += fix<UNIT>(q); }
        const double next = unfix<UNIT>(s) / all;
        if (std::fabs(next - share) <= 1e-6 * std::max(share, 1e-12)) break;
        share = next;
    }
    return p;
}

// Columns of the matrix of certain molecules, three a gene (spliced, unspliced, either); the caller numbers columns with 32 bits
inline int32_t sure_columns(uint32_t genes) {
    const int64_t c = 3 * int64_t(genes);
    if (c > std::numeric_limits<int32_t>::max()) throw std::overflow_error("too many genes for the cell caller: " + std::to_string(genes));
    return int32_t(c);
}

// Molecules S as a mixture of the compositions of some types (on): the share of each, the mixture, and how far S is from it (Kullback-Leibler, a molecule)
struct Blend { Vec share, mix; double far = 0; };
inline Blend blend(const Vec& S, double M, const std::vector<Type>& T, const std::vector<uint8_t>& on, const Vec& library, double all) {
    const int F = int(S.size()), K = int(T.size());
    Vec base = library;
    for (double& v : base) v /= all;
    std::vector<int64_t> ptr(S.size() + 1, 0);                // what types have shown, by feature; the rest of each is its weight of the base
    for (int k = 0; k < K; ++k) if (on[k]) for (int f : T[k].X.feature) ++ptr[f + 1];
    for (int f = 0; f < F; ++f) ptr[f + 1] += ptr[f];
    std::vector<std::pair<int32_t, float>> of(ptr.back());
    Blend R{Vec(K, 0.0), Vec(S.size()), 0};
    Vec rest(K);
    {
        std::vector<int64_t> at(ptr.begin(), ptr.end() - 1);
        const double n = double(std::accumulate(on.begin(), on.end(), int64_t(0)));
        for (int k = 0; k < K; ++k) if (on[k]) { const Profile& p = T[k].p; R.share[k] = 1 / n; rest[k] = p.unseen / (p.M + p.unseen); for (int g = 0; g < T[k].X.F(); ++g) of[at[T[k].X.feature[g]]++] = {k, float(p.S[g] / (p.M + p.unseen))}; }
    }
    std::vector<std::vector<int64_t>> each(thread_count());
    auto over = [&](auto add) {                               // sums over the soup's features of a number for each type, and of one more
        #pragma omp parallel num_threads(int(thread_count()))
        {
            auto& s = each[size_t(omp_get_thread_num())];
            s.assign(size_t(K) + 1, 0);
            #pragma omp for schedule(static)
            for (int f = 0; f < F; ++f) if (S[f] > 0) add(f, s.data());
        }
        std::vector<int64_t> s(size_t(K) + 1, 0);
        for (auto& e : each) { for (size_t k = 0; k < e.size(); ++k) s[k] += e[k]; e.clear(); }
        return s;
    };
    auto mixed = [&]() -> double {
        double b = 0;
        for (int k = 0; k < K; ++k) b += R.share[k] * rest[k];
        #pragma omp parallel for num_threads(int(thread_count())) schedule(static)
        for (int f = 0; f < F; ++f) { double s = b * base[f]; for (int64_t e = ptr[f]; e < ptr[f + 1]; ++e) s += R.share[of[e].first] * of[e].second; R.mix[f] = s; }
        return b;
    };
    for (int it = 0; it < 400; ++it) {
        const double b_tot = mixed();
        const auto s = over([&](int f, int64_t* t) { const double r = S[f] / (M * R.mix[f]); for (int64_t e = ptr[f]; e < ptr[f + 1]; ++e) t[of[e].first] += fix<UNIT>(r * of[e].second); t[K] += fix<UNIT>(r * b_tot * base[f]); });
        double moved = 0;
        for (int k = 0; k < K; ++k) { const double v = R.share[k] * (unfix<UNIT>(s[k]) + (b_tot > 0 ? (rest[k] / b_tot) * unfix<UNIT>(s[K]) : 0.0)); moved += std::fabs(v - R.share[k]); R.share[k] = v; }
        if (moved < 1e-4) break;
    }
    mixed();
    Vec far_term(size_t(F), 0.0);
    double max_far = 0.0;
    #pragma omp parallel for num_threads(int(thread_count())) schedule(static) reduction(max : max_far)
    for (int f = 0; f < F; ++f) if (S[f] > 0) {
        const double p = S[f] / M;
        double chance = 0;
        for (int64_t e = ptr[f]; e < ptr[f + 1]; ++e) { const auto [k, r] = of[e]; const double w = R.share[k] / R.mix[f]; chance += 0.5 * r / (T[k].p.M + T[k].p.unseen) * w * w; }
        const double val = p * (std::log(p / R.mix[f]) - chance);
        far_term[size_t(f)] = val;
        max_far = std::max(max_far, std::fabs(val));
    }
    const double fs = max_far > 1.0 ? 1.0 / max_far : 1.0;
    R.far = std::max(0.0, unfix<UNIT>(over([&](int f, int64_t* t) {         // less what the distance owes to chance, as compositions are known from so many molecules only
        t[K] += fix<UNIT>(far_term[size_t(f)] * fs);
    })[size_t(K)]) / fs);
    return R;
}

struct Threads {
    int before = g_cells_threads;
    explicit Threads(int n) {
        if (n > 0) g_cells_threads = n;
    }
    ~Threads() { g_cells_threads = before; }
};

// The chance that each barcode of X holds a cell; those of one half and more are the calls. names: the barcodes' sequences, if known. error: a type whose usual barcode could be one of the soup's with
// odds no smaller than this holds no cells
inline Calls call_cells(const Counts& X0, const std::vector<std::string>* names, double error, int threads) {
    Calls R;
    if (!(error > 0 && error < 1)) throw std::invalid_argument("error must lie between 0 and 1");
    if (X0.n < 0 || X0.F < 0 || (X0.n > 0 && !X0.ptr)) throw std::invalid_argument("no matrix");
    if (names && int64_t(names->size()) != X0.n) throw std::invalid_argument("one name for every barcode");
    R.p_cell.assign(size_t(X0.n), 0.0f);
    if (X0.n == 0 || X0.F == 0) return R;
    if (X0.ptr[0] < 0) throw std::invalid_argument("a row that starts before the matrix");
    for (int64_t i = 0; i < X0.n; ++i) if (X0.ptr[i + 1] < X0.ptr[i]) throw std::invalid_argument("a row that ends before it starts");
    if (X0.ptr[X0.n] > X0.ptr[0] && (!X0.idx || !X0.val)) throw std::invalid_argument("no columns or values");
    const Threads on(threads);
    const Matrix X(X0);
    const int64_t n = X.n;
    const int F = X.F;

    // Sizes, and the composition of the whole library
    Vec N(n);
    int64_t seen = 0;
    #pragma omp parallel for num_threads(int(thread_count())) schedule(static) reduction(+ : seen)
    for (int64_t i = 0; i < n; ++i) { int64_t s = 0; for (int64_t k = X.ptr[i]; k < X.ptr[i + 1]; ++k) s += fix<COUNT>(X.val[k]); N[i] = unfix<COUNT>(s); seen += s > 0; }
    if (seen == 0) return R;
    if (std::accumulate(N.begin(), N.end(), 0.0) > 0x1p44) throw std::invalid_argument("more molecules than whole numbers can sum");
    const std::vector<int64_t> all = pooled(X, n, F, [](int64_t) { return true; });
    Vec base(F);                                              // and one half of a molecule more for every feature it holds
    double all_base = 0;
    { int64_t s = 0; for (int f = 0; f < F; ++f) if (all[f] > 0) { const int64_t v = all[f] + fix<COUNT>(0.5); base[f] = unfix<COUNT>(v); s += v; } all_base = unfix<COUNT>(s); }
    const double top = *std::max_element(N.begin(), N.end()), need = std::log(double(std::max<int64_t>(seen, 2))) + RARE;       // what no pair of so many barcodes shows by chance
    auto key = [&](int64_t i) { uint64_t h = 0; for (int64_t k = X.ptr[i]; k < X.ptr[i + 1]; ++k) h += scramble(uint64_t(all[X.idx[k]]) * 0x9e3779b97f4a7c15ULL ^ std::bit_cast<uint32_t>(X.val[k])); return scramble(h); };
    std::vector<int32_t> order(size_t(F), 0);                  // features by their numbers of molecules: the common ones, which most of the matrix is of, side by side in memory
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](int32_t a, int32_t b) { return all[a] > all[b]; });
    auto gather = [&](const std::vector<int64_t>& rows) {
        Rows G = pick(X, rows, F, order);
        G.row = rows;
        for (int64_t i : rows) { G.N.push_back(N[i]); G.key.push_back(key(i)); }
        #pragma omp parallel num_threads(int(thread_count()))                                  // what a barcode holds by number of molecules: many times the same steps in a row, which processors foresee
        {
            std::vector<std::pair<float, int32_t>> e;
            #pragma omp for schedule(dynamic, 256)
            for (int64_t i = 0; i < G.size(); ++i) {
                e.clear();
                for (int64_t k = G.ptr[i]; k < G.ptr[i + 1]; ++k) e.push_back({G.val[k], G.idx[k]});
                std::sort(e.begin(), e.end());
                for (size_t a = 0; a < e.size(); ++a) { G.val[G.ptr[i] + int64_t(a)] = e[a].first; G.idx[G.ptr[i] + int64_t(a)] = e[a].second; }
            }
        }
        return G;
    };

    // The soup's size, from the humps of the histogram and the types of RNA among a few hundred barcodes of every size
    std::vector<Hump> H = humps(N, top), hidden;
    double soup = 0;
    {
        std::vector<std::vector<std::pair<uint64_t, int64_t>>> by(size_t(2 * std::log2(top + 1)) + 2);
        for (int64_t i = 0; i < n; ++i) if (N[i] >= need) by[size_t(2 * std::log2(N[i]))].push_back({key(i), i});
        std::vector<int64_t> some;
        Vec stands(n, 0.0);                                   // for how many barcodes one of those taken stands
        for (size_t bi = 0; bi < by.size(); ++bi) {
            auto& b = by[bi];
            const size_t take = std::min<size_t>(b.size(), std::clamp<size_t>(size_t(4e5 / std::exp2(0.5 * double(bi))), 200, 8000));
            std::partial_sort(b.begin(), b.begin() + take, b.end());
            for (size_t a = 0; a < take; ++a) { some.push_back(b[a].second); stands[b[a].second] = double(b.size()) / double(take); }
        }
        std::sort(some.begin(), some.end());
        if (!some.empty()) {
            const Vec none(F, 0.0);
            const Type whole = type_of(gather(some), 0, none, base, all_base);
            std::vector<Type> T = types(whole, none, base, RARE, need);
            std::erase_if(T, [](const Type& t) { return t.X.size() < 5; });
            auto beyond = [](const Type& t, int64_t i, const Type& all) {       // the evidence of barcode i of type t for that type and against all the barcodes it is one of
                return weigh<false>(t.X, i, t.p, t.W, true)[0] - weigh<false>(all.X, std::lower_bound(all.X.row.begin(), all.X.row.end(), t.X.row[i]) - all.X.row.begin(), all.p, all.W, true)[0];
            };
            Vec usual;
            for (const Type& t : T) {
                std::vector<std::pair<double, double>> v;     // a barcode counts if its RNA is its type's: droplets of soup too small to tell go with any type
                for (int64_t i = 0; i < t.X.size(); ++i) v.push_back({t.X.N[i], t.X.N[i] * stands[t.X.row[i]] * odds(beyond(t, i, whole) - RARE)});
                usual.push_back(reached(v));
            }
            // How a hump of these barcodes lies among the types (but one, if it is that type's), and how far its molecules s are from any mixture of those above it
            auto place = [&](Hump& h, const Vec& s, double M, int64_t self) {
                std::vector<uint8_t> above(T.size());
                for (size_t k = 0; k < T.size(); ++k) if (int64_t(k) != self) { above[k] = usual[k] >= 2 * h.size; h.above += above[k]; h.beside += !above[k] && usual[k] >= h.size / 2; }
                if (h.above) h.far = blend(s, M, T, above, base, all_base).far;
            };
            for (Hump& h : H) {
                auto within = [&](double N) { return N >= h.size / 1.5 && N <= h.size * 1.5; };
                const std::vector<int64_t> sum = pooled(X, n, F, [&](int64_t i) { return within(N[i]); });
                Vec s(F);
                for (int f = 0; f < F; ++f) s[f] = unfix<COUNT>(sum[f]);
                place(h, s, unfix<COUNT>(std::accumulate(sum.begin(), sum.end(), int64_t(0))), -1);
                std::vector<std::pair<uint64_t, int64_t>> near;
                for (int64_t i = 0; i < n; ++i) if (within(N[i]) && N[i] > 1) near.push_back({key(i), i});
                const size_t take = std::min<size_t>(near.size(), size_t(std::min(2e4, 2e7 / h.size)) + 1);                      // so many show it, or fewer that hold many molecules
                std::partial_sort(near.begin(), near.begin() + take, near.end());
                std::vector<int64_t> here;
                for (size_t a = 0; a < take; ++a) here.push_back(near[a].second);
                std::sort(here.begin(), here.end());
                h.apart = apart(gather(here), F, base, all_base);
            }
            for (size_t k = 0; k < T.size(); ++k) {           // empty droplets of many sizes make no hump of the whole, but one of the types is theirs
                std::vector<std::pair<double, double>> v;
                for (int64_t i = 0; i < T[k].X.size(); ++i) v.push_back({T[k].X.N[i], stands[T[k].X.row[i]]});
                Hump h{reached(v), 0};
                for (const auto& e : v) if (e.first >= h.size / 1.5 && e.first <= h.size * 1.5) h.n += e.second;
                if (h.n < 25) continue;
                Vec s(F);
                for (int f = 0; f < T[k].X.F(); ++f) s[T[k].X.feature[f]] = T[k].p.S[f];
                place(h, s, T[k].p.M, int64_t(k));
                ++h.beside;
                hidden.push_back(h);
            }
        }
        Vec sizes;
        for (double x : N) if (x >= 3) sizes.push_back(x);
        std::sort(sizes.begin(), sizes.end());
        soup = std::round(soup_size(H, hidden, sizes));
    }
    R.soup = soup;

    // The soup's composition: that of the empty droplets, or where none are seen that of the barcodes too small to be told, or else of the whole library; `like` a composition for as many molecules as
    // make what they hold likeliest
    const bool small = std::any_of(N.begin(), N.end(), [&](double x) { return x > 0 && x < need; });
    auto empty = [&](double N) { return soup > 0 ? N >= 0.5 * soup && N <= 2 * soup : N > 0 && (N < need || !small); };
    Profile S;
    S.learn(pooled(X, n, F, [&](int64_t i) { return empty(N[i]); }), 0, 0, base);
    Vec q(F), like(F);
    auto learn_soup = [&] {
        for (int it = 0; it < 30; ++it) {
            Step s;
            #pragma omp parallel for num_threads(int(thread_count())) schedule(static) reduction(+ : s)
            for (int f = 0; f < F; ++f) if (S.S[f] > 0) { const Rise d = rise<true>(S.S[f], S.unseen * like[f]); s.g += fix<COUNT>(d.slope); s.h += fix<COUNT>(d.bend); }
            const Rise d = rise<true>(S.M, S.unseen);
            if (Step::move(S.unseen, s.g - fix<COUNT>(d.slope), s.h - fix<COUNT>(d.bend), 1e12) < 0.05) break;
        }
        for (int f = 0; f < F; ++f) q[f] = S.share(S.S[f], like[f]);
    };
    for (int f = 0; f < F; ++f) like[f] = base[f] / all_base;
    learn_soup();

    // Types of RNA among the barcodes that hold as much besides the soup as of it
    std::vector<int64_t> large;
    for (int64_t i = 0; i < n; ++i) if (N[i] >= std::max(2 * soup, need)) large.push_back(i);
    if (large.empty()) return R;
    std::vector<Type> T = types(type_of(gather(large), soup, q, base, all_base), q, base, RARE, need);
    const int K = R.types = int(T.size());

    // The soup is what cells left: it is like a mixture of the types
    const Blend B = blend(S.S, S.M, T, std::vector<uint8_t>(size_t(K), 1), base, all_base);
    like = B.mix;
    learn_soup();
    for (Type& t : T) {
        for (int f = 0; f < t.X.F(); ++f) t.W.q[f] = q[t.X.feature[f]];
        t.p.learn(pooled(t.X, t.X.size(), t.X.F(), [](int64_t) { return true; }), double(t.X.size()), soup, t.W.q);
    }
    // Log-likelihood of barcode i of type k as one of the type and as a droplet of soup, both by compositions learned without it, and two derivatives of the latter in the logarithm of alpha, how alike
    // droplets of soup are
    auto weigh_both = [&](int k, int64_t i, double alpha) {
        const Rows& Y = T[k].X;
        const World& W = T[k].W;
        const Profile& p = T[k].p;
        const double N = Y.N[i], s = std::min(1.0, soup / N), rest = N * (1 - s), others = 1 / (W.all - N);
        int64_t own = 0, l = 0, g = 0, h = 0;
        for (int64_t e = Y.ptr[i]; e < Y.ptr[i + 1]; ++e) {
            const int f = Y.idx[e], F0 = Y.feature[f];
            const double x = Y.val[e], c = p.without(p.S[f], (W.base[f] - x) * others, x - s * N * W.q[f], rest), left = B.share[k] * c;
            const double m = std::max(left, like[F0] - B.share[k] * p.share(p.S[f], W.base[f] / W.all) + left), d = empty(N) ? S.without(S.S[F0], m, x, N) : S.share(S.S[F0], m);
            const Rise a = rise<true>(x, alpha * d);
            own += fix<LIKE>(rise<false>(x, p.alpha * (s * d + (1 - s) * c)).value); l += fix<LIKE>(a.value); g += fix<LIKE>(a.slope); h += fix<LIKE>(a.bend);
        }
        const Rise a = rise<true>(N, alpha);
        return std::array<double, 4>{unfix<LIKE>(own) - rise<false>(N, p.alpha).value, unfix<LIKE>(l) - a.value, unfix<LIKE>(g) - a.slope, unfix<LIKE>(h) - a.bend};
    };

    // Every barcode with its type, and the chance that it holds more than soup: droplets of soup alone get rarer with size
    struct One { int64_t row; int type; double N, evidence, more; };
    std::vector<One> L;
    std::vector<size_t> start(size_t(K) + 1, 0);              // the barcodes of type k are L[start[k]] to L[start[k + 1]]
    for (int k = 0; k < K; ++k) {
        const Rows& Y = T[k].X;
        L.resize(start[k + 1] = start[k] + size_t(Y.size()));
        double alpha = 1e4;                                   // how alike droplets of soup are is not known at every size: as these barcodes are likeliest to be soup, but no less than 1000 or the type
        const double least = std::min(1e3, T[k].p.alpha);
        for (int it = 0; it < 20; ++it) {
            int64_t g = 0, h = 0;
            #pragma omp parallel for num_threads(int(thread_count())) schedule(dynamic, 64) reduction(+ : g, h)
            for (int64_t i = 0; i < Y.size(); ++i) {
                const auto l = weigh_both(k, i, alpha);
                L[start[k] + i] = {Y.row[i], k, Y.N[i], l[0] - l[1], soup > 0 ? odds(l[0] - l[1] + std::log(std::max(1.0, Y.N[i] / soup - 1))) : 1.0};
                g += fix<COUNT>(l[2]); h += fix<COUNT>(l[3]);
            }
            const double was = alpha;
            Step::move(alpha, g, h, ALIKE);
            alpha = std::max(alpha, least);
            if (std::fabs(std::log(alpha / was)) < 0.02) break;
        }
    }

    // A type is told from the soup by the evidence of its usual barcode; a type of small ones, so far as all of them together leave no doubt, by what one of EVEN molecules would show. Where no soup is
    // seen, a type like the smallest barcodes, or like the whole library, may be all there is: cells if they differ from one another beyond one composition, which is learned from half of them and tried on the
    // other. Neither their size nor their number tells, as such a matrix may have been filtered
    auto usual = [&](int k, auto value) { std::vector<std::pair<double, double>> v; for (size_t a = start[k]; a < start[k + 1]; ++a) v.push_back({value(L[a]), L[a].N}); return reached(v); };
    double alone = 0;
    if (soup == 0 && large.size() >= 8) {
        alone = odds(cv_structure(gather(large), F, base, all_base) - need);
    }
    Vec told(K);
    for (int k = 0; k < K; ++k) {
        int64_t sum = 0;
        for (size_t a = start[k]; a < start[k + 1]; ++a) sum += fix<COUNT>(L[a].evidence);
        const double times = std::max(1.0, EVEN / usual(k, [](const One& o) { return o.N; }));
        told[k] = usual(k, [](const One& o) { return o.evidence; }) * (1 + (times - 1) * odds(unfix<COUNT>(sum) - need));
    }
    auto not_soup = [&](double evidence) { const double p = odds(evidence); return p + (1 - p) * alone; };

    // The sizes of every type
    const Bins G(std::max(1.0, top - soup));
    const int first = std::min(G.count() - 1, int(std::lower_bound(G.from.begin(), G.from.end(), std::max(soup, need - soup)) - G.from.begin()));      // the first bin that is whole
    std::vector<std::vector<int64_t>> count(K, std::vector<int64_t>(G.width.size(), 0));
    #pragma omp parallel for num_threads(int(thread_count())) schedule(dynamic, 1)
    for (int k = 0; k < K; ++k) for (size_t a = start[k]; a < start[k + 1]; ++a) count[k][G.of(L[a].N - soup)] += fix<UNIT>(L[a].more);
    Vec any(G.width.size(), 0.0);                             // of all types that are not the soup: a few barcodes show little of where sizes are rare, so to those of each type LENT of these are added
    double shown = 0;                                         // barcodes of such types
    for (int k = 0; k < K; ++k) for (size_t b = 0; b < any.size(); ++b) { const double v = not_soup(told[k] - RARE) * unfix<UNIT>(count[k][b]); any[b] += v; shown += v; }
    for (double& v : any) v *= shown > 0 ? LENT / shown : 0;
    std::vector<Vec> low(K);                                  // by type and size, the part that may be debris
    #pragma omp parallel for num_threads(int(thread_count())) schedule(dynamic, 1)
    for (int k = 0; k < K; ++k) {
        Vec w = any;
        for (size_t b = 0; b < w.size(); ++b) w[b] += unfix<UNIT>(count[k][b]);
        low[k] = debris(w, G.width, first);
    }

    // Debris or a cell: by size alone the odds are even at 1000 molecules, or at fewer in a library of few molecules: where the barcode that holds the usual molecule has less than 3000 (LENT usual cells are
    // added to what is seen), and an empty droplet less than is usual; twice `need` more, as barcodes of so few tell little. The odds go with the fifth power of size, but are no better than one to twenty
    // either way. They stand for the barcodes that may be debris; of the others, all are cells
    std::vector<std::pair<double, double>> held;
    for (const One& o : L) held.push_back({o.N - soup, (o.N - soup) * o.more * not_soup(told[o.type] - RARE)});
    const double one = std::exp((shown * std::log(std::max(1.0, reached(held))) + LENT * std::log(CELL.median)) / (shown + LENT));
    const double depth = std::hypot(one / (3 * EVEN), soup / EMPTY.median), even = 2 * need + EVEN / std::hypot(1.0, 1 / depth);
    auto cell = [&](const One& o) {
        const double more = std::max(1.0, o.N - soup), p = FEW + (1 - 2 * FEW) * odds(SLOPE * std::log(more / even));
        return o.more * p / (p + (1 - p) * low[o.type][G.of(more)]);
    };

    // The type that most cells are of may be too much like the soup for one barcode to tell them apart. But the soup also holds RNA of the cells found so far, and a type that holds less of it than the
    // soup does is not the soup: its barcodes are cells if they are much larger than droplets of soup, which get rarer with the square of their size
    Vec holds(K);
    for (int k = 0; k < K; ++k) holds[k] = not_soup(told[k] + std::log(error));
    if (soup > 0) {
        std::vector<uint8_t> found(size_t(n), 0), has(size_t(K), 0);
        for (const One& o : L) if (cell(o) * not_soup(told[o.type] - RARE) >= 0.5) found[size_t(o.row)] = has[size_t(o.type)] = 1;
        const std::vector<int64_t> cells = pooled(X, n, F, [&](int64_t i) { return found[size_t(i)]; });
        const double M = unfix<COUNT>(std::accumulate(cells.begin(), cells.end(), int64_t(0)));
        #pragma omp parallel for num_threads(int(thread_count())) schedule(dynamic, 1)
        for (int k = 0; k < K; ++k) if (M > 0 && !has[size_t(k)]) {
            const Rows& Y = T[k].X;
            const std::vector<int64_t> all = pooled(Y, Y.size(), Y.F(), [](int64_t) { return true; });
            const double own = unfix<COUNT>(std::accumulate(all.begin(), all.end(), int64_t(0))), m = usual(k, [](const One& o) { return o.N; });
            // The soup and the type as two samples of one composition: how much more a molecule of the soup tells of the cells found. By chance it varies as molecules do, and in the type as barcodes do
            Vec type(F), tells(F), of(size_t(Y.size()));
            for (int f = 0; f < Y.F(); ++f) type[Y.feature[f]] = unfix<COUNT>(all[f]);
            double max_t = 0;
            for (int f = 0; f < F; ++f) if (S.S[f] + type[f] > 0) {
                const double both = (S.S[f] + type[f]) / (S.M + own);
                max_t = std::max(max_t, tells[f] = unfix<COUNT>(cells[f]) / M / both);
            }
            int64_t soups = 0, types = 0, square = 0;
            if (max_t > 0) for (int f = 0; f < F; ++f) if (S.S[f] + type[f] > 0) {
                const double both = (S.S[f] + type[f]) / (S.M + own), ts = tells[f] / max_t;
                soups += fix<UNIT>(ts * S.S[f] / S.M); types += fix<UNIT>(ts * type[f] / own); square += fix<UNIT>(both * ts * ts);
            }
            const double usually_s = unfix<UNIT>(types), usually = usually_s * max_t;
            const double chance = std::max(1e-9, unfix<UNIT>(square) * max_t * max_t - 1), more = unfix<UNIT>(soups) * max_t - usually;
            for (int64_t i = 0; i < Y.size(); ++i) {
                if (max_t > 0) {
                    int64_t s = 0;
                    for (int64_t e = Y.ptr[i]; e < Y.ptr[i + 1]; ++e) s += fix<LIKE>(Y.val[e] * (tells[Y.feature[Y.idx[e]]] / max_t - usually_s));
                    of[i] = unfix<LIKE>(s) * max_t / own;
                } else of[i] = 0;
            }
            const double varies = chance / S.M + std::max(chance / own, length(of) * length(of));
            if (more > 0) holds[k] = std::max(holds[k], odds(std::min(2 * std::log(m / soup), 0.5 * more * more / varies) + std::log(error)));
        }
    }

    const std::vector<float> none = names ? [&] { std::vector<uint8_t> a(N.size()); for (size_t i = 0; i < a.size(); ++i) a[i] = N[i] > 0; return one_base(*names, &a); }() : std::vector<float>();
    #pragma omp parallel for num_threads(int(thread_count())) schedule(static)
    for (size_t a = 0; a < L.size(); ++a) R.p_cell[size_t(L[a].row)] = float(cell(L[a]) * holds[size_t(L[a].type)] * (names ? 1.0 - none[size_t(L[a].row)] : 1.0));
    for (float p : R.p_cell) R.called += p >= 0.5f;
    return R;
}

}  // namespace vernier::cells
