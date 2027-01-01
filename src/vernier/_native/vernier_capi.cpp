#include "vernier_core.hpp"
#include "vernier_gz.hpp"
#include "vernier_pilot.hpp"
#include "vernier_quant.hpp"
#include "vernier_sam.hpp"
#include "vernier_sra.hpp"
#include "vernier_shard.hpp"
#include "vernier_source.hpp"
#include "vernier_replay.hpp"
#include <tuple>
#include <numeric>
#include <atomic>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <queue>
#include <sys/stat.h>
#include <thread>
#include <zlib.h>
#if defined(__GLIBC__)
#include <malloc.h>
#endif

static bool is_non_seekable_path(const std::string& path) {
    if (path == "-") return true;
    struct stat st{};
    if (::stat(path.c_str(), &st) != 0) return false; // let fopen report ENOENT
    return !S_ISREG(st.st_mode);
}

using namespace vernier;

static std::string json_escape(const std::string& s) {
    static constexpr char HEX[] = "0123456789abcdef";
    std::string o; o.reserve(s.size() + 8);
    for (char c : s) {
        unsigned char uc = static_cast<unsigned char>(c);
        if (uc == '"' || uc == '\\') { o.push_back('\\'); o.push_back(c); }
        else if (uc == '\b') o += "\\b";
        else if (uc == '\f') o += "\\f";
        else if (uc == '\n') o += "\\n";
        else if (uc == '\r') o += "\\r";
        else if (uc == '\t') o += "\\t";
        else if (uc < 0x20) {
            o += "\\u00";
            o.push_back(HEX[(uc >> 4) & 0xF]);
            o.push_back(HEX[uc & 0xF]);
        } else {
            o.push_back(c);
        }
    }
    return o;
}

// Canonical read alphabet: uppercase, RNA 'U' spelled 'T'. IUPAC codes, '.' and '-' pass through.
static inline char canon_read_base(char c) {
    unsigned char uc = static_cast<unsigned char>(c);
    if (uc >= 'a' && uc <= 'z') uc = static_cast<unsigned char>(uc - ('a' - 'A'));
    return (uc == 'U') ? 'T' : static_cast<char>(uc);
}

// Strict FASTQ reader:
// - Uses direct FILE* fread for plain FASTQ.
// - Uses explicit zlib inflateInit2(16 + MAX_WBITS) for gzip so truncated/corrupt gzip members
//   (missing CRC32/ISIZE trailer) ALWAYS raise std::runtime_error instead of silent EOF!
// - Raises std::runtime_error on truncated/partial 4-line FASTQ records!
struct GzFastqReader {
    FILE* fp = nullptr;
    bool owns_fp = true;
    bool is_gz = false;
    z_stream zs{};
    bool zs_inited = false;
    bool gz_stream_ended = false;
    std::vector<unsigned char> in_buf;
    std::vector<char> buf;
    std::unique_ptr<ParallelGzip> par;                  // set when several threads decompress the file
    const char* text = nullptr;                         // the stretch being parsed: buf, or one owned by par
    size_t pos = 0, len = 0;

    // workers > 0: decompress a regular gzip file with that many threads, ahead of the parser.
    explicit GzFastqReader(const std::string& path, int workers = 0) : in_buf(1 << 19), buf(1 << 21), text(buf.data()) {
        if (path == "-") {
            fp = stdin;
            owns_fp = false;
        } else {
            fp = std::fopen(path.c_str(), "rb");
            if (!fp) throw std::runtime_error("Cannot open FASTQ: " + path);
        }
        // Peek 2 magic bytes WITHOUT rewind() so FIFOs, pipes, and stdin stream cleanly!
        unsigned char magic[2] = {0, 0};
        size_t nr = std::fread(magic, 1, 2, fp);
        struct stat sb{};
        if (nr == 2 && magic[0] == 0x1f && magic[1] == 0x8b && workers > 0 && owns_fp && fstat(fileno(fp), &sb) == 0 && S_ISREG(sb.st_mode)) {
            is_gz = true;
            par = std::make_unique<ParallelGzip>(path, workers);
        } else if (nr == 2 && magic[0] == 0x1f && magic[1] == 0x8b) {
            is_gz = true;
            std::memset(&zs, 0, sizeof(zs));
            if (inflateInit2(&zs, 16 + MAX_WBITS) != Z_OK) {
                if (owns_fp) std::fclose(fp);
                fp = nullptr;
                throw std::runtime_error("Failed to initialize zlib inflate for: " + path);
            }
            zs_inited = true;
            in_buf[0] = magic[0];
            in_buf[1] = magic[1];
            zs.next_in = in_buf.data();
            zs.avail_in = 2;
        } else if (nr > 0) {
            std::memcpy(buf.data(), magic, nr);
            pos = 0;
            len = nr;
        }
    }
    ~GzFastqReader() {
        if (zs_inited) inflateEnd(&zs);
        if (fp && owns_fp) std::fclose(fp);
    }

    size_t fill_buf() {
        if (!is_gz) {
            size_t carry = (pos < len) ? (len - pos) : 0;
            if (carry > 0 && pos > 0) std::memmove(buf.data(), buf.data() + pos, carry);
            pos = 0;
            len = 0;
            size_t r = std::fread(buf.data() + carry, 1, buf.size() - carry, fp);
            if (std::ferror(fp)) throw std::runtime_error("I/O error reading plain FASTQ");
            return carry + r;
        }
        if (gz_stream_ended) return 0;
        if (par) {
            const ParallelGzip::Text t = par->next();
            text = t.p;
            gz_stream_ended = (t.n == 0);
            return t.n;
        }
        zs.next_out = reinterpret_cast<Bytef*>(buf.data());
        zs.avail_out = static_cast<uInt>(buf.size());
        while (zs.avail_out == static_cast<uInt>(buf.size())) {
            if (zs.avail_in == 0) {
                size_t nr = std::fread(in_buf.data(), 1, in_buf.size(), fp);
                if (std::ferror(fp)) throw std::runtime_error("I/O error reading gzip FASTQ");
                if (nr == 0) {
                    throw std::runtime_error("Truncated gzip FASTQ stream (unexpected EOF before gzip trailer)");
                }
                zs.next_in = in_buf.data();
                zs.avail_in = static_cast<uInt>(nr);
            }
            int ret = inflate(&zs, Z_NO_FLUSH);
            if (ret == Z_STREAM_END) {
                if (zs.avail_in > 0) {
                    if (inflateReset(&zs) != Z_OK) throw std::runtime_error("Failed inflateReset on multi-member gzip");
                } else {
                    size_t nr = std::fread(in_buf.data(), 1, in_buf.size(), fp);
                    if (std::ferror(fp)) throw std::runtime_error("I/O error reading gzip FASTQ");
                    if (nr == 0) {
                        gz_stream_ended = true;
                        break;
                    }
                    zs.next_in = in_buf.data();
                    zs.avail_in = static_cast<uInt>(nr);
                    if (inflateReset(&zs) != Z_OK) throw std::runtime_error("Failed inflateReset on multi-member gzip");
                }
            } else if (ret != Z_OK) {
                throw std::runtime_error("Corrupt or truncated gzip FASTQ stream (zlib inflate error)");
            }
        }
        return buf.size() - zs.avail_out;
    }

    bool getline(std::string& out) {
        out.clear();
        while (true) {
            if (pos >= len) {
                size_t r = fill_buf();
                if (r == 0) return !out.empty();
                pos = 0; len = r;
            }
            const char* p = text + pos;
            const char* nl = static_cast<const char*>(std::memchr(p, '\n', len - pos));
            if (nl) {
                size_t chunk = static_cast<size_t>(nl - p);
                out.append(p, chunk);
                if (!out.empty() && out.back() == '\r') out.pop_back();
                pos = static_cast<size_t>(nl - text) + 1;
                return true;
            }
            out.append(p, len - pos);
            pos = len;
        }
    }

    bool skip_line() {
        bool saw_any = false;
        while (true) {
            if (pos >= len) {
                size_t r = fill_buf();
                if (r == 0) return saw_any;
                pos = 0; len = r;
            }
            saw_any = true;
            const char* p = text + pos;
            const char* nl = static_cast<const char*>(std::memchr(p, '\n', len - pos));
            if (nl) {
                pos = static_cast<size_t>(nl - text) + 1;
                return true;
            }
            pos = len;
        }
    }

    bool next_read_fast(bool need_id, bool need_qual, std::string& id, std::string& seq, std::string& qual) {
        if (need_id) {
            if (!getline(id)) return false;
            size_t start = (!id.empty() && id[0] == '@') ? 1 : 0;
            size_t sp = id.find_first_of(" \t", start);
            size_t end = (sp == std::string::npos) ? id.size() : sp;
            if (start > 0) {
                std::memmove(id.data(), id.data() + start, end - start);
                id.resize(end - start);
            } else if (end < id.size()) {
                id.resize(end);
            }
        } else {
            if (!skip_line()) return false;
        }
        if (!getline(seq) || !skip_line()) {
            throw std::runtime_error("Truncated FASTQ record (incomplete 4-line entry)");
        }
        // Canonicalize sequence letters (matching chemistry.py _canon_seq); never modify qual.
        for (char& c : seq) c = canon_read_base(c);
        if (need_qual) {
            if (!getline(qual)) throw std::runtime_error("Truncated FASTQ record (incomplete 4-line entry)");
        } else {
            if (!skip_line()) throw std::runtime_error("Truncated FASTQ record (incomplete 4-line entry)");
        }
        return true;
    }

    bool next_read(std::string& id, std::string& seq, std::string& qual) {
        return next_read_fast(true, true, id, seq, qual);
    }

    // Strict 4-line FASTQ validation used by vernier_probe_fastqs (validates '@' header,
    // printable ASCII nucleotide sequence, '+' separator, and printable Phred quality of equal length).
    bool next_read_strict(std::string& id, std::string& seq, std::string& qual) {
        if (!getline(id)) return false;
        if (id.empty() || id[0] != '@') {
            throw std::runtime_error("Malformed FASTQ header (expected '@' prefix)");
        }
        for (char c : id) {
            unsigned char uc = static_cast<unsigned char>(c);
            if ((uc < 0x20 && uc != '\t') || uc >= 0x7F) {
                throw std::runtime_error("Malformed FASTQ header (non-ASCII or control byte)");
            }
        }
        if (!getline(seq)) {
            throw std::runtime_error("Truncated FASTQ record (missing sequence line)");
        }
        if (seq.empty()) {
            throw std::runtime_error("Malformed FASTQ record (empty sequence line)");
        }
        for (char& c : seq) {
            c = canon_read_base(c);
            const unsigned char uc = static_cast<unsigned char>(c);
            if (!((uc >= 'A' && uc <= 'Z') || uc == '.' || uc == '-')) {
                throw std::runtime_error("Malformed FASTQ sequence (non-nucleotide or binary byte)");
            }
        }
        std::string plus;
        if (!getline(plus)) {
            throw std::runtime_error("Truncated FASTQ record (missing '+' separator line)");
        }
        if (plus.empty() || plus[0] != '+') {
            throw std::runtime_error("Malformed FASTQ separator (expected '+' prefix)");
        }
        for (char c : plus) {
            unsigned char uc = static_cast<unsigned char>(c);
            if ((uc < 0x20 && uc != '\t') || uc >= 0x7F) {
                throw std::runtime_error("Malformed FASTQ separator (non-ASCII or control byte)");
            }
        }
        if (!getline(qual)) {
            throw std::runtime_error("Truncated FASTQ record (missing quality line)");
        }
        if (qual.size() != seq.size()) {
            throw std::runtime_error("Malformed FASTQ record (quality length != sequence length)");
        }
        for (char c : qual) {
            unsigned char uc = static_cast<unsigned char>(c);
            if (uc < 0x21 || uc > 0x7E) {
                throw std::runtime_error("Malformed FASTQ quality (non-printable Phred byte)");
            }
        }
        return true;
    }

    // Verify whether the reader is cleanly at EOF (or has buffered unread bytes).
    // For gzip streams whose decompressed buffer is exhausted right at an early-stop boundary,
    // triggers one fill_buf() so a truncated gzip trailer at read N is detected immediately.
    bool check_eof_at_limit(bool allow_blocking_peek) {
        if (pos < len) return false;
        if (is_gz) {
            if (gz_stream_ended) return true;
            if (!allow_blocking_peek) return false;
            size_t r = fill_buf();
            if (r == 0) return true;
            pos = 0; len = r;
            return false;
        }
        if (!allow_blocking_peek) return std::feof(fp) != 0;
        size_t r = fill_buf();
        if (r == 0) return true;
        pos = 0; len = r;
        return false;
    }
};

static inline uint64_t fnv1a_hash(const std::string& s) {
    uint64_t h = 0xcbf29ce484222325ULL;
    for (char c : s) { h ^= uint8_t(c); h *= 0x100000001b3ULL; }
    return h;
}

// Kraft-valid universal sequential Bayesian mixture null Q_mix over aligned query bases:
//   Q_mix = (1/5) * (Q_0 + Q_KT1 + Q_KT2 + Q_KT3 + Q_per)
// where Q_0 is the genome 0-order background (bg_freq[4]), Q_KT1..3 are Krichevsky-Trofimov (alpha=0.5)
// sequential Markov predictors, and Q_per is a uniform tandem-repeat prior over periods p=1..12
// with an exact Beta(0.5, 0.5)-Binomial substitution error marginal (zero heap allocations).
// Returns the additive log-odds adjustment min(0, L_mix - n_acgt * (-log2(q_match))) in bits.
static inline std::string rc_dna_canon(const std::string& s) {
    std::string rc(s.size(), 'N');
    for (size_t i = 0; i < s.size(); ++i) {
        char c = s[s.size() - 1 - i];
        switch (c) {
            case 'A': case 'a': rc[i] = 'T'; break;
            case 'C': case 'c': rc[i] = 'G'; break;
            case 'G': case 'g': rc[i] = 'C'; break;
            case 'T': case 't': case 'U': case 'u': rc[i] = 'A'; break;
            default: rc[i] = 'N'; break;
        }
    }
    return rc;
}

#if defined(__GNUC__) && !defined(__clang__)
__attribute__((optimize("fp-contract=off")))
#endif
static inline double mdl_null_adjustment_bits_one(
    const std::string& seq,
    const AlignmentResult& r,
    const double bg_freq[4],
    size_t& n_acgt_out
) {
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
    n_acgt_out = 0;
    const size_t L = seq.size();
    if (L == 0) return 0.0;

    // Extract aligned query interval [qs, qe) in original seq coordinates (excluding terminal soft-clips)
    size_t lead_s = static_cast<size_t>(r.lead_soft_clip);
    size_t trail_s = static_cast<size_t>(r.trail_soft_clip);
    size_t qs = r.is_rc ? trail_s : lead_s;
    size_t qe = (L > (r.is_rc ? lead_s : trail_s)) ? (L - (r.is_rc ? lead_s : trail_s)) : 0;
    if (qe <= qs) { qs = 0; qe = L; }

    // Precomputed log2 lookup for fast KT sequential coding (zero-overhead exact fallback for >= 4096)
    static const std::array<double, 4096> log2_i = []() {
        std::array<double, 4096> a{};
        for (size_t i = 1; i < 4096; ++i) a[i] = std::log2(double(i));
        return a;
    }();
    static const std::array<double, 4096> log2_h = []() {
        std::array<double, 4096> a{};
        for (size_t i = 0; i < 4096; ++i) a[i] = std::log2(double(i) + 0.5);
        return a;
    }();
    auto fast_log2_ratio_kt = [&](uint32_t c, uint32_t t) -> double {
        double num = (c < 4096) ? log2_h[c] : std::log2(double(c) + 0.5);
        uint32_t td = t + 2;
        double den = (td < 4096) ? log2_i[td] : std::log2(double(td));
        return den - num;
    };

    double neg_log2_bg[4];
    for (int b = 0; b < 4; ++b) neg_log2_bg[b] = -std::log2(std::max(1e-6, bg_freq[b]));
    double q_match = std::clamp(bg_freq[0]*bg_freq[0] + bg_freq[1]*bg_freq[1] + bg_freq[2]*bg_freq[2] + bg_freq[3]*bg_freq[3], 0.20, 0.60);
    double bits_per_match = -std::log2(q_match);

    uint32_t c1[4][4]{}, t1[4]{};
    uint32_t c2[16][4]{}, t2[16]{};
    uint32_t c3[64][4]{}, t3[64]{};
    uint32_t per_cnt[13][12][4]{};
    uint32_t per_rem[13]{};
    uint32_t ctx1 = 0, ctx2 = 0, ctx3 = 0;
    size_t n = 0;
    double L0 = 0.0, L1 = 0.0, L2 = 0.0, L3 = 0.0;

    auto step_base = [&](uint8_t b) {
        L0 += neg_log2_bg[b];
        L1 += (n >= 1) ? fast_log2_ratio_kt(c1[ctx1][b], t1[ctx1]) : 2.0;
        L2 += (n >= 2) ? fast_log2_ratio_kt(c2[ctx2][b], t2[ctx2]) : 2.0;
        L3 += (n >= 3) ? fast_log2_ratio_kt(c3[ctx3][b], t3[ctx3]) : 2.0;
        if (n >= 1) { c1[ctx1][b]++; t1[ctx1]++; }
        if (n >= 2) { c2[ctx2][b]++; t2[ctx2]++; }
        if (n >= 3) { c3[ctx3][b]++; t3[ctx3]++; }
        ctx1 = b;
        ctx2 = ((ctx2 << 2) | b) & 15U;
        ctx3 = ((ctx3 << 2) | b) & 63U;
        for (int p = 1; p <= 12; ++p) {
            uint32_t r_idx = per_rem[p];
            per_cnt[p][r_idx][b]++;
            per_rem[p] = (r_idx + 1U == uint32_t(p)) ? 0U : (r_idx + 1U);
        }
        ++n;
    };

    if (!r.is_rc) {
        for (size_t i = qs; i < qe; ++i) {
            uint8_t b = base2bit(seq[i]);
            if (b < 4) step_base(b);
        }
    } else {
        for (size_t i = qe; i-- > qs; ) {
            uint8_t b = base2bit(seq[i]);
            if (b < 4) step_base(static_cast<uint8_t>(3U - b));
        }
    }
    n_acgt_out = n;
    if (n == 0) return 0.0;

    // Exact Kraft-valid tandem-repeat mixture over p = 1..12 with Beta(0.5, 0.5)-Binomial error marginal
    constexpr double INV_LN2 = 1.4426950408889634;
    constexpr double LOG_PI = 1.1447298858494002;
    constexpr double LOG2_3 = 1.5849625007211560;
    constexpr double LOG2_12 = 3.5849625007211560;
    constexpr double LOG2_5 = 2.3219280948873622;
    static const std::array<double, 4096> lg_i = []() {
        std::array<double, 4096> a{};
        for (size_t i = 0; i < 4096; ++i) a[i] = std::lgamma(double(i) + 1.0);
        return a;
    }();
    static const std::array<double, 4096> lg_h = []() {
        std::array<double, 4096> a{};
        for (size_t i = 0; i < 4096; ++i) a[i] = std::lgamma(double(i) + 0.5);
        return a;
    }();
    const double lg_n1 = (n < 4096) ? lg_i[n] : std::lgamma(double(n) + 1.0);
    double lp_vals[12];
    double lp_min = 1e300;
    for (int p = 1; p <= 12; ++p) {
        size_t msum = 0;
        for (int r_idx = 0; r_idx < p; ++r_idx) {
            uint32_t mx = per_cnt[p][r_idx][0];
            if (per_cnt[p][r_idx][1] > mx) mx = per_cnt[p][r_idx][1];
            if (per_cnt[p][r_idx][2] > mx) mx = per_cnt[p][r_idx][2];
            if (per_cnt[p][r_idx][3] > mx) mx = per_cnt[p][r_idx][3];
            msum += mx;
        }
        size_t err = n - msum;
        double lge = (err < 4096) ? lg_h[err] : std::lgamma(double(err) + 0.5);
        double lgm = (msum < 4096) ? lg_h[msum] : std::lgamma(double(msum) + 0.5);
        double lp = 2.0 * double(p)
            + (lg_n1 - lge - lgm + LOG_PI) * INV_LN2
            + double(err) * LOG2_3;
        lp_vals[p - 1] = lp;
        if (lp < lp_min) lp_min = lp;
    }
    double p_sum = 0.0;
    for (int i = 0; i < 12; ++i) p_sum += std::exp2(std::max(-100.0, lp_min - lp_vals[i]));
    double Lper = LOG2_12 + lp_min - std::log2(std::max(1e-300, p_sum));

    double comps[5] = {L0, L1, L2, L3, Lper};
    double lmin = comps[0];
    for (int i = 1; i < 5; ++i) if (comps[i] < lmin) lmin = comps[i];
    double m_sum = 0.0;
    for (int i = 0; i < 5; ++i) m_sum += std::exp2(std::max(-100.0, lmin - comps[i]));
    double L_mix = LOG2_5 + lmin - std::log2(std::max(1e-300, m_sum));

    double L0_match = double(n) * bits_per_match;
    return std::min(0.0, L_mix - L0_match);
}

// Single-alpha (1e-3) exponential-tail null calibration (beta = 1/ln(2)) + direct-counting CIGAR error model
struct PilotCalibration {
    ScoringModel sm;
    double null_base = 28.0;
    double ka_log2G = 26.0;
    double null_slope = 1.0; // exact Karlin-Altschul extreme-value slope: 1.0 bit per doubling of read length L
    double pilot_ref_len = 50.0;
    static constexpr double ALPHA_BITS = 9.965784284662087; // log2(1 / 1e-3)
    int8_t inferred_strand = 0;
    double est_err_rate = 0.005;
    int64_t strand_fwd_votes = 0, strand_rev_votes = 0, strand_intron_fwd_votes = 0, strand_intron_rev_votes = 0;
    int64_t strand_exon_genes = 0;                           // genes heard, and the mean share of their reads along the gene
    double strand_exon_share = 0.5, strand_intron_share = 0.5;
    size_t pilot_unique_seqs = 0;

    // Exact Karlin-Altschul theorem: E(S) = G * L * 2^(-S) <= alpha  <=>  S >= log2(G) + log2(L) + log2(1/alpha)
    inline double threshold_for_len(size_t L) const {
        double ka_L = ka_log2G + std::log2(std::max(1.0, double(L)));
        double emp_L = null_base + null_slope * std::log2(std::max(1.0, double(L) / std::max(1.0, pilot_ref_len)));
        return std::max(ka_L, emp_L) + ALPHA_BITS;
    }
};

static inline double mdl_null_adjustment_bits_ref(
    const std::string& seq,
    const AlignmentResult& r,
    const double bg_freq[4],
    size_t& n_acgt_out
) {
    size_t n1 = 0, n2 = 0;
    double a1 = mdl_null_adjustment_bits_one(seq, r, bg_freq, n1);
    AlignmentResult rr = r;
    rr.is_rc = !r.is_rc;
    std::swap(rr.lead_soft_clip, rr.trail_soft_clip);
    double a2 = mdl_null_adjustment_bits_one(seq, rr, bg_freq, n2);
    n_acgt_out = n1;
    // Exact Kraft-valid symmetric mixture: L_sym = -log2(0.5*(2^-L1 + 2^-L2)) -> adj = min(0, max(a1, a2) + ...)
    // Since a_i = min(0, L_i - L0) and L0(seq) == L0(rc(seq)) under Chargaff-symmetric bg_freq,
    // 0.5*(2^a1 + 2^a2) <= 1, so -log2(...) preserves exact Kraft validity AND exact RC symmetry!
    double hi = std::max(a1, a2), lo = std::min(a1, a2);
    // Exact Kraft-valid mixture: -log2(0.5*(2^{-a1} + 2^{-a2})) = lo + 1 - log2(1 + 2^{lo - hi})
    // (Since a_i = min(0, L_i - L0) <= 0, lo <= hi <= 0, so lo - hi <= 0 and mix <= 0!)
    double mix = lo + 1.0 - std::log2(1.0 + std::exp2(lo - hi));
    return std::min(0.0, mix);
}

static inline double mdl_null_adjustment_bits(
    const std::string& seq,
    const AlignmentResult& r,
    const double bg_freq[4],
    size_t& n_acgt_out
) {
    double adj = 0.0;
    if (vf_mdl_adjustment(seq, r.is_rc, r.lead_soft_clip, r.trail_soft_clip, bg_freq, n_acgt_out, adj)) return adj;
    return mdl_null_adjustment_bits_ref(seq, r, bg_freq, n_acgt_out);
}

static inline void count_cigar_errors(
    const std::string& q,
    const AlignmentResult& r,
    const PackedGenome& genome,
    uint64_t& n_match,
    uint64_t& n_mm,
    uint64_t& n_ins_open,
    uint64_t& n_ins_base,
    uint64_t& n_del_open,
    uint64_t& n_del_base
) {
    uint32_t qp = 0;
    uint64_t rp = genome.chroms[r.chrom_idx].offset + r.ref_start;
    const uint64_t c_end = genome.chroms[r.chrom_idx].offset + genome.chroms[r.chrom_idx].length;
    for (const auto& [len, op] : r.cigar) {
        if (op == 'S') { qp += static_cast<uint32_t>(len); }
        else if (op == 'N') { rp += static_cast<uint64_t>(len); }
        else if (op == 'I') { n_ins_open++; n_ins_base += static_cast<uint64_t>(len); qp += static_cast<uint32_t>(len); }
        else if (op == 'D') { n_del_open++; n_del_base += static_cast<uint64_t>(len); rp += static_cast<uint64_t>(len); }
        else if (op == 'M') {
            for (int k = 0; k < len && qp < q.size() && rp < c_end; ++k, ++qp, ++rp) {
                uint8_t qb = base2bit(q[qp]);
                if (qb >= 4) continue;
                uint8_t rb = genome.get_base_safe(rp);
                if (rb >= 4) continue;
                if (qb == rb) n_match++; else n_mm++;
            }
        }
    }
}

static inline GenicPriorContext build_genic_prior_context(const VernierIndex& idx, int8_t strand, uint64_t intergenic_reads) {
    GenicPriorContext ctx;
    const size_t ng = idx.gtf.genes.size();
    ctx.exon_len.assign(ng, 0);
    const bool unstranded = (strand == 0);
    std::vector<std::pair<uint64_t, uint64_t>> spans[2];
    spans[0].reserve(ng);
    if (!unstranded) spans[1].reserve(ng);
    for (size_t g = 0; g < ng; ++g) {
        const auto& gr = idx.gtf.genes[g];
        uint64_t el = 0;
        for (const auto& [a, b] : gr.merged_exons) if (b > a) el += (b - a);
        ctx.exon_len[g] = std::max<uint64_t>(1ULL, el);
        const int bucket = unstranded ? 0 : (gr.strand < 0 ? 1 : 0);
        if (gr.is_ori_wrap) {
            for (const auto& [a, b] : gr.merged_exons) if (b > a) spans[bucket].push_back({a, b});
        } else if (gr.end > gr.start) {
            spans[bucket].push_back({gr.start, gr.end});
        }
    }
    uint64_t in_genes = 0;
    for (int b = 0; b < (unstranded ? 1 : 2); ++b) {
        auto& v = spans[b];
        if (v.empty()) continue;
        std::sort(v.begin(), v.end());
        uint64_t cur_a = v[0].first, cur_b = v[0].second;
        for (size_t i = 1; i < v.size(); ++i) {
            if (v[i].first <= cur_b) {
                if (v[i].second > cur_b) cur_b = v[i].second;
            } else {
                in_genes += (cur_b - cur_a);
                cur_a = v[i].first; cur_b = v[i].second;
            }
        }
        in_genes += (cur_b - cur_a);
    }
    const uint64_t strands = (unstranded ? 1ULL : 2ULL) * idx.genome.total_len;
    ctx.intergenic_bases = (strands > in_genes) ? (strands - in_genes) : 0ULL;
    ctx.intergenic_reads = intergenic_reads;
    return ctx;
}

// By gene: 2 x its place + 1 if it has an intron. Genes on one strand that share exonic sequence are in one place.
static std::vector<uint32_t> gene_forms(const decltype(VernierIndex::gtf)& gtf) {
    const size_t G = gtf.genes.size();
    std::vector<uint32_t> place(G), by(G), open;
    std::iota(place.begin(), place.end(), 0U);
    std::iota(by.begin(), by.end(), 0U);
    std::sort(by.begin(), by.end(), [&](uint32_t a, uint32_t b) { return std::tie(gtf.genes[a].start, a) < std::tie(gtf.genes[b].start, b); });
    const auto root = [&](uint32_t g) { while (place[g] != g) g = place[g] = place[place[g]]; return g; };
    const auto share = [&](uint32_t a, uint32_t b) {
        const auto &x = gtf.genes[a].merged_exons, &y = gtf.genes[b].merged_exons;
        for (size_t i = 0, j = 0; i < x.size() && j < y.size();) {
            if (std::max(x[i].first, y[j].first) < std::min(x[i].second, y[j].second)) return true;
            if (x[i].second < y[j].second) ++i; else ++j;
        }
        return false;
    };
    for (uint32_t g : by) {
        std::erase_if(open, [&](uint32_t o) { return gtf.genes[o].end <= gtf.genes[g].start; });
        for (uint32_t o : open) if (gtf.genes[o].strand == gtf.genes[g].strand && share(o, g)) place[root(o)] = root(g);
        open.push_back(g);
    }
    std::vector<uint32_t> v(G);
    for (size_t g = 0; g < G; ++g) v[g] = 2U * root(uint32_t(g)) + (gtf.genes[g].is_multi_exon ? 1U : 0U);
    return v;
}

static PilotCalibration run_pilot_calibration(
    const std::vector<std::string>& pilot_seqs,
    const VernierIndex& idx,
    int8_t user_strand,
    int nt,
    bool one_way = false,                                        // each read lies beside a barcode of its molecule, so all are read one way
    const std::function<std::vector<std::string>()>& more = {},  // further reads, looked at when the pilot does not settle the strand
    const VernierIndex::Projection* projection = nullptr,
    PacketTeam* ext_team = nullptr
) {
    (void)nt;
    PilotCalibration cal;
    if (pilot_seqs.empty()) return cal;
    std::vector<std::string> pilot_sorted = pilot_seqs;
    std::sort(pilot_sorted.begin(), pilot_sorted.end(), [](const std::string& a, const std::string& b) {
        std::string ra = rc_dna_canon(a), rb = rc_dna_canon(b);
        const std::string& ca = (a < ra) ? a : ra;
        const std::string& cb = (b < rb) ? b : rb;
        if (ca != cb) return ca < cb;
        return a < b;
    });
    cal.pilot_unique_seqs = pilot_sorted.size();
    const size_t np = std::min<size_t>(pilot_sorted.size(), 1000);

    std::vector<size_t> plens; plens.reserve(np);
    for (size_t i = 0; i < np; ++i) plens.push_back(pilot_sorted[(i * pilot_sorted.size()) / np].size());
    std::sort(plens.begin(), plens.end());
    cal.pilot_ref_len = static_cast<double>(std::max<size_t>(20, plens[plens.size() / 2]));
    cal.ka_log2G = std::log2(std::max<double>(16.0, double(idx.genome.total_len)));
    const double ka_floor = cal.ka_log2G + std::log2(cal.pilot_ref_len);

    // Two-pass direct CIGAR error counting against genome base composition bg_freq[4]
    ScoringModel sm_cur = ScoringModel::from_error_rate(0.015, 0.005, 0.005, 0.45, idx.genome.bg_freq);
    std::unique_ptr<PacketTeam> owned_cal_team;
    if (!ext_team) owned_cal_team = std::make_unique<PacketTeam>(std::max(1, nt), true);
    PacketTeam& cal_team = ext_team ? *ext_team : *owned_cal_team;
    for (int pass = 0; pass < 2; ++pass) {
        struct ErrAcc { uint64_t m = 0, mm = 0, io = 0, ib = 0, d_o = 0, db = 0; };
        std::vector<ErrAcc> eacc(cal_team.size());
        cal_team.ranges(np, [&](size_t ti, size_t first, size_t last) {
            auto& ea = eacc[ti];
            for (size_t i = first; i < last; ++i) {
                const std::string& s = pilot_sorted[(i * pilot_sorted.size()) / np];
                auto r = align_read_fast(s, idx, sm_cur, 0, true, true, -1e18, false, projection);
                if (!r.mapped || r.score < ka_floor + PilotCalibration::ALPHA_BITS) continue;
                count_cigar_errors(r.is_rc ? revcomp(s) : s, r, idx.genome, ea.m, ea.mm, ea.io, ea.ib, ea.d_o, ea.db);
            }
        });
        uint64_t tot_m = 0, tot_mm = 0, tot_io = 0, tot_ib = 0, tot_do = 0, tot_db = 0;
        for (const auto& ea : eacc) { tot_m += ea.m; tot_mm += ea.mm; tot_io += ea.io; tot_ib += ea.ib; tot_do += ea.d_o; tot_db += ea.db; }
        uint64_t tot_aln = tot_m + tot_mm;
        if (tot_aln > 200) {
            double sub_r = double(tot_mm + 1) / double(tot_aln + 500);
            double ins_r = double(tot_io + 0.5) / double(tot_aln + 500);
            double del_r = double(tot_do + 0.5) / double(tot_aln + 500);
            uint64_t gap_opens = tot_io + tot_do;
            uint64_t gap_bases = tot_ib + tot_db;
            double ge_prob = (gap_bases > gap_opens && gap_opens >= 2)
                ? (1.0 - double(gap_opens) / double(gap_bases))
                : 0.45;
            cal.est_err_rate = sub_r + ins_r + del_r;
            sm_cur = ScoringModel::from_error_rate(sub_r, ins_r, del_r, ge_prob, idx.genome.bg_freq);
        } else {
            cal.est_err_rate = 0.005;
            sm_cur = ScoringModel::from_error_rate(0.004, 0.0005, 0.0005, 0.45, idx.genome.bg_freq);
            break;
        }
    }
    cal.sm = sm_cur;

    // Strand. In a library read one way, reads of mature RNA all point one way. Two things blur that: a few genes (ribosomal RNA,
    // repeats beside a gene) can hold most reads and point either way, so each gene counts once, by its share; and priming inside
    // unspliced RNA leaves reads of the other strand, in nuclei more than half of all. Those fall on introns as on exons, so exons
    // are held against one half, which is what an unstranded library shows, and against introns; the clearer of the two decides.
    if (user_strand != 99) cal.inferred_strand = user_strand;
    else {
        const auto decide = [&](const std::vector<std::string>& reads) {
            struct Vote { uint32_t gene = 0; int8_t way = 0; bool intron = false; };
            std::vector<Vote> seen(reads.size());
            cal_team.ranges(reads.size(), [&](size_t, size_t first, size_t last) {
                for (size_t i = first; i < last; ++i) {
                    const AlignmentResult r = align_read_fast(reads[i], idx, cal.sm, 0, true, true, -1e18, false, projection);
                    if (!r.mapped || r.score < ka_floor + PilotCalibration::ALPHA_BITS || r.gene_hits.size() != 1) continue;
                    const int own = r.splice_strand != 0 ? r.splice_strand : idx.gtf.genes[r.gene_hits[0]].strand;
                    seen[i] = {r.gene_hits[0], static_cast<int8_t>(r.is_rc ? -own : own), r.splice_strand == 0 && r.splice_status == 1};
                }
            });
            std::array<std::unordered_map<uint32_t, std::array<int64_t, 2>>, 2> gene;     // exons, introns
            cal.strand_fwd_votes = cal.strand_rev_votes = cal.strand_intron_fwd_votes = cal.strand_intron_rev_votes = 0;
            for (const Vote& v : seen) if (v.way != 0) {
                ++gene[v.intron][v.gene][v.way < 0];
                if (!v.intron) { if (v.way > 0) ++cal.strand_fwd_votes; else ++cal.strand_rev_votes; }
                else { if (v.way > 0) ++cal.strand_intron_fwd_votes; else ++cal.strand_intron_rev_votes; }
            }
            std::array<double, 2> share{0.5, 0.5}, n{}, error{};
            for (int k = 0; k < 2; ++k) if (!gene[k].empty()) {
                n[k] = double(gene[k].size());
                double sum = 0, squares = 0, coins = 0;
                for (const auto& [g, c] : gene[k]) { const double all = double(c[0] + c[1]), x = double(c[0]) / all; sum += x; squares += x * x; coins += 0.25 / all; }
                share[k] = sum / n[k];
                // Genes differ by more than their reads would by fair coins, but never count for less than that.
                error[k] = std::max(squares / n[k] - share[k] * share[k], coins / n[k]) / n[k];
            }
            cal.strand_exon_genes = int64_t(n[0]); cal.strand_exon_share = share[0]; cal.strand_intron_share = share[1];
            if (n[0] == 0) return false;
            const double from_half = (share[0] - 0.5) / std::sqrt(error[0]);
            const double from_introns = n[1] > 0 ? (share[0] - share[1]) / std::sqrt(error[0] + error[1]) : 0.0;
            const bool half = std::abs(from_half) >= std::abs(from_introns);
            const double z = half ? from_half : from_introns;
            constexpr double Z_ALPHA_1E3 = 3.2905267314919255;
            if (std::abs(z) < Z_ALPHA_1E3) return false;
            // Without a barcode beside them, some reads may be read one way and others either way. One strand is counted when most
            // are read one way: then the difference is more than half of the 1/2 that it is when all are.
            if (one_way || std::abs(share[0] - (half ? 0.5 : share[1])) > 0.25) cal.inferred_strand = z > 0 ? 1 : -1;
            return true;
        };
        if (!decide(pilot_sorted) && more) decide(more());
    }

    {
        // Where reads fall in a transcript, from every calibration read that belongs to one gene.
        const size_t n_pm = std::min<size_t>(pilot_sorted.size(), 1000);
        std::vector<std::vector<PositionModel::Place>> at(n_pm);
        cal_team.ranges(n_pm, [&](size_t, size_t first, size_t last) {
            for (size_t i = first; i < last; ++i) {
                const AlignmentResult r = align_read_fast(pilot_sorted[i], idx, cal.sm, cal.inferred_strand, true, true, -1e18, false, projection);
                if (r.mapped && r.score >= ka_floor + PilotCalibration::ALPHA_BITS && r.gene_hits.size() == 1)
                    idx.gtf.splice_evidence(r.gene_hits[0], r.ref_blocks, idx.genome, &at[i]);
            }
        });
        std::vector<PositionModel::Place> seen;
        for (const auto& v : at) if (!v.empty()) seen.push_back(*std::min_element(v.begin(), v.end(), [](const auto& a, const auto& b) {
            return std::tie(a.after, a.before, a.length, a.retained) < std::tie(b.after, b.before, b.length, b.retained); }));
        auto model = std::make_shared<PositionModel>();
        model->learn(seen);
        cal.sm.position = model;
    }

    // Known-scale (beta = 1 / ln 2) exponential-tail location estimate over Eulerian dinucleotide shuffles
    const size_t nn = std::min<size_t>(pilot_sorted.size(), 250);
    std::vector<double> adj_scores(nn, -1.0);
    cal_team.ranges(nn, [&](size_t, size_t first, size_t last) {
        for (size_t i = first; i < last; ++i) {
            size_t ri = (i * pilot_sorted.size()) / nn;
            std::string rc_p = rc_dna_canon(pilot_sorted[ri]);
            const std::string& c_p = (pilot_sorted[ri] < rc_p) ? pilot_sorted[ri] : rc_p;
            uint64_t sh = fnv1a_hash(c_p);
            std::string shuf = eulerian_dinuc_shuffle(c_p, 1337ULL ^ sh);
            auto r = align_read_fast(shuf, idx, cal.sm, 0, false, false, -1e18, false, projection);
            if (r.mapped && r.score > 0.0) {
                size_t n_acgt = 0;
                double s_mdl = r.score + mdl_null_adjustment_bits(shuf, r, idx.genome.bg_freq, n_acgt);
                if (s_mdl > 0.0) {
                    double lg = std::log2(std::max(1.0, double(pilot_sorted[ri].size()) / std::max(1.0, cal.pilot_ref_len)));
                    adj_scores[i] = std::max(0.0, s_mdl - cal.null_slope * lg);
                }
            }
        }
    });
    constexpr double BETA = 1.4426950408889634; // 1 / ln(2)
    std::vector<double> pos_scores;
    pos_scores.reserve(nn);
    for (double x : adj_scores) if (x >= 0.0) pos_scores.push_back(x);

    double mu_null = ka_floor;
    if (!pos_scores.empty()) {
        double pi = double(pos_scores.size()) / double(std::max<size_t>(1, nn));
        double mean_s = 0.0;
        for (double s : pos_scores) mean_s += s;
        mean_s /= double(pos_scores.size());
        double mu_eff = mean_s - BETA + BETA * std::log(std::max(1e-6, pi));
        mu_null = std::max(ka_floor, mu_eff);
    }
    cal.null_base = mu_null;
    return cal;
}

// Single unified Kraft-valid statistical null gate (single alpha = 1e-3 -> ALPHA_BITS = 9.966 bits):
// Computes the additive MDL log-odds score S_MDL = S_raw + min(0, L_mix(q_aln) - L0_match(q_aln))
// under Q_mix = (1/5)(Q_0 + Q_KT1 + Q_KT2 + Q_KT3 + Q_per), preserving exact unscaled mismatch/gap
// penalties and unique flanking sequence scores while crushing homopolymers and tandem repeats.
static inline bool apply_null_gate_or_defer(
    const std::string& seq,
    AlignmentResult& r,
    const VernierIndex& idx,
    const PilotCalibration& cal,
    const VernierIndex::Projection* projection,
    bool allow_defer,
    double* out_eff_score = nullptr,
    double* out_base_thr = nullptr
) {
    if (!r.mapped) return true;
    double thr = cal.threshold_for_len(seq.size());
    if (r.score < thr) {
        r.pep = 1.0 / (1.0 + std::exp(0.693147 * std::clamp(r.score - thr, -60.0, 60.0)));
        r.mapped = false;
        r.gene_hits.clear();
        r.gene_splice_mask.clear();
        r.gene_weight_q8.clear();
        r.tx_hits.clear();
        r.junctions.clear();
        return true;
    }
    size_t n_acgt = 0;
    // Far above the threshold the outcome no longer depends on the exact adjustment: the error probability is at its floor.
    if (r.score - thr > 60.0 && vf_mdl_above(seq, r.is_rc, r.lead_soft_clip, r.trail_soft_clip, idx.genome.bg_freq, 1e9, r.score - thr - 60.0, n_acgt)) {
        r.pep = 1.0 / (1.0 + std::exp(0.693147 * 60.0));
        return true;
    }
    double mdl_adj = mdl_null_adjustment_bits(seq, r, idx.genome.bg_freq, n_acgt);
    double eff_score = r.score + mdl_adj;
    if (eff_score < thr) {
        r.pep = 1.0 / (1.0 + std::exp(0.693147 * std::clamp(eff_score - thr, -60.0, 60.0)));
        r.mapped = false;
        r.gene_hits.clear();
        r.gene_splice_mask.clear();
        r.gene_weight_q8.clear();
        r.tx_hits.clear();
        r.junctions.clear();
        return true;
    }
    if (mdl_adj < -0.25 * double(n_acgt) || eff_score < thr + 2.0 * PilotCalibration::ALPHA_BITS) {
        if (allow_defer) {
            if (out_eff_score) *out_eff_score = eff_score;
            if (out_base_thr) *out_base_thr = thr;
            return false;
        }
        std::string rc_s = rc_dna_canon(seq);
        const std::string& c_s = (seq < rc_s) ? seq : rc_s;
        std::string shuf = eulerian_dinuc_shuffle(c_s, 99991ULL + fnv1a_hash(c_s));
        // A decoy scoring below thr - ALPHA_BITS leaves the threshold where it is.
        auto rs = align_read_fast(shuf, idx, cal.sm, 0, false, false, thr - PilotCalibration::ALPHA_BITS, true, projection);
        double dec_sc = 0.0;
        if (rs.mapped) {
            size_t sn = 0;
            dec_sc = std::max(0.0, rs.score + mdl_null_adjustment_bits(shuf, rs, idx.genome.bg_freq, sn));
        }
        thr = std::max(thr, dec_sc + PilotCalibration::ALPHA_BITS);
    }
    r.pep = 1.0 / (1.0 + std::exp(0.693147 * std::clamp(eff_score - thr, -60.0, 60.0)));
    if (eff_score < thr) {
        r.mapped = false;
        r.gene_hits.clear();
        r.gene_splice_mask.clear();
        r.gene_weight_q8.clear();
        r.tx_hits.clear();
        r.junctions.clear();
    }
    return true;
}

static inline void apply_null_gate(
    const std::string& seq,
    AlignmentResult& r,
    const VernierIndex& idx,
    const PilotCalibration& cal,
    const VernierIndex::Projection* projection = nullptr
) {
    apply_null_gate_or_defer(seq, r, idx, cal, projection, false, nullptr, nullptr);
}

// Every substituted base between a read and the place it aligned to: '=' at a matching base and 'X' at a mismatch
// (indels are skipped because deletions have no base quality and insertions have no reference base). `state` is in read
// order; `sites` takes every place compared (4: as the reference, else the base that is there instead). False when the
// blocks alone cannot tell (an indel inside).
static inline bool read_differences(const std::string& seq, const AlignmentResult& r, const PackedGenome& g, std::string& state, uint32_t& n, uint32_t& x, std::vector<uint64_t>* sites = nullptr) {
    static const auto comp = [](uint8_t b) -> uint8_t { return b < 4 ? uint8_t(3 - b) : b; };
    const size_t L = seq.size();
    state.assign(L, ' '); n = 0; x = 0;
    auto base = [&](size_t i) -> uint8_t { return r.is_rc ? comp(base2bit(seq[L - 1 - i])) : base2bit(seq[i]); };
    auto at = [&](size_t i) -> char& { return state[r.is_rc ? L - 1 - i : i]; };
    auto pair = [&](size_t i, uint64_t p) {
        const uint8_t a = base(i), b = g.get_base_safe(p);
        if (a > 3 || b > 3) return;
        const bool same = a == b;
        at(i) = same ? '=' : 'X'; ++n; x += !same;
        if (sites) sites->push_back(p << 3 | (same ? 4 : a));
    };
    if (r.cigar.empty()) {
        uint64_t len = 0;
        for (const auto& [a, b] : r.ref_blocks) len += b - a;
        if (r.ref_blocks.empty() || len + r.lead_soft_clip + r.trail_soft_clip != L) return false;
        size_t i = r.lead_soft_clip;
        for (const auto& [a, b] : r.ref_blocks) for (uint64_t p = a; p < b; ++p) pair(i++, p);
        return true;
    }
    size_t i = 0; uint64_t p = g.chroms[r.chrom_idx].offset + r.ref_start;
    for (const auto& [len, op] : r.cigar) {
        if (op == 'S') i += size_t(len);
        else if (op == 'N') p += uint64_t(len);
        else if (op == 'D') p += uint64_t(len);          // a base that is missing has no quality to weigh it by
        else if (op == 'I') i += size_t(len);
        else for (int k = 0; k < len && i < L; ++k) pair(i++, p++);
    }
    return true;
}

// The optional match states are valid until the next call on this thread.
// They let another copy of this sequence use its own qualities.
static inline SourceTest::Evidence source_evidence(const std::string& seq, const char* qual, int flat_q, const SourceTest& test, const AlignmentResult& r, const VernierIndex& idx, const PilotCalibration& cal, int8_t strand, const VernierIndex::Projection* projection = nullptr, const std::string** replay = nullptr) {
    static thread_local std::string state;
    uint32_t n = 0, x = 0;
    if (replay) *replay = nullptr;
    if (!read_differences(seq, r, idx.genome, state, n, x)) {        // look again, base by base
        const AlignmentResult full = align_read_fast(seq, idx, cal.sm, strand, true, false, -1e18, false, projection);
        if (!full.mapped) return {};
        read_differences(seq, full, idx.genome, state, n, x);
    }
    if (x == 0) return test.unvaried(n);
    if (flat_q >= 0) {
        std::array<uint32_t, 94> same{}, diff{};
        same[size_t(flat_q)] = n - x; diff[size_t(flat_q)] = x;
        return test.weigh(same, diff);
    }
    if (!qual) return {};
    if (replay) *replay = &state;
    return weigh_qualities(test, state.data(), qual, state.size());
}

// How far the qualities of this library can be believed, learned from the calibration reads. Where every base claims one
// and the same quality they say nothing about which bases were misread: the error rate is then learned together with the
// share of reads that comes from elsewhere. Whatever divergence all reads have in common is taken for error, so that only
// reads that differ more than the rest of their library can stand out.
struct QualityContrast {
    int first = -1; bool varies = false, decided = false;
    int flat_q = -1;                                         // the learned error rate, as a quality; -1 when qualities vary
    std::shared_ptr<const SourceTest> test{&SourceTest::get(), [](const SourceTest*) {}};
    void see(const char* q, size_t n) { for (size_t i = 0; i < n && !varies; ++i) { if (first < 0) first = uint8_t(q[i]); varies = uint8_t(q[i]) != first; } }
    void decide(const std::vector<std::string>& pilot, const std::vector<std::string>& quals, const VernierIndex& idx, const PilotCalibration& cal, int nt, const VernierIndex::Projection* projection = nullptr, PacketTeam* ext_team = nullptr) {
        (void)nt;
        decided = true;
        // Decide whether base qualities vary from the order-free calibration sample (not only the first batch),
        // preserving full-file read-order and lane-order invariance for mixed-quality libraries.
        for (const auto& q : quals) { see(q.data(), q.size()); if (varies) break; }
        std::vector<std::pair<uint32_t, uint32_t>> seen(pilot.size(), {0, 0});
        std::vector<std::string> state(pilot.size());
        std::vector<std::vector<uint64_t>> sites(pilot.size());
        std::unique_ptr<PacketTeam> owned_qteam;
        if (!ext_team) owned_qteam = std::make_unique<PacketTeam>(std::max(1, nt), true);
        PacketTeam& qteam = ext_team ? *ext_team : *owned_qteam;
        qteam.ranges(pilot.size(), [&](size_t, size_t first, size_t last) {
            for (size_t i = first; i < last; ++i) {
                if (varies && (i >= quals.size() || quals[i].size() != pilot[i].size())) continue;
                AlignmentResult r = align_read_fast(pilot[i], idx, cal.sm, cal.inferred_strand, true, false, -1e18, false, projection);
                apply_null_gate(pilot[i], r, idx, cal, projection);
                if (r.mapped) read_differences(pilot[i], r, idx.genome, state[i], seen[i].first, seen[i].second, varies ? nullptr : &sites[i]);
            }
        });
        if (!varies) {
            // Reads that begin at one place may be copies of one molecule, errors included: one stands for them all.
            std::vector<size_t> by;
            for (size_t i = 0; i < pilot.size(); ++i) if (!sites[i].empty()) by.push_back(i);
            const auto first = [&](size_t i) { return std::min(sites[i].front(), sites[i].back()) >> 3; };
            std::vector<std::string> either(pilot.size());
            for (size_t i : by) either[i] = std::min(pilot[i], rc_dna_canon(pilot[i]));
            std::sort(by.begin(), by.end(), [&](size_t a, size_t b) { return std::forward_as_tuple(first(a), either[a]) < std::forward_as_tuple(first(b), either[b]); });
            std::vector<uint64_t> all;
            for (size_t k = 0; k < by.size(); ++k) if (k == 0 || first(by[k]) != first(by[k - 1])) all.insert(all.end(), sites[by[k]].begin(), sites[by[k]].end());
            std::sort(all.begin(), all.end());
            SourceTest::Pileup pileup;
            for (size_t i = 0, j = 0; i < all.size(); i = j) {
                std::array<uint32_t, 8> have{};
                for (j = i; j < all.size() && (all[j] >> 3) == (all[i] >> 3); ++j) have[all[j] & 7]++;
                const uint32_t most = std::max({have[0], have[1], have[2], have[3]});
                pileup[{have[4], most, have[0] + have[1] + have[2] + have[3] - most}] += 1.0;
            }
            flat_q = SourceTest::learn_error(pileup);
            return;
        }
        std::array<double, 94> bases{}, differ{};
        for (size_t i = 0; i < pilot.size(); ++i) for (size_t k = 0; k < state[i].size(); ++k) if (state[i][k] != ' ') {
            const size_t q = size_t(std::clamp(int(uint8_t(quals[i][k])) - 33, 0, 93));
            bases[q] += 1.0; differ[q] += state[i][k] == 'X';
        }
        test = std::make_shared<const SourceTest>(SourceTest::learn_excess(bases, differ));
    }
};


// Principled per-base Phred error-rate + non-ACGT UMI filter:
// Rejects any non-ACGT ('N') base in a UMI and any UMI whose mean per-base Phred error probability
// (1/L) * sum_j 10^(-(Q_j-33)/10) >= 0.35 (rejects 100% of Q<=4 / Q=2 '#' corrupt UMIs where p >= 0.40..0.63
// while preserving real Nanopore Q=7..15 UMIs where p ~ 0.03..0.20 and directional edit-1 dedup operates cleanly).
static inline bool umi_is_valid(const std::string& umi, const std::string& uq, bool skip_qual = false, double max_err_p = 0.35) {
    if (umi.empty()) return true;
    static const std::array<double, 128> lut = []() {
        std::array<double, 128> a{};
        for (int c = 0; c < 128; ++c) {
            int q = std::max(0, c - 33);
            a[c] = std::pow(10.0, -double(q) / 10.0);
        }
        return a;
    }();
    double sum_err = 0.0;
    const bool has_q = (!skip_qual && uq.size() == umi.size());
    for (size_t i = 0; i < umi.size(); ++i) {
        if (base2bit(umi[i]) >= 4) return false;
        if (has_q) {
            unsigned char qc = static_cast<unsigned char>(uq[i]);
            sum_err += (qc < 128) ? lut[qc] : 0.0;
        }
    }
    return !has_q || (sum_err / double(umi.size())) < max_err_p;
}

static inline bool detect_uniform_fastq_qual(const std::vector<std::string>& paths, size_t max_check = 4000) {
    uint8_t q_lo = 255, q_hi = 0;
    uint64_t q_cnt = 0;
    size_t n_rd = 0;
    std::string id, seq, qual;
    for (const auto& p : paths) {
        if (is_non_seekable_path(p)) return false;
        GzFastqReader fr(p);
        while (n_rd < max_check && fr.next_read_fast(false, true, id, seq, qual)) {
            if (!qual.empty()) {
                for (unsigned char qc : qual) {
                    if (qc < q_lo) q_lo = qc;
                    if (qc > q_hi) q_hi = qc;
                    q_cnt++;
                }
                if (q_lo < q_hi) return false;
            }
            ++n_rd;
        }
        if (n_rd >= max_check) break;
    }
    return (q_cnt >= 32 && q_lo == q_hi);
}

static inline bool cb_has_valid_bases(const std::string& cb) {
    int n_bad = 0;
    for (char c : cb) {
        if (base2bit(c) >= 4 && ++n_bad >= 2) return false;
    }
    return !cb.empty();
}

static inline std::string format_cigar(const std::vector<std::pair<int, char>>& cigar) {
    std::string out; out.reserve(cigar.size() * 4);
    for (auto& [len, op] : cigar) { out += std::to_string(len); out.push_back(op); }
    return out;
}

static std::vector<std::string> split_str(const std::string& s, char delim) {
    std::vector<std::string> out;
    std::stringstream ss(s); std::string tok;
    while (std::getline(ss, tok, delim)) if (!tok.empty()) out.push_back(tok);
    return out;
}

static std::string file_stem(const std::string& path) {
    size_t sl = path.find_last_of("/\\");
    std::string fn = (sl == std::string::npos) ? path : path.substr(sl + 1);
    auto strip_ci = [&](const char* suf) -> bool {
        size_t slen = std::strlen(suf);
        if (fn.size() <= slen) return false;
        size_t off = fn.size() - slen;
        for (size_t i = 0; i < slen; ++i) {
            unsigned char a = static_cast<unsigned char>(fn[off + i]);
            unsigned char b = static_cast<unsigned char>(suf[i]);
            if (a >= 'A' && a <= 'Z') a = static_cast<unsigned char>(a + ('a' - 'A'));
            if (a != b) return false;
        }
        fn.resize(off);
        return true;
    };
    strip_ci(".gz") || strip_ci(".bgz");
    strip_ci(".fastq") || strip_ci(".fq") || strip_ci(".fasta") || strip_ci(".fa");
    return fn;
}

// Deterministic order-free min-hash K-read reservoir (selects the exact same K sequences regardless of FASTQ read order!)
static char* dup_cstr(const std::string& s) {
    char* out = static_cast<char*>(std::malloc(s.size() + 1));
    if (!out) return nullptr;
    std::memcpy(out, s.data(), s.size() + 1);
    return out;
}

struct MinHashPilot {
    size_t cap;
    struct Item {
        uint64_t key;
        std::string seq;
        std::string qual = {};
        int64_t row = -1;                                    // where it sits in an .sra archive
        std::vector<int64_t> rows = {};                      // all .sra rows sharing this key (empty on FASTQ)
        bool operator<(const Item& o) const {
            return key < o.key;
        }
    };
    std::priority_queue<Item> pq;
    // Reads of one key are one item. Their qualities differ: the smallest string stands for them, whatever the order.
    struct Extra { std::string qual; int64_t row; std::vector<int64_t> rows; };
    std::unordered_map<uint64_t, Extra> seen_keys;
    explicit MinHashPilot(size_t k) : cap(k) { seen_keys.reserve(k * 2 + 16); }

    // Zero-allocation single-pass canonical FNV-1a hash of min(s, rc(s))
    static inline uint64_t canon_seq_hash(const std::string& s) {
        uint64_t hf = 14695981039346656037ULL, hr = 14695981039346656037ULL;
        const size_t n = s.size();
        for (size_t i = 0; i < n; ++i) {
            unsigned char cf;
            switch (s[i]) {
                case 'A': case 'a': cf = 'A'; break;
                case 'C': case 'c': cf = 'C'; break;
                case 'G': case 'g': cf = 'G'; break;
                case 'T': case 't': case 'U': case 'u': cf = 'T'; break;
                default: cf = 'N'; break;
            }
            hf ^= cf; hf *= 1099511628211ULL;
            char cr_c = s[n - 1 - i];
            unsigned char cr;
            switch (cr_c) {
                case 'A': case 'a': cr = 'T'; break;
                case 'C': case 'c': cr = 'G'; break;
                case 'G': case 'g': cr = 'C'; break;
                case 'T': case 't': case 'U': case 'u': cr = 'A'; break;
                default: cr = 'N'; break;
            }
            hr ^= cr; hr *= 1099511628211ULL;
        }
        return mix64((hf < hr) ? hf : hr);
    }

    static inline uint64_t mol_key(const std::string& cb, const std::string& umi, uint64_t sh) {
        uint64_t h = sh ^ 0x9e3779b97f4a7c15ULL;
        for (unsigned char c : cb) { h ^= c; h *= 1099511628211ULL; }
        h ^= 0xffULL; h *= 1099511628211ULL;
        for (unsigned char c : umi) { h ^= c; h *= 1099511628211ULL; }
        return mix64(h);
    }

    static inline int canon_seq_dir(const std::string& s) {
        const size_t n = s.size();
        auto norm = [](char c) -> unsigned char {
            switch (c) {
                case 'A': case 'a': return 'A'; case 'C': case 'c': return 'C';
                case 'G': case 'g': return 'G'; case 'T': case 't': case 'U': case 'u': return 'T';
                default: return 'N';
            }
        };
        auto comp = [](unsigned char c) -> unsigned char {
            return c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : c == 'T' ? 'A' : 'N';
        };
        for (size_t i = 0; i < n; ++i) {
            const unsigned char cf = norm(s[i]), cr = comp(norm(s[n - 1 - i]));
            if (cf != cr) return (cf < cr) ? +1 : -1;
        }
        return 0;
    }
    static inline std::string canon_qual_key(const std::string& s, const std::string& q) {
        if (q.empty()) return q;
        const int d = canon_seq_dir(s);
        if (d > 0) return q;
        std::string rq(q.rbegin(), q.rend());
        if (d < 0) return rq;
        return (q < rq) ? q : rq;
    }

    bool wanted(uint64_t k) const { return pq.size() < cap || k <= pq.top().key; }
    inline void consider_key(uint64_t k, const std::string& s, const std::string& q = {}, int64_t row = -1) {
        if (!wanted(k)) return;
        const std::string qk = canon_qual_key(s, q);
        const auto [it, fresh] = seen_keys.try_emplace(k, Extra{qk, row, {}});
        if (!fresh) {                                        // exact deduplication: no PCR duplicate can hijack pilot slots!
            if (std::tie(qk, row) < std::tie(it->second.qual, it->second.row)) {
                it->second.qual = qk;
                it->second.row = row;
            }
            if (row >= 0) it->second.rows.push_back(row);
            return;
        }
        if (row >= 0) it->second.rows.push_back(row);
        if (pq.size() < cap) {
            pq.push({k, s});
        } else {
            seen_keys.erase(pq.top().key);
            pq.pop();
            pq.push({k, s});
        }
    }

    inline void consider(const std::string& s, const std::string& q = {}, int64_t row = -1) {
        consider_key(canon_seq_hash(s), s, q, row);
    }

    inline void consider_mol(const std::string& cb, const std::string& umi, const std::string& s, const std::string& q = {}, int64_t row = -1) {
        consider_key(mol_key(cb, umi, canon_seq_hash(s)), s, q, row);
    }

    std::vector<Item> extract_items() {
        std::vector<Item> items; items.reserve(pq.size());
        while (!pq.empty()) { items.push_back(std::move(const_cast<Item&>(pq.top()))); pq.pop(); }
        for (auto& it : items) { auto& e = seen_keys.at(it.key); it.qual = std::move(e.qual); if (canon_seq_dir(it.seq) < 0) std::reverse(it.qual.begin(), it.qual.end()); it.row = e.row; it.rows = std::move(e.rows); }
        std::sort(items.begin(), items.end(), [](const Item& a, const Item& b) { return a.key < b.key; });
        return items;
    }
    std::vector<std::string> extract(std::vector<std::string>* quals = nullptr, std::vector<int64_t>* rows = nullptr) {
        auto items = extract_items();
        std::vector<std::string> out; out.reserve(items.size());
        for (auto& it : items) { out.push_back(std::move(it.seq)); if (quals) quals->push_back(std::move(it.qual)); if (rows) rows->push_back(it.row); }
        return out;
    }
};

// Learns a linked layout again from the technical reads with the smallest hashes in the library, so that the order of the reads
// in the file does not matter. Where the parts lie stays as the pilot showed it.
static void refit_linked(LinkedLayout& linked, std::vector<MinHashPilot>& samples, int nt) {
    MinHashPilot all(4 * layout::PILOT);
    for (auto& s : samples) for (const auto& it : s.extract_items()) all.consider_key(it.key, it.seq);
    const auto reads = all.extract();
    LinkedLayout again;
    if (reads.empty()) return;
    const size_t n_chk = std::min<size_t>(reads.size(), 4000);
    size_t cur_ok = 0;
    {
        LinkedLayout::Work wk; std::vector<uint8_t> buf; int wl[16], u0 = 0, u1 = 0;
        for (size_t i = 0; i < n_chk; ++i)
            cur_ok += linked.decode(reads[i].data(), int(reads[i].size()), wk, buf, wl, u0, u1);
    }
    const double cur_told = double(cur_ok) / double(n_chk);
    if (linked.is_v2) {
        if (again.fit_mixture(reads, nt) && again.parts.size() == linked.parts.size() && again.told >= cur_told - 0.05) linked = std::move(again);
    } else if (again.fit(reads, linked.frame(reads), nt) && again.told >= cur_told - 0.05) {
        linked = std::move(again);
    }
}

// The cDNA of many molecules, those with the smallest hashes whatever the order of the reads, gathered by all threads together.
struct SharedSample {
    static constexpr size_t SHARDS = 64, EACH = 2048;
    struct Shard { std::mutex lock; std::map<uint64_t, std::string> reads; std::atomic<uint64_t> bound{~0ULL}; };
    std::vector<Shard> shard = std::vector<Shard>(SHARDS);
    void add(const std::string& tech, const std::string& s) {
        uint64_t h = 14695981039346656037ULL;                // as read: the same bases from the other strand are another vote
        for (unsigned char c : s) { h ^= c; h *= 1099511628211ULL; }
        const uint64_t k = MinHashPilot::mol_key(tech, "", h);
        Shard& x = shard[k % SHARDS];
        if (k >= x.bound.load(std::memory_order_relaxed)) return;
        const std::lock_guard<std::mutex> hold(x.lock);
        x.reads.try_emplace(k, s);
        if (x.reads.size() > EACH) x.reads.erase(std::prev(x.reads.end()));
        if (x.reads.size() == EACH) x.bound.store(std::prev(x.reads.end())->first, std::memory_order_relaxed);
    }
    template<class Fn> void for_each(Fn&& fn) const {
        for (const auto& x : shard) for (const auto& [k, s] : x.reads) fn(s);
    }
    std::vector<std::string> take() {
        std::vector<std::string> out;
        for (auto& x : shard) { for (auto& [k, s] : x.reads) out.push_back(std::move(s)); x.reads.clear(); }
        return out;
    }
};

// Learns a linked layout from the technical reads with the smallest hashes in the library, so the order of reads in the
// file does not matter. The layout found from the head of the file, which was checked against the mates, stays when this
// one has other parts or reads fewer.
namespace {
static std::string g_vernier_pkg_version = "0.0.0";
struct VernierThreadPlan {
    int nt_work = 1;
    int gz_p1_cdna = 1, gz_p1_tech = 1, gz_single = 1;
    int gz_r1 = 0, gz_r2 = 0;
};
// nt is divided between gzip readers and OpenMP workers, so that a call never holds more than nt + 4 threads.
static inline VernierThreadPlan vernier_thread_plan(int nt, bool is_sra) {
    VernierThreadPlan p;
    nt = std::max(1, nt);
    if (is_sra || nt <= 1) { p.nt_work = nt; return p; }
    // Partition nt cleanly between parallel gzip decompression (<= 25% of nt, capped at 8+2)
    // and OpenMP compute so total OS threads (nt_work + gz_io + 2 FastqBlocks + 1 pipeline) <= nt + 3 <= nt + 4
    // unconditionally across all core counts (1..60+) and repeated calls, with fast multi-worker gzip on 16..60 cores.
    const int gz_r2 = (nt >= 16) ? std::min(8, nt / 4) : ((nt >= 8) ? 2 : ((nt >= 4) ? 1 : 0));
    const int gz_r1 = (nt >= 16) ? std::min(2, std::max(1, nt / 16)) : 0;
    const int gz_io = gz_r2 + gz_r1;
    p.nt_work    = std::max(1, nt - gz_io);
    p.gz_p1_cdna = gz_r2;
    p.gz_p1_tech = gz_r1;
    p.gz_r2      = gz_r2;
    p.gz_r1      = gz_r1;
    p.gz_single  = gz_r2;
    return p;
}
} // namespace

struct VernierHandle {
    VernierIndex idx;
    int n_threads = 0;                                   // asked for when the index was built or loaded (0: all), for calls that do not say
    std::string last_json;
    std::string last_error;
    QuantResult last_qr;
    std::string last_obs_blob;
    std::string last_genes_blob;
    std::string last_txs_blob;
    bool side_wanted = false;                            // by the next call that maps or merges
    double side_min_umis = 0.0;
    std::unique_ptr<SideOutput> side_out;
    std::string side_json;
};

// What an aligned read adds to a sidecar.
static uint64_t side_word_of(const AlignmentResult& r, const std::string& seq, const VernierIndex& idx, const ScoringModel& sm, int8_t protocol, SideStore& store) {
    if (!r.mapped || r.ref_end <= r.ref_start) return SideWord::NONE;
    static thread_local PolyATailProfile tail;
    const int dir = r.is_rc ? 1 : 0;
    const uint32_t len = uint32_t(seq.size());
    if (r.lead_soft_clip || r.trail_soft_clip) tail.init(seq, sm);
    // Bases that did not align are a tail where the aligner's own tail model says so.
    const auto tail_after = [&] { return r.trail_soft_clip > 0 && r.trail_soft_clip <= len && tail.active_suf(dir, len - r.trail_soft_clip).first > 0.0; };
    const auto tail_before = [&] { return r.lead_soft_clip > 0 && tail.active_pre(dir, r.lead_soft_clip).first > 0.0; };
    int strand = 0;
    if (protocol != 0) strand = ((protocol > 0) == !r.is_rc) ? 1 : -1;
    else if (r.splice_strand != 0) strand = r.splice_strand;
    else for (size_t i = 0; i < r.gene_hits.size(); ++i) {
        const int s = idx.gtf.genes[r.gene_hits[i]].strand < 0 ? -1 : 1;
        if (i == 0) strand = s; else if (s != strand) { strand = 0; break; }
    }
    if (strand == 0) strand = tail_after() ? 1 : (tail_before() ? -1 : 0);
    const bool has_tail = strand > 0 ? tail_after() : (strand < 0 && tail_before());
    const uint64_t at = strand > 0 ? r.ref_end - 1 : r.ref_start;
    const bool shared = r.second_score > -1e8 && (r.score - r.second_score) <= 1e-6;     // as NH:i:2 in SAM output
    const unsigned code = strand > 0 ? 1U : (strand < 0 ? 2U : 0U);
    uint32_t chain = 0;
    if (r.gene_hits.empty()) {
        static thread_local std::vector<uint32_t> across;
        const uint64_t c0 = idx.genome.chroms[r.chrom_idx].offset;
        if (strand != 0) { idx.gtf.genes_over(c0 + r.ref_start, c0 + r.ref_end, int8_t(-strand), across); chain = across.empty() ? 0U : 1U; }
    } else if (!r.junctions.empty() && !shared) {
        static thread_local JunctionChains::Key k;
        k.assign(1, (uint64_t(r.chrom_idx) << 2) | code);
        for (const auto& [a, b] : r.junctions) { k.push_back(a); k.push_back(b); }
        chain = store.chains.put(k);
    }
    return SideWord::make(chain, has_tail, shared, code, store.first_bin[r.chrom_idx] + at / SideWord::BIN);
}

static std::unique_ptr<SideStore> begin_sidecar(VernierHandle* vh, MolAccumulator& mol_acc, MolAccumulator& internal_acc) {
    vh->side_out.reset();
    if (!std::exchange(vh->side_wanted, false)) return nullptr;
    auto store = std::make_unique<SideStore>();
    store->lay_out(vh->idx.genome.chroms);
    store->prefix = mol_acc.spill_prefix;
    store->limit = mol_acc.spill_threshold;
    mol_acc.with_side = internal_acc.with_side = true;
    return store;
}

struct SideRun {
    std::unique_ptr<SideStore> store;
    std::unique_ptr<SideAtlas> atlas;                         // the sinks refer to it
    std::unique_ptr<SideSink> mol, internal;
    std::vector<std::string> mol_names, internal_names;       // rows of the two, where they are joined later
    SideSink* mols() const { return mol.get(); }
    SideSink* reads() const { return internal.get(); }
};

static SideRun open_sidecar(const VernierIndex& idx, std::unique_ptr<SideStore> store, bool two) {
    SideRun run;
    if (!store) return run;
    run.store = std::move(store);
    run.atlas = std::make_unique<SideAtlas>();
    run.atlas->index_chains(run.store->chains);
    for (const auto& g : idx.gtf.genes)
        run.atlas->genes.push_back({run.store->first_bin[g.chrom_idx] * SideWord::BIN + (g.start - idx.genome.chroms[g.chrom_idx].offset), g.end > g.start ? g.end - g.start : 0, g.strand});
    const uint32_t n = static_cast<uint32_t>(idx.gtf.genes.size());
    run.mol = std::make_unique<SideSink>(*run.atlas, n);
    if (two) run.internal = std::make_unique<SideSink>(*run.atlas, n);
    return run;
}

// Reads outside of genes, as molecules: one for each barcode, UMI, chromosome and strand, at the end furthest along. Barcodes
// are corrected as those of the matrix were, and only its barcodes count. Reads without a UMI count one by one.
static void tally_outside(SideStore& store, const SideSink& sink, const MolAccumulator& acc, const std::vector<std::string>& names, int nt, SideOutput& out) {
    (void)nt;
    constexpr uint32_t NS = SideStore::SHARDS, PARTS = 256;
    U64Map moved, shifted, known;
    for (const auto& [a, b] : sink.moved) moved.put(a, b);
    for (const auto& [a, b] : sink.shifted) shifted.put(a, b);
    const auto packed = [&](const std::string& s, uint64_t& pk) {
        if (pack_dna_inline(s, pk)) return true;
        const auto it = acc.cb_fallback_map.find(s);
        if (it == acc.cb_fallback_map.end()) return false;
        pk = it->second;
        return true;
    };
    for (const auto& s : names) { uint64_t pk = 0; if (packed(s, pk)) known.put(pk, 1); }
    // False: not a barcode of the matrix.
    const auto correct = [&](OutsideRec& r) {
        if (r.cb_pk >> 63) { uint64_t pk = 0; if (!packed(store.cb_pool[size_t(r.cb_pk & ~(1ULL << 63))], pk)) return false; r.cb_pk = pk; }
        if (const uint64_t* b = shifted.find(r.cb_pk)) r.umi_pk = append_shifted_base(r.umi_pk, *b);
        if (const uint64_t* to = moved.find(r.cb_pk)) r.cb_pk = *to;
        return known.find(r.cb_pk) != nullptr;
    };
    const auto shard_of = [](uint64_t pk) { return uint32_t(q_mix64(pk)) & (NS - 1U); };
    const uint64_t bins = store.first_bin.back();
    std::vector<std::vector<OutsideRec>> in(size_t(NS) * NS);
    std::vector<std::vector<uint64_t>> keys(size_t(NS) * PARTS);
    std::exception_ptr err = nullptr;
    uint64_t n_reads = 0, n_mols = 0;
    #pragma omp parallel for num_threads(std::max(1, nt)) schedule(dynamic, 1)
    for (uint32_t s = 0; s < NS; ++s) try {                   // those that belong with another shard
        for (OutsideRec r : store.outside[s].take(false)) if (r.umi_pk != 0 && correct(r)) if (const uint32_t d = shard_of(r.cb_pk); d != s) in[size_t(d) * NS + s].push_back(r);
    } catch (...) {
        #pragma omp critical(vernier_outside_err)
        { if (!err) err = std::current_exception(); }
    }
    if (err) std::rethrow_exception(err);
    #pragma omp parallel for num_threads(std::max(1, nt)) schedule(dynamic, 1) reduction(+ : n_reads, n_mols)
    for (uint32_t d = 0; d < NS; ++d) try {
        const auto count = [&](uint64_t w) {
            const uint64_t b = SideWord::bin(w);
            keys[size_t(d) * PARTS + size_t(b * PARTS / bins)].push_back((b << 5) | (uint64_t(SideWord::strand(w)) << 3) | (uint64_t(SideWord::chain(w) & 1U) << 2) | (uint64_t(SideWord::tail(w)) << 1) | uint64_t(SideWord::shared(w)));
            ++n_mols;
        };
        std::vector<OutsideRec> v = store.outside[d].take(true);
        n_reads += v.size();
        size_t w = 0;
        for (size_t i = 0; i < v.size(); ++i) {
            OutsideRec r = v[i];
            if (r.umi_pk == 0) { count(r.word); continue; }
            if (correct(r) && shard_of(r.cb_pk) == d) v[w++] = r;
        }
        v.resize(w);
        for (uint32_t s = 0; s < NS; ++s) { auto& more = in[size_t(d) * NS + s]; v.insert(v.end(), more.begin(), more.end()); std::vector<OutsideRec>().swap(more); }
        const auto place = [](const OutsideRec& r) { return std::make_tuple(r.cb_pk, r.umi_pk, SideWord::strand(r.word), r.word >> 33, r.word); };
        std::sort(v.begin(), v.end(), [&](const OutsideRec& a, const OutsideRec& b) { return place(a) < place(b); });
        for (size_t i = 0, j; i < v.size(); i = j) {
            const uint64_t stop = store.first_bin[store.chrom_of(SideWord::bin(v[i].word)) + 1U];
            uint64_t best = v[i].word;
            for (j = i + 1; j < v.size() && v[j].cb_pk == v[i].cb_pk && v[j].umi_pk == v[i].umi_pk && SideWord::strand(v[j].word) == SideWord::strand(v[i].word) && SideWord::bin(v[j].word) < stop; ++j) {
                const uint64_t x = v[j].word;
                if (SideWord::shared(x) != SideWord::shared(best) ? SideWord::shared(best) : SideSink::further(x, best)) best = x;
            }
            count(best);
        }
    } catch (...) {
        #pragma omp critical(vernier_outside_err)
        { if (!err) err = std::current_exception(); }
    }
    if (err) std::rethrow_exception(err);
    out.outside_reads = n_reads; out.outside_molecules = n_mols;
    std::vector<std::vector<uint64_t>> k(PARTS);
    std::vector<std::vector<uint32_t>> c(PARTS);
    #pragma omp parallel for num_threads(std::max(1, nt)) schedule(dynamic, 1)
    for (uint32_t p = 0; p < PARTS; ++p) try {
        std::vector<uint64_t> all;
        for (uint32_t d = 0; d < NS; ++d) { auto& x = keys[size_t(d) * PARTS + p]; all.insert(all.end(), x.begin(), x.end()); std::vector<uint64_t>().swap(x); }
        std::sort(all.begin(), all.end());
        for (size_t i = 0, j; i < all.size(); i = j) { for (j = i + 1; j < all.size() && all[j] == all[i];) ++j; k[p].push_back(all[i]); c[p].push_back(uint32_t(std::min<size_t>(UINT32_MAX, j - i))); }
    } catch (...) {
        #pragma omp critical(vernier_outside_err)
        { if (!err) err = std::current_exception(); }
    }
    if (err) std::rethrow_exception(err);
    for (uint32_t p = 0; p < PARTS; ++p) { out.outside_keys.insert(out.outside_keys.end(), k[p].begin(), k[p].end()); out.outside_counts.insert(out.outside_counts.end(), c[p].begin(), c[p].end()); }
}

// `qr`: the finished matrix. Rows are those of the matrix, empty where a barcode has fewer than `min_umis` and is no cell.
static void close_sidecar(VernierHandle* vh, SideRun& run, const MolAccumulator& acc, const QuantResult& qr, int nt) {
    if (!run.store) return;
    auto out = std::make_unique<SideOutput>();
    const size_t n = qr.obs_names.size();
    out->has_umi = run.mol->has_umi;
    tally_outside(*run.store, *run.mol, acc, qr.obs_names, nt, *out);
    out->kept.assign(n, 1);
    if (!run.internal) for (size_t i = 0; i < n; ++i) out->kept[i] = double(qr.obs_umis[i]) >= vh->side_min_umis || qr.obs_p_cell[i] >= 0.5f;
    for (int part = 0; part < (run.internal ? 2 : 1); ++part) {
        SideSink& s = part ? *run.internal : *run.mol;
        std::unordered_map<std::string, int64_t> row;
        if (run.internal) { const auto& names = part ? run.internal_names : run.mol_names; for (size_t i = 0; i < names.size(); ++i) row[names[i]] = int64_t(i); }
        else if (s.ends.n() != n) throw std::runtime_error("Internal error: sidecar rows and matrix rows differ in number");
        std::vector<int64_t> from(n, -1);
        for (size_t i = 0; i < n; ++i) if (out->kept[i]) {
            if (!run.internal) from[i] = int64_t(i);
            else if (const auto it = row.find(qr.obs_names[i]); it != row.end()) from[i] = it->second;
        }
        s.select(from);
        out->parts.push_back({std::move(s.ends), std::move(s.links), std::move(s.unique), std::move(s.intron), s.placed, s.unplaced});
    }
    out->finish_junctions(*run.atlas);
    out->first_bin = run.store->first_bin;
    out->turn(vh->idx.gtf.genes.size(), nt);
    for (const auto& c : vh->idx.genome.chroms) out->chroms += c.name + '\t' + std::to_string(c.length) + '\n';
    std::ostringstream os;
    os << "{\"has_umi\":" << (out->has_umi ? "true" : "false") << ",\"parts\":" << out->parts.size() << ",\"n_obs\":" << n
       << ",\"bin\":" << SideWord::BIN << ",\"min_umis\":" << vh->side_min_umis
       << ",\"molecules_placed\":" << out->parts[0].placed << ",\"molecules_unplaced\":" << out->parts[0].unplaced
       << ",\"outside_reads\":" << out->outside_reads << ",\"outside_molecules\":" << out->outside_molecules << "}";
    vh->side_json = os.str();
    vh->side_out = std::move(out);
}

static std::string compute_index_sha256(const VernierIndex& idx) {
    Sha256 h;
    h.update_pod(idx.genome.total_len);
    uint64_t nc = static_cast<uint64_t>(idx.genome.chroms.size());
    h.update_pod(nc);
    for (const auto& c : idx.genome.chroms) {
        h.update_str(c.name);
        h.update_pod(c.length);
    }
    uint64_t ng = static_cast<uint64_t>(idx.gtf.genes.size());
    h.update_pod(ng);
    for (const auto& g : idx.gtf.genes) {
        h.update_str(g.gene_id);
        h.update_str(g.gene_name);
        h.update_pod(g.chrom_idx);
        h.update_pod(g.start);
        h.update_pod(g.end);
        h.update_pod(g.strand);
    }
    uint64_t nt = static_cast<uint64_t>(idx.gtf.transcripts.size());
    h.update_pod(nt);
    for (const auto& t : idx.gtf.transcripts) {
        h.update_str(t.tx_id);
        h.update_pod(t.gene_idx);
    }
    // The signature samples widely spaced elements. Fetch the very same
    // values from the open descriptor instead of faulting every surrounding
    // page into a mapping that may already have been released.
    const auto sample = [&]<class T>(const ArrayView<T>& v) {
        const uint64_t n = v.size();
        h.update_pod(n);
        if (!n) return;
        const auto add = [&](size_t i) {
            if (idx.mmap_fd < 0) { h.update_pod(v[i]); return; }
            const auto* p = reinterpret_cast<const uint8_t*>(v.data() + i);
            T value;
            if (!index_read(idx.mmap_fd, size_t(p - static_cast<const uint8_t*>(idx.mmap_base)), &value, sizeof(T)))
                throw std::runtime_error("Cannot read VERNIER index signature");
            h.update_pod(value);
        };
        const size_t step = std::max<size_t>(1, n / 4096);
        for (size_t i = 0; i < n; i += step) add(i);
        add(n - 1);
    };
    if (idx.v4) {
        h.update_pod(idx.v4->meta.n_keys);
        h.update_pod(idx.v4->meta.n_primary);
        h.update_pod(idx.v4->meta.n_hv_keys);
        h.update_pod(idx.v4->meta.n_hv_pos);
        const auto sample_ptr = [&]<class T>(const T* ptr, size_t n, bool in_mmap) {
            const uint64_t n64 = n;
            h.update_pod(n64);
            if (!n) return;
            const auto add = [&](size_t i) {
                if (!in_mmap || idx.mmap_fd < 0) { h.update_pod(ptr[i]); return; }
                const auto* p = reinterpret_cast<const uint8_t*>(ptr + i);
                T value;
                if (!index_read(idx.mmap_fd, size_t(p - static_cast<const uint8_t*>(idx.mmap_base)), &value, sizeof(T)))
                    throw std::runtime_error("Cannot read V4 index signature");
                h.update_pod(value);
            };
            const size_t step = std::max<size_t>(1, n / 4096);
            for (size_t i = 0; i < n; i += step) add(i);
            add(n - 1);
        };
        sample_ptr(idx.v4->present_orbits, idx.v4->present_words, true);
        sample_ptr(idx.hv_keys.data(), idx.hv_keys.size(), false);
        sample_ptr(idx.genome.bits.data(), idx.genome.bits.size(), true);
        return h.hex_digest();
    }
    sample(idx.bucket_start);
    sample(idx.fp_arr);
    sample(idx.postings32);
    sample(idx.postings64);
    return h.hex_digest();
}


static const char* set_err(VernierHandle* vh, const std::string& msg) {
    vh->last_json = std::string("{\"error\":\"") + json_escape(msg) + "\"}";
    return vh->last_json.c_str();
}

static void load_whitelist_file(const char* wl_path, std::unordered_set<std::string>& out) {
    out.clear();
    if (!wl_path || !wl_path[0]) return;
    std::ifstream f(wl_path);
    if (!f) throw std::runtime_error("Cannot open whitelist file: " + std::string(wl_path));
    std::string line;
    while (std::getline(f, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (!line.empty()) {
            for (char& c : line) c = canon_read_base(c);
            out.insert(line);
        }
    }
}

#if defined(__GLIBC__)
static inline void vernier_pin_glibc_mmap_threshold() {
    // Prevent glibc's dynamic M_MMAP_THRESHOLD ratchet (128 KiB -> 32 MiB) from pinning
    // transient probe/mapping buffers on non-main worker arenas instead of munmap()-ing them.
    static const int pinned = mallopt(M_MMAP_THRESHOLD, 128 * 1024);
    (void)pinned;
}
#else
static inline void vernier_pin_glibc_mmap_threshold() {}
#endif

extern "C" {

void* vernier_create() { return new VernierHandle(); }
void vernier_destroy(void* h) { delete static_cast<VernierHandle*>(h); }

const char* vernier_last_error(void* h) {
    return h ? static_cast<VernierHandle*>(h)->last_error.c_str() : "";
}

int vernier_build(void* h, const char* fasta, const char* gtf, int n_threads) {
    vernier_pin_glibc_mmap_threshold();
    auto* vh = static_cast<VernierHandle*>(h);
    vh->last_error.clear();
    vh->n_threads = std::max(0, n_threads);
    try { vh->idx.build(fasta, gtf, n_threads, true); return 0; }
    catch (const std::exception& e) { vh->last_error = e.what(); std::cerr << "[VERNIER ERROR] " << e.what() << std::endl; return -1; }
}

int vernier_save(void* h, const char* path) {
    auto* vh = static_cast<VernierHandle*>(h);
    vh->last_error.clear();
    try { auto& idx = vh->idx; if (!idx.private_image) idx.ready(vh->n_threads); idx.save(path, vh->n_threads); return 0; }
    catch (const std::exception& e) { vh->last_error = e.what(); std::cerr << "[VERNIER ERROR] " << e.what() << std::endl; return -1; }
}

void vernier_set_version(const char* ver) {
    if (ver && ver[0]) g_vernier_pkg_version = ver;
}

int vernier_load_ex(void* h, const char* path, int n_threads) {
    vernier_pin_glibc_mmap_threshold();
    auto* vh = static_cast<VernierHandle*>(h);
    vh->last_error.clear();
    const int nt = (n_threads > 0) ? vernier_thread_plan(n_threads, false).nt_work : 0;
    vh->n_threads = nt;
    try { vh->idx.load(path, false, nt); return 0; }
    catch (const std::exception& e) { vh->last_error = e.what(); std::cerr << "[VERNIER ERROR] " << e.what() << std::endl; return -1; }
}

int vernier_load(void* h, const char* path) {
    return vernier_load_ex(h, path, 0);
}

const char* vernier_stats_json(void* h) {
    auto* vh = static_cast<VernierHandle*>(h);
    try {
        const auto& idx = vh->idx;
        std::ostringstream os;
        os << "{\"k\":" << idx.k << ",\"s\":" << idx.s << ",\"t\":" << idx.t
           << ",\"bkt_mask\":" << idx.bkt_mask
           << ",\"use_64bit_pos\":" << (idx.use_64bit_pos ? "true" : "false")
           << ",\"genome_bp\":" << idx.genome.total_len
           << ",\"n_chroms\":" << idx.genome.chroms.size()
           << ",\"n_genes\":" << idx.gtf.genes.size()
           << ",\"n_transcripts\":" << idx.gtf.transcripts.size()
           << ",\"n_splice_edges\":" << idx.gtf.edges.size()
           << ",\"n_unique_syncmers\":" << idx.unique_syncmer_count()
           << ",\"n_postings\":" << idx.num_postings()
           << ",\"p99_intron\":" << idx.gtf.p99_intron
           << ",\"mem_bytes\":" << idx.mem_bytes()
           << ",\"build_sec\":" << idx.build_sec << "}";
        vh->last_json = os.str();
        return vh->last_json.c_str();
    } catch (const std::exception& e) { return set_err(vh, e.what()); }
}

const char* vernier_get_genes_blob(void* h) {
    auto* vh = static_cast<VernierHandle*>(h);
    vh->last_genes_blob.clear();
    vh->last_genes_blob.reserve(vh->idx.gtf.genes.size() * 48);
    for (const auto& g : vh->idx.gtf.genes) {
        vh->last_genes_blob += g.gene_id; vh->last_genes_blob.push_back('\t');
        vh->last_genes_blob += g.gene_name; vh->last_genes_blob.push_back('\t');
        vh->last_genes_blob += vh->idx.genome.chroms[g.chrom_idx].name; vh->last_genes_blob.push_back('\t');
        vh->last_genes_blob += (g.strand < 0 ? "-1\n" : "1\n");
    }
    return vh->last_genes_blob.c_str();
}

const char* vernier_get_txs_blob(void* h) {
    auto* vh = static_cast<VernierHandle*>(h);
    vh->last_txs_blob.clear();
    vh->last_txs_blob.reserve(vh->idx.gtf.transcripts.size() * 24);
    for (const auto& tr : vh->idx.gtf.transcripts) {
        vh->last_txs_blob += tr.tx_id; vh->last_txs_blob.push_back('\n');
    }
    return vh->last_txs_blob.c_str();
}

int vernier_export_gene_meta(void* h, const char* out_genes_tsv, const char* out_txs_tsv) {
    try {
        auto* vh = static_cast<VernierHandle*>(h);
        {
            std::ofstream fg(out_genes_tsv);
            if (!fg) return -1;
            for (size_t i = 0; i < vh->idx.gtf.genes.size(); ++i) {
                const auto& g = vh->idx.gtf.genes[i];
                fg << i << '\t' << g.gene_id << '\t' << g.gene_name << '\t'
                   << vh->idx.genome.chroms[g.chrom_idx].name << '\t' << int(g.strand) << '\n';
            }
        }
        if (out_txs_tsv && out_txs_tsv[0]) {
            std::ofstream ft(out_txs_tsv);
            if (!ft) return -1;
            for (size_t i = 0; i < vh->idx.gtf.transcripts.size(); ++i) {
                const auto& tr = vh->idx.gtf.transcripts[i];
                ft << i << '\t' << tr.tx_id << '\t' << tr.gene_idx << '\n';
            }
        }
        return 0;
    } catch (...) { return -1; }
}

int vernier_get_gpu_ptrs(
    void* h,
    const uint64_t** bits_ptr, uint64_t* bits_len,
    const uint32_t** bkt_ptr, uint64_t* bkt_len,
    const uint8_t** fp_ptr, uint64_t* fp_len,
    const uint32_t** poff_ptr, uint64_t* poff_len,
    const uint32_t** post_ptr, uint64_t* post_len,
    int* k_out, int* s_out, int* t_out, uint32_t* bkt_mask_out,
    int* use_64bit_out
) {
    auto* vh = static_cast<VernierHandle*>(h);
    try {
        vh->idx.ensure_dense_csr(vh->n_threads);
        auto& idx = vh->idx;
        *bits_ptr = idx.genome.bits.data(); *bits_len = idx.genome.bits.size();
        *bkt_ptr = idx.bucket_start.data(); *bkt_len = idx.bucket_start.size();
        *fp_ptr = idx.fp_arr.data(); *fp_len = idx.fp_arr.size();
        *poff_ptr = idx.post_off.data(); *poff_len = idx.post_off.size();
        *post_ptr = idx.postings32.data(); *post_len = idx.postings32.size();
        *k_out = idx.k; *s_out = idx.s; *t_out = idx.t; *bkt_mask_out = idx.bkt_mask;
        if (use_64bit_out) *use_64bit_out = idx.use_64bit_pos ? 1 : 0;
        return 0;
    } catch (const std::exception& e) {
        vh->last_error = e.what();
        std::cerr << "[VERNIER ERROR] " << e.what() << std::endl;
        *bits_ptr = nullptr; *bits_len = 0; *bkt_ptr = nullptr; *bkt_len = 0;
        *fp_ptr = nullptr; *fp_len = 0; *poff_ptr = nullptr; *poff_len = 0;
        *post_ptr = nullptr; *post_len = 0;
        *k_out = 0; *s_out = 0; *t_out = 0; *bkt_mask_out = 0;
        if (use_64bit_out) *use_64bit_out = 0;
        return -1;
    }
}

int vernier_cpu_lookup_kmers(void* h, const uint64_t* kmers, uint64_t n, uint32_t* po_out, uint32_t* cnt_out) {
    auto* vh = static_cast<VernierHandle*>(h);
    try {
        vh->idx.ensure_dense_csr(vh->n_threads);
        const auto& idx = vh->idx;
        [[maybe_unused]] const int nt = vh->n_threads > 0 ? vh->n_threads : omp_get_max_threads();
        #pragma omp parallel for num_threads(nt) schedule(static)
        for (uint64_t i = 0; i < n; ++i) {
            uint64_t po = 0; uint32_t cnt = 0;
            if (idx.lookup(kmers[i], po, cnt)) { po_out[i] = static_cast<uint32_t>(po); cnt_out[i] = cnt; }
            else { po_out[i] = 0xFFFFFFFFU; cnt_out[i] = 0; }
        }
        return 0;
    } catch (const std::exception& e) {
        vh->last_error = e.what();
        std::cerr << "[VERNIER ERROR] " << e.what() << std::endl;
        for (uint64_t i = 0; i < n; ++i) { po_out[i] = 0xFFFFFFFFU; cnt_out[i] = 0; }
        return -1;
    }
}

double vernier_probe_fastq_mappability(void* h, const char* fq_path, int max_reads) {
    try {
        auto* vh = static_cast<VernierHandle*>(h);
        const int nt = vh->n_threads > 0 ? vh->n_threads : omp_get_max_threads();
        vh->idx.ready(nt);
        const auto& idx = vh->idx;
        GzFastqReader fr(fq_path);
        std::vector<std::string> seqs; seqs.reserve(max_reads);
        std::string id, s, q;
        while (int(seqs.size()) < max_reads && fr.next_read(id, s, q)) {
            if (s.size() >= size_t(idx.k)) seqs.push_back(std::move(s));
        }
        if (seqs.empty()) return 0.0;
        VernierIndex::Projection probe(idx);
        if (idx.v4) {
            probe.begin(nt);
            for (const auto& sq : seqs) probe.observe_raw_only(sq);
            probe.build(nt);
        }
        uint64_t hits = 0;
        #pragma omp parallel for num_threads(nt) reduction(+:hits)
        for (size_t i = 0; i < seqs.size(); ++i) {
            ColdLists cold;
            bool ok = false;
            std::string rc_s = revcomp(seqs[i]);
            for (int d = 0; d < 2 && !ok; ++d) {
                const std::string& qs = (d == 0) ? seqs[i] : rc_s;
                std::vector<uint8_t> qb(qs.size());
                for (size_t j = 0; j < qs.size(); ++j) qb[j] = base2bit(qs[j]);
                std::vector<std::pair<uint32_t, uint64_t>> syncs;
                idx.extract_syncmers(qb.data(), static_cast<uint32_t>(qs.size()), syncs);
                std::vector<int64_t> diags;
                for (auto& [qp, km] : syncs) {
                    PostingList list;
                    if (idx.v4) {
                        PostingList both[2]{};
                        probe.lookup(km, VernierIndex::rc_kmer_bits(km, idx.k), cold, both);
                        list = both[0];
                    } else if (idx.mmap_fd >= 0) {
                        cold.used = 0;
                        PostingList both[2]{};
                        probe.cold(km, VernierIndex::rc_kmer_bits(km, idx.k), cold, both);
                        list = both[0];
                    } else {
                        uint64_t po = 0; uint32_t cnt = 0;
                        if (idx.lookup(km, po, cnt)) list = idx.posting_data(po, cnt);
                    }
                    if (list.count <= 32) {
                        for (uint32_t j = 0; j < list.count; ++j) {
                            int64_t dg = int64_t(list[j]) - int64_t(qp);
                            for (int64_t prev : diags) { if (std::abs(dg - prev) <= 4) { ok = true; break; } }
                            if (ok) break;
                            if (diags.size() < 64) diags.push_back(dg);
                        }
                    }
                    if (ok) break;
                }
            }
            if (ok) hits++;
        }
        probe.check();
        return double(hits) / double(seqs.size());
    } catch (...) { return -1.0; }
}

// How the reads of a library name cell and molecule, from a pilot of whole spots: one a line, its reads separated by tabs.
char* vernier_read_layout(const char* spots, int cut, int n_threads) {
    try {
        std::vector<std::vector<std::string>> reads;
        for (const char* p = spots; p && *p;) {
            const char* e = std::strchr(p, '\n'); if (!e) e = p + std::strlen(p);
            size_t k = 0;
            for (const char* a = p; ; ++k) {
                const char* b = std::find(a, e, '\t');
                if (k == reads.size()) reads.emplace_back(k ? reads[0].size() - 1 : 0);
                reads[k].emplace_back(a, b);
                if (b == e) break;
                a = b + 1;
            }
            for (++k; k < reads.size(); ++k) reads[k].emplace_back();
            p = *e ? e + 1 : e;
        }
        const int nt_lay = (n_threads > 0) ? vernier_thread_plan(n_threads, false).nt_work : std::max(1, omp_get_max_threads());
        return dup_cstr(read_pilot(reads, nt_lay, cut != 0).json());
    } catch (const std::exception& e) { return dup_cstr(std::string("{\"error\":\"") + json_escape(e.what()) + "\"}"); }
}

const char* vernier_align_fastq(
    void* h, const char* fq_path, const char* out_tsv,
    int protocol_strand, uint64_t max_reads, int n_threads
) {
    auto* vh = static_cast<VernierHandle*>(h);
    try {
        vh->idx.ready(n_threads);
        const auto& idx = vh->idx;
        if (!idx.is_loaded()) throw std::runtime_error("VERNIER index is not loaded or built");
        int nt = (n_threads > 0) ? n_threads : omp_get_max_threads(); (void)nt;
        GzFastqReader fr(fq_path);
        std::vector<std::tuple<std::string, std::string, std::string>> reads;
        std::string id, s, q;
        MinHashPilot mhp(1000), many(15000);
        while (fr.next_read(id, s, q)) {
            if (s.size() >= 20) { mhp.consider(s, q); many.consider(s, q); }
            reads.emplace_back(std::move(id), std::move(s), std::move(q));
            if (max_reads > 0 && reads.size() >= max_reads) break;
        }
        std::vector<std::string> pilot_q;
        auto pilot = mhp.extract(&pilot_q);
        std::unique_ptr<VernierIndex::Projection> proj;
        if (idx.v4) {
            proj = std::make_unique<VernierIndex::Projection>(idx);
            proj->begin(nt, {}, true);
            #pragma omp parallel for num_threads(nt) schedule(static)
            for (size_t i = 0; i < reads.size(); ++i) proj->observe(std::get<1>(reads[i]), size_t(omp_get_thread_num()));
            proj->observe_calibration_set(pilot);
            proj->build(nt);
        }
        PilotCalibration cal = run_pilot_calibration(pilot, idx, static_cast<int8_t>(protocol_strand), nt, true, nullptr, proj.get());

        double t0 = omp_get_wtime();
        QualityContrast contrast;
        for (const auto& rd : reads) { contrast.see(std::get<2>(rd).data(), std::get<2>(rd).size()); if (contrast.varies) break; }
        if (!contrast.varies) pilot = many.extract(&pilot_q);              // whether differences recur takes more reads
        contrast.decide(pilot, pilot_q, idx, cal, nt, proj.get());
        std::vector<AlignmentResult> res(reads.size());
        std::vector<uint16_t> evidence(reads.size(), SourceTest::Evidence{}.bits());
        #pragma omp parallel for num_threads(nt) schedule(dynamic, 16)
        for (size_t i = 0; i < reads.size(); ++i) {
            const auto& seq = std::get<1>(reads[i]);
            auto r = align_read_fast(seq, idx, cal.sm, cal.inferred_strand, true, true, -1e18, false, proj.get());
            apply_null_gate(seq, r, idx, cal, proj.get());
            const std::string& ql = std::get<2>(reads[i]);
            if (r.mapped) evidence[i] = (source_evidence(seq, ql.size() == seq.size() ? ql.data() : nullptr, contrast.flat_q, *contrast.test, r, idx, cal, cal.inferred_strand, proj.get())).bits();
            res[i] = std::move(r);
        }
        // The file is taken as one sample: how much of it comes from elsewhere is learned from its own reads.
        uint64_t n_unlike = 0;
        {
            const uint32_t none = uint32_t(idx.gtf.genes.size());          // reads outside genes are judged as one more gene
            auto gene_of = [&](const AlignmentResult& r) { return r.gene_hits.empty() ? none : r.gene_hits[size_t(std::max_element(r.gene_weight_q8.begin(), r.gene_weight_q8.end()) - r.gene_weight_q8.begin())]; };
            std::map<std::pair<uint32_t, uint16_t>, double> count;
            for (size_t i = 0; i < res.size(); ++i) if (SourceTest::Evidence::from(evidence[i]).asked()) count[{gene_of(res[i]), evidence[i]}] += 1.0;
            std::vector<SourceTest::Seen> seen;
            for (const auto& [k, c] : count) seen.push_back({k.first, k.second, c});
            const std::vector<float> allele = SourceTest::learn_alleles(seen, size_t(none) + 1);
            std::vector<std::pair<uint16_t, float>> sample;
            for (size_t i = 0; i < res.size(); ++i) sample.push_back({evidence[i], allele[gene_of(res[i])]});
            const double share = SourceTest::foreign_share(sample);
            for (size_t i = 0; i < res.size(); ++i) if (!SourceTest::kept(evidence[i], sample[i].second, share)) { res[i] = AlignmentResult{}; n_unlike++; }
        }
        double elapsed = omp_get_wtime() - t0;

        std::ofstream fout(out_tsv);
        if (!fout) throw std::runtime_error("Cannot open output TSV: " + std::string(out_tsv));
        uint64_t mapped = 0;
        for (size_t i = 0; i < reads.size(); ++i) {
            const auto& r = res[i];
            if (r.mapped) mapped++;
            fout << std::get<0>(reads[i]) << '\t' << (r.mapped ? 1 : 0) << '\t';
            if (!r.mapped) { fout << "*\t0\t0\t*\t0\t*\t*\t1.0\t2\t0\t*\t0\t\n"; continue; }
            fout << idx.genome.chroms[r.chrom_idx].name << '\t' << r.ref_start << '\t' << r.ref_end << '\t';
            if (r.gene_hits.empty()) fout << "*";
            else for (size_t j = 0; j < r.gene_hits.size(); ++j) { if (j) fout << ','; fout << idx.gtf.genes[r.gene_hits[j]].gene_id; }
            fout << '\t' << r.score << '\t';
            if (r.junctions.empty()) fout << "*";
            else for (size_t j = 0; j < r.junctions.size(); ++j) { if (j) fout << ','; fout << r.junctions[j].first << '-' << r.junctions[j].second; }
            uint64_t e_m = 0, e_mm = 0, e_io = 0, e_ib = 0, e_do = 0, e_db = 0;
            count_cigar_errors(r.is_rc ? revcomp(std::get<1>(reads[i])) : std::get<1>(reads[i]), r, idx.genome, e_m, e_mm, e_io, e_ib, e_do, e_db);
            fout << '\t' << format_cigar(r.cigar) << '\t' << r.pep << '\t' << int(r.splice_status) << '\t' << (e_mm + e_ib + e_db);
            // What each read base did, in read order: = match, X mismatch, I inserted, S clipped, n not comparable.
            const std::string& fw = std::get<1>(reads[i]);
            const std::string qa = r.is_rc ? revcomp(fw) : fw;
            std::string st(qa.size(), 'S');
            size_t qp = 0; uint64_t rp = idx.genome.chroms[r.chrom_idx].offset + r.ref_start;
            for (const auto& [len, op] : r.cigar) for (int k = 0; k < len; ++k) {
                if (op == 'N' || op == 'D') { rp += uint64_t(op == 'N' ? len : 1); if (op == 'N') break; continue; }
                if (qp >= st.size()) break;
                if (op == 'I') st[qp] = 'I';
                else if (op == 'M') { const uint8_t a = base2bit(qa[qp]), b = idx.genome.get_base_safe(rp++); st[qp] = (a > 3 || b > 3) ? 'n' : (a == b ? '=' : 'X'); }
                ++qp;
            }
            if (r.is_rc) std::reverse(st.begin(), st.end());
            fout << '\t' << st << '\t' << e_do << '\t';
            for (size_t w = 0; w < r.gene_weight_q8.size(); ++w) fout << (w ? "," : "") << int(r.gene_weight_q8[w]);
            fout << '\n';
        }
        std::ostringstream os;
        os << "{\"n_reads\":" << reads.size() << ",\"n_mapped\":" << mapped << ",\"n_unlike_genome\":" << n_unlike << ",\"quality_informative\":" << (contrast.varies ? "true" : "false") << ",\"quality_excess\":" << contrast.test->excess()
           << ",\"elapsed_sec\":" << elapsed << ",\"reads_per_sec\":" << (reads.size() / std::max(1e-6, elapsed))
           << ",\"inferred_strand\":" << int(cal.inferred_strand) << ",\"est_err_rate\":" << cal.est_err_rate << "}";
        vh->last_json = os.str();
        return vh->last_json.c_str();
    } catch (const std::exception& e) { return set_err(vh, e.what()); }
}


static inline std::vector<std::string> split_keep_empty(const std::string& s, char delim) {
    std::vector<std::string> out;
    size_t start = 0;
    while (true) {
        size_t p = s.find(delim, start);
        if (p == std::string::npos) { out.push_back(s.substr(start)); break; }
        out.push_back(s.substr(start, p - start));
        start = p + 1;
    }
    return out;
}

static inline bool match_ss3_prefix(
    const std::string& s,
    const std::string& tag,
    int umi_len,
    const std::string& spacer
) {
    const size_t tl = tag.size(), sl = spacer.size();
    const size_t min_tot = tl + static_cast<size_t>(umi_len) + sl + 20;
    if (tl < 4 || umi_len <= 0 || s.size() < min_tot) return false;
    int mm_t = 0;
    for (size_t i = 0; i < tl; ++i) {
        if (s[i] != tag[i] && ++mm_t > 1) return false;
    }
    const int max_mm_s = (sl >= 3) ? 1 : 0;
    int mm_s = 0;
    const size_t sp_off = tl + static_cast<size_t>(umi_len);
    for (size_t i = 0; i < sl; ++i) {
        if (s[sp_off + i] != spacer[i] && ++mm_s > max_mm_s) return false;
    }
    return true;
}

static inline void merge_ss3_quant_results(
    QuantResult& qr_umi,
    const QuantResult& qr_int,
    const QuantResult* qr_iso_full,
    uint32_t n_genes,
    uint32_t n_txs
) {
    std::vector<std::string> all_obs = qr_umi.obs_names;
    std::unordered_set<std::string> seen(all_obs.begin(), all_obs.end());
    for (const auto& s : qr_int.obs_names) {
        if (seen.insert(s).second) all_obs.push_back(s);
    }
    std::sort(all_obs.begin(), all_obs.end());
    std::unordered_map<std::string, uint32_t> u_map, i_map, f_map;
    for (uint32_t i = 0; i < qr_umi.obs_names.size(); ++i) u_map[qr_umi.obs_names[i]] = i;
    for (uint32_t i = 0; i < qr_int.obs_names.size(); ++i) i_map[qr_int.obs_names[i]] = i;
    if (qr_iso_full) {
        for (uint32_t i = 0; i < qr_iso_full->obs_names.size(); ++i) f_map[qr_iso_full->obs_names[i]] = i;
    }

    auto reindex_csr = [&](const CSRMatrix& src, const std::unordered_map<std::string, uint32_t>& rmap, uint32_t nc) -> CSRMatrix {
        CSRMatrix out;
        out.n_rows = static_cast<uint32_t>(all_obs.size());
        out.n_cols = nc;
        out.indptr.assign(all_obs.size() + 1, 0);
        for (size_t r = 0; r < all_obs.size(); ++r) {
            auto it = rmap.find(all_obs[r]);
            if (it != rmap.end() && it->second < src.n_rows) {
                int64_t a = src.indptr[it->second], b = src.indptr[it->second + 1];
                for (int64_t k = a; k < b; ++k) {
                    out.indices.push_back(src.indices[k]);
                    out.data.push_back(src.data[k]);
                }
            }
            out.indptr[r + 1] = static_cast<int64_t>(out.data.size());
        }
        return out;
    };

    QuantResult merged;
    merged.obs_names = all_obs;
    merged.obs_reads.assign(all_obs.size(), 0);
    merged.obs_umis.assign(all_obs.size(), 0.0f);
    merged.obs_genes.assign(all_obs.size(), 0);
    merged.obs_pep.assign(all_obs.size(), 0.0f);
    merged.obs_p_cell.assign(all_obs.size(), 0.0f);
    merged.obs_is_cell.assign(all_obs.size(), 0);
    for (size_t r = 0; r < all_obs.size(); ++r) {
        auto iu = u_map.find(all_obs[r]);
        auto ii = i_map.find(all_obs[r]);
        if (iu != u_map.end()) {
            merged.obs_reads[r] += qr_umi.obs_reads[iu->second];
            merged.obs_umis[r] = qr_umi.obs_umis[iu->second];
            merged.obs_genes[r] = qr_umi.obs_genes[iu->second];
            merged.obs_pep[r] = qr_umi.obs_pep[iu->second];
            merged.obs_p_cell[r] = qr_umi.obs_p_cell[iu->second];
            merged.obs_is_cell[r] = qr_umi.obs_is_cell[iu->second];
        }
        if (ii != i_map.end()) {
            merged.obs_reads[r] += qr_int.obs_reads[ii->second];
        }
    }
    merged.X_tot = reindex_csr(qr_umi.X_tot, u_map, n_genes);
    merged.X_spl = reindex_csr(qr_umi.X_spl, u_map, n_genes);
    merged.X_uns = reindex_csr(qr_umi.X_uns, u_map, n_genes);
    merged.X_amb = reindex_csr(qr_umi.X_amb, u_map, n_genes);
    merged.X_internal = reindex_csr(qr_int.X_tot, i_map, n_genes);
    if (qr_iso_full) {
        merged.X_iso = reindex_csr(qr_iso_full->X_iso, f_map, n_txs);
    } else {
        merged.X_iso.n_rows = static_cast<uint32_t>(all_obs.size());
        merged.X_iso.n_cols = n_txs;
        merged.X_iso.indptr.assign(all_obs.size() + 1, 0);
    }
    merged.n_cells_called = qr_umi.n_cells_called;
    merged.quant_sec = qr_umi.quant_sec + qr_int.quant_sec + (qr_iso_full ? qr_iso_full->quant_sec : 0.0);
    merged.umi_m_eff = qr_umi.umi_m_eff;
    merged.n_oversaturated_entries = qr_umi.n_oversaturated_entries;
    merged.n_oligo_barcodes_filtered = qr_umi.n_oligo_barcodes_filtered;
    merged.n_short_barcodes_merged = qr_umi.n_short_barcodes_merged;
    merged.used_disk_spill = qr_umi.used_disk_spill || qr_int.used_disk_spill;
    for (int k = 0; k < 3; ++k) merged.unlike[k] = qr_umi.unlike[k];
    merged.unlike_cells = std::max(qr_umi.unlike_cells, qr_int.unlike_cells);
    qr_umi = std::move(merged);
}

const char* vernier_map_and_quantify_paired_ex(
    void* h,
    const char* r1_list_semi,
    const char* r2_list_semi,
    int cb_stream,
    const char* cb_spans_str,
    const char* umi_span_str,
    const char* anchor_spec_cstr,
    const char* whitelist_path,
    int protocol_strand,
    uint64_t max_reads,
    int n_threads,
    const char* out_sam_path,
    int compute_isoforms,
    uint64_t spot_start,
    uint64_t spot_end,
    const char* emit_shard_path,
    const char* layout_json_cstr,
    const char* source_id_cstr,
    const char* segments_cstr
);

const char* vernier_map_and_quantify_paired(
    void* h,
    const char* r1_list_semi,
    const char* r2_list_semi,
    int cb_stream,
    const char* cb_spans_str,
    const char* umi_span_str,
    const char* anchor_spec_cstr,
    const char* whitelist_path,
    int protocol_strand,
    uint64_t max_reads,
    int n_threads,
    const char* out_sam_path,
    int compute_isoforms
) {
    return vernier_map_and_quantify_paired_ex(
        h, r1_list_semi, r2_list_semi, cb_stream, cb_spans_str, umi_span_str, anchor_spec_cstr, whitelist_path, protocol_strand, max_reads, n_threads, out_sam_path, compute_isoforms,
        0ULL, 0ULL, nullptr, nullptr, nullptr, nullptr
    );
}

const char* vernier_map_and_quantify_long(
    void* h,
    const char* fq_list_semi,
    const char* anchor_cstr,
    int cb_len,
    int umi_len,
    const char* whitelist_path,
    int protocol_strand,
    uint64_t max_reads,
    int n_threads,
    int compute_isoforms,
    const char* out_sam_path
) {
    auto* vh = static_cast<VernierHandle*>(h);
    try {
        vh->idx.ready(n_threads);
        const auto& idx = vh->idx;
        if (!idx.is_loaded()) throw std::runtime_error("VERNIER index is not loaded or built");
        int nt = (n_threads > 0) ? n_threads : omp_get_max_threads(); (void)nt;
        auto fq_paths = split_str(fq_list_semi ? fq_list_semi : "", ';');
        if (fq_paths.empty()) throw std::runtime_error("fq_paths must be non-empty");
        for (const auto& fp : fq_paths) {
            if (is_non_seekable_path(fp)) {
                throw std::runtime_error(
                    "Non-seekable FASTQ stream ('" + fp + "') is not supported on the two-pass long-read path; "
                    "pass a regular file path instead.");
            }
        }
        std::string anchor_seq = anchor_cstr ? anchor_cstr : "";
        std::string term_seq;
        bool is_ss3_se = false;
        if (anchor_seq.rfind("__SS3_SE__:", 0) == 0) {
            auto sparts = split_keep_empty(anchor_seq, ':');
            if (sparts.size() == 4) {
                is_ss3_se = true;
                anchor_seq = sparts[1];
                umi_len = std::stoi(sparts[2]);
                term_seq = sparts[3];
            }
        } else {
            size_t pipe_p = anchor_seq.find('|');
            if (pipe_p != std::string::npos) {
                term_seq = anchor_seq.substr(pipe_p + 1);
                anchor_seq = anchor_seq.substr(0, pipe_p);
            }
        }
        std::string core_anc = (anchor_seq.size() >= 10) ? anchor_seq.substr(1, 8) : "";
        std::string core_anc2 = (anchor_seq.size() >= 16) ? anchor_seq.substr(anchor_seq.size() - 9, 8) : "";
        std::unordered_set<std::string> wl;
        load_whitelist_file(whitelist_path, wl);

        auto find_anc_fuzzy = [&](const std::string& str, size_t start_pos) -> size_t {
            size_t best = str.find(anchor_seq, start_pos);
            if (!core_anc.empty()) {
                size_t pc = str.find(core_anc, start_pos + 1);
                if (pc != std::string::npos && pc >= 1 && (pc - 1) < best) best = pc - 1;
            }
            if (!core_anc2.empty() && anchor_seq.size() >= 16) {
                size_t off2 = anchor_seq.size() - 9;
                size_t pc2 = str.find(core_anc2, start_pos + off2);
                if (pc2 != std::string::npos && pc2 >= off2 && (pc2 - off2) < best) best = pc2 - off2;
            }
            return best;
        };

        const bool write_sam = (out_sam_path && out_sam_path[0] != '\0');
        SamStageFile sam_stage;
        if (write_sam) sam_stage.open_for_write(out_sam_path);
        struct SegRec { std::string cb, umi, cdna; bool is_internal = false; int8_t read_strand = 99; std::string qual = {}; uint16_t evidence = SourceTest::Evidence{}.bits(); std::string qname = {}; };
        auto extract_segments = [&](const std::string& s, const std::string& q, std::vector<SegRec>& dst, bool& saw_anchor) -> bool {
            bool found_any = false;
            saw_anchor = false;
            std::string rc_s;
            for (int ori = 0; ori < 2 && !found_any; ++ori) {
                const std::string& cur = (ori == 0) ? s : (rc_s = revcomp(s));
                size_t pos = 0;
                while (pos + anchor_seq.size() + size_t(cb_len) + size_t(umi_len) + 30 <= cur.size()) {
                    size_t idx_a = find_anc_fuzzy(cur, pos);
                    if (idx_a == std::string::npos) break;
                    saw_anchor = true;
                    size_t tech_s = idx_a + anchor_seq.size();
                    if (tech_s + size_t(cb_len) + size_t(umi_len) + 25 > cur.size()) break;

                    std::string cb = cur.substr(tech_s, size_t(cb_len));
                    std::string umi = (umi_len > 0) ? cur.substr(tech_s + size_t(cb_len), size_t(umi_len)) : "";
                    std::string umi_q;
                    if (umi_len > 0 && q.size() == cur.size()) {
                        if (ori == 0) umi_q = q.substr(tech_s + size_t(cb_len), size_t(umi_len));
                        else {
                            umi_q = q.substr(cur.size() - (tech_s + size_t(cb_len + umi_len)), size_t(umi_len));
                            std::reverse(umi_q.begin(), umi_q.end());
                        }
                    }
                    size_t cdna_s = tech_s + size_t(cb_len + umi_len);
                    size_t search_hi = std::min(cur.size(), cdna_s + 25);
                    if (!term_seq.empty()) {
                        std::string tcore = (term_seq.size() >= 8) ? term_seq.substr(0, 8) : term_seq;
                        size_t tp = cur.find(tcore, cdna_s);
                        if (tp != std::string::npos && tp < search_hi) cdna_s = std::min(cur.size(), tp + term_seq.size());
                    } else {
                        size_t pt = std::string::npos;
                        size_t run_t = 0;
                        for (size_t pi = cdna_s; pi < std::min(cur.size(), search_hi + 6); ++pi) {
                            char ch = cur[pi];
                            if (ch == 'T' || ch == 't' || ch == 'U' || ch == 'u') {
                                if (++run_t == 6) {
                                    size_t st_p = pi - 5;
                                    if (st_p < search_hi) pt = st_p;
                                    break;
                                }
                            } else run_t = 0;
                        }
                        if (pt != std::string::npos) {
                            cdna_s = pt + 6;
                            while (cdna_s < cur.size() && (cur[cdna_s] == 'T' || cur[cdna_s] == 't' || cur[cdna_s] == 'U' || cur[cdna_s] == 'u')) cdna_s++;
                        }
                    }
                    size_t next_a = find_anc_fuzzy(cur, cdna_s + 50);
                    size_t cdna_e = (next_a != std::string::npos) ? next_a : cur.size();
                    if (cdna_e > cdna_s + 30 && cb_has_valid_bases(cb) && umi_is_valid(umi, umi_q)) {
                        dst.push_back({std::move(cb), std::move(umi), cur.substr(cdna_s, cdna_e - cdna_s)});
                        if (q.size() == cur.size()) {
                            std::string& cq = dst.back().qual;
                            cq = (ori == 0) ? q.substr(cdna_s, cdna_e - cdna_s) : q.substr(cur.size() - cdna_e, cdna_e - cdna_s);
                            if (ori) std::reverse(cq.begin(), cq.end());
                        }
                        found_any = true;
                    }
                    pos = (next_a != std::string::npos) ? next_a : cur.size();
                }
            }
            return found_any;
        };

        // Calibrate strand & error model on EXTRACTED ORIENTED cDNA SEGMENTS when barcoded!
        std::unique_ptr<VernierIndex::Projection> se_proj;
        if (idx.v4) {
            se_proj = std::make_unique<VernierIndex::Projection>(idx);
            se_proj->begin(nt, {}, true);
        }
        MinHashPilot mhp(1000);
        {
            uint64_t seen = 0;
            std::vector<SegRec> p_segs;
            for (const auto& fp : fq_paths) {
                GzFastqReader f(fp);
                std::string id, s, q;
                while (f.next_read(id, s, q)) {
                    if (cb_len > 0 && !anchor_seq.empty()) {
                        p_segs.clear(); bool sa = false;
                        if (extract_segments(s, q, p_segs, sa)) {
                            for (const auto& sg : p_segs) {
                                if (se_proj) se_proj->observe(sg.cdna, 0);
                                if (sg.cdna.size() >= 60) mhp.consider(sg.cdna, sg.qual);
                            }
                        }
                    } else if (is_ss3_se) {
                        if (match_ss3_prefix(s, anchor_seq, umi_len, term_seq)) {
                            size_t trim = anchor_seq.size() + static_cast<size_t>(umi_len) + term_seq.size();
                            if (s.size() >= trim + 20) {
                                std::string trimmed = s.substr(trim);
                                if (se_proj) se_proj->observe(trimmed, 0);
                                mhp.consider(trimmed, q.size() == s.size() ? q.substr(trim) : std::string());
                            }
                        } else if (s.size() >= 20) {
                            if (se_proj) se_proj->observe(s, 0);
                            mhp.consider(s, q);
                        }
                    } else if (s.size() >= 20) {
                        if (se_proj) se_proj->observe(s, 0);
                        mhp.consider(s, q);
                    }
                    if (max_reads > 0 && ++seen >= max_reads) break;
                }
                if (max_reads > 0 && seen >= max_reads) break;
            }
        }
        std::vector<std::string> calibration_quals;
        auto pilot = mhp.extract(&calibration_quals);
        if (se_proj) {
            se_proj->observe_calibration_set(pilot);
            se_proj->build(nt);
        }
        PilotCalibration cal = run_pilot_calibration(pilot, idx, static_cast<int8_t>(protocol_strand), nt, !is_ss3_se && cb_len > 0 && !anchor_seq.empty(), nullptr, se_proj.get());

        double t0 = omp_get_wtime();
        uint64_t total_reads = 0, total_segs = 0, mapped_segs = 0, gene_assigned = 0, unanchored_reads = 0;
        uint64_t n_umi_reads_se = 0, n_internal_reads_se = 0;
        uint64_t intergenic_umi_se = 0, intergenic_internal_se = 0;
        MolAccumulator mol_acc, internal_acc, full_iso_acc;
        auto side = begin_sidecar(vh, mol_acc, internal_acc);
        std::vector<SegRec> batch; batch.reserve(2048);

        QualityContrast contrast;                            // settled from the order-free calibration reads
        std::vector<std::string> calibration_reads = pilot;
        auto process_batch = [&]() {
            if (batch.empty()) return;
            if (!contrast.decided) contrast.decide(calibration_reads, calibration_quals, idx, cal, nt, se_proj.get());
            std::vector<AlignmentResult> alns(batch.size());
            std::vector<uint64_t> words(batch.size(), SideWord::NONE);
            #pragma omp parallel for num_threads(nt) schedule(dynamic, 4)
            for (size_t i = 0; i < batch.size(); ++i) {
                int8_t eff_st = (batch[i].read_strand == 99) ? cal.inferred_strand : batch[i].read_strand;
                auto r = align_read_fast(batch[i].cdna, idx, cal.sm, eff_st, write_sam, compute_isoforms != 0, cal.threshold_for_len(batch[i].cdna.size()), false, se_proj.get());
                apply_null_gate(batch[i].cdna, r, idx, cal, se_proj.get());
                if (r.mapped) batch[i].evidence = (source_evidence(batch[i].cdna, batch[i].qual.size() == batch[i].cdna.size() ? batch[i].qual.data() : nullptr, contrast.flat_q, *contrast.test, r, idx, cal, eff_st, se_proj.get())).bits();
                if (side) words[i] = side_word_of(r, batch[i].cdna, idx, cal.sm, eff_st, *side);
                alns[i] = std::move(r);
            }
            std::vector<uint32_t> empty_tx;
            for (size_t i = 0; i < batch.size(); ++i) {
                total_segs++;
                const auto& r = alns[i];
                if (r.mapped) {
                    mapped_segs++;
                    if (write_sam) {
                        std::string qn = batch[i].qname.empty() ? ("lr_" + std::to_string(total_segs)) : batch[i].qname;
                        auto srec = make_sam_stage_rec(
                            qn.data(), qn.size(), r, batch[i].cdna,
                            batch[i].qual.size() == batch[i].cdna.size() ? batch[i].qual.data() : nullptr,
                            batch[i].qual.size(),
                            batch[i].cb.data(), batch[i].cb.size(),
                            batch[i].umi.data(), batch[i].umi.size(),
                            idx
                        );
                        std::string blob;
                        SamStageFile::pack_record(blob, srec);
                        sam_stage.append_blob(blob, 1);
                    }
                    if (side && r.gene_hits.empty()) {
                        uint64_t cb = 0, umi = 0;
                        if (!pack_dna_inline(batch[i].cb, cb)) cb = SideStore::pooled(batch[i].cb, side->cb_pool, side->cb_at);
                        if (!pack_dna_inline(batch[i].umi, umi)) umi = SideStore::pooled(batch[i].umi, side->umi_pool, side->umi_at);
                        side->add_outside(MolAccumulator::shard_for_inline(cb), {cb, umi, words[i]});
                    }
                    if (r.gene_hits.empty()) {
                        if (is_ss3_se && batch[i].is_internal) intergenic_internal_se++;
                        else intergenic_umi_se++;
                    } else {
                        gene_assigned++;
                        if (is_ss3_se && batch[i].is_internal) {
                            internal_acc.add(batch[i].cb, "", r.gene_hits, compute_isoforms ? r.tx_hits : empty_tx, r.splice_status, static_cast<float>(r.pep), &r.gene_splice_mask, &r.gene_weight_q8, batch[i].evidence, r.genic_q8, words[i]);
                            if (compute_isoforms) full_iso_acc.add(batch[i].cb, "", r.gene_hits, r.tx_hits, r.splice_status, static_cast<float>(r.pep), &r.gene_splice_mask, &r.gene_weight_q8, batch[i].evidence, r.genic_q8);
                        } else {
                            mol_acc.add(batch[i].cb, batch[i].umi, r.gene_hits, compute_isoforms ? r.tx_hits : empty_tx, r.splice_status, static_cast<float>(r.pep), &r.gene_splice_mask, &r.gene_weight_q8, batch[i].evidence, r.genic_q8, words[i]);
                            if (is_ss3_se && compute_isoforms) full_iso_acc.add(batch[i].cb, "", r.gene_hits, r.tx_hits, r.splice_status, static_cast<float>(r.pep), &r.gene_splice_mask, &r.gene_weight_q8, batch[i].evidence, r.genic_q8);
                        }
                    }
                }
            }
            batch.clear();
        };

        bool done = false;
        for (const auto& fp : fq_paths) {
            if (done) break;
            std::string cell_label = file_stem(fp);
            GzFastqReader f(fp);
            std::string id, s, q;
            while (f.next_read(id, s, q)) {
                total_reads++;
                if (cb_len > 0 && !anchor_seq.empty()) {
                    bool saw_anchor = false;
                    size_t b0 = batch.size();
                    bool found_any = extract_segments(s, q, batch, saw_anchor);
                    if (write_sam) {
                        for (size_t k = b0; k < batch.size(); ++k) {
                            batch[k].qname = (batch.size() - b0 == 1) ? id : (id + "_seg" + std::to_string(k - b0));
                        }
                    }
                    if (!found_any && !saw_anchor) unanchored_reads++;
                } else if (is_ss3_se) {
                    const int8_t tag_st = (protocol_strand == 0) ? 0 : ((protocol_strand == -1) ? -1 : 1);
                    if (match_ss3_prefix(s, anchor_seq, umi_len, term_seq)) {
                        std::string umi = s.substr(anchor_seq.size(), umi_len);
                        std::string umi_q = (anchor_seq.size() + umi_len <= q.size()) ? q.substr(anchor_seq.size(), umi_len) : "";
                        if (umi_is_valid(umi, umi_q)) {
                            std::string trimmed = s.substr(anchor_seq.size() + static_cast<size_t>(umi_len) + term_seq.size());
                            const size_t trimmed_len = trimmed.size();
                            if (trimmed_len >= 20) batch.push_back({cell_label, std::move(umi), std::move(trimmed), false, tag_st, q.size() == s.size() ? q.substr(s.size() - trimmed_len) : std::string(), SourceTest::Evidence{}.bits(), write_sam ? id : std::string()});
                            n_umi_reads_se++;
                        }
                    } else if (s.size() >= 20) {
                        batch.push_back({cell_label, "", s, true, 0, q, SourceTest::Evidence{}.bits(), write_sam ? id : std::string()});
                        n_internal_reads_se++;
                    }
                } else if (s.size() >= 20) {
                    batch.push_back({cell_label, "", s, false, 99, q, SourceTest::Evidence{}.bits(), write_sam ? id : std::string()});
                }
                if (batch.size() >= 2048) process_batch();
                if (max_reads > 0 && total_reads >= max_reads) { done = true; break; }
            }
        }
        process_batch();
        double map_sec = omp_get_wtime() - t0;

        SamCorrectionMaps sam_maps;
        const auto gforms = gene_forms(idx.gtf);
        SideRun srun = open_sidecar(idx, std::move(side), is_ss3_se);
        if (is_ss3_se) {
            const auto gctx_u = build_genic_prior_context(idx, cal.inferred_strand, intergenic_umi_se);
            const auto gctx_i = build_genic_prior_context(idx, cal.inferred_strand, intergenic_internal_se);
            const auto gctx_f = build_genic_prior_context(idx, cal.inferred_strand, intergenic_umi_se + intergenic_internal_se);
            QuantResult qr_u = run_native_quantification(mol_acc, static_cast<uint32_t>(idx.gtf.genes.size()), static_cast<uint32_t>(idx.gtf.transcripts.size()), true, nullptr, true, nt, false, gforms, nullptr, true, &gctx_u, write_sam ? &sam_maps : nullptr, srun.mols());
            QuantResult qr_i = run_native_quantification(internal_acc, static_cast<uint32_t>(idx.gtf.genes.size()), static_cast<uint32_t>(idx.gtf.transcripts.size()), false, nullptr, false, nt, false, gforms, nullptr, false, &gctx_i, nullptr, srun.reads());
            if (srun.store) { srun.mol_names = qr_u.obs_names; srun.internal_names = qr_i.obs_names; }
            QuantResult qr_f;
            if (compute_isoforms) qr_f = run_native_quantification(full_iso_acc, static_cast<uint32_t>(idx.gtf.genes.size()), static_cast<uint32_t>(idx.gtf.transcripts.size()), false, nullptr, false, nt, true, gforms, nullptr, false, &gctx_f);
            for (int k = 0; k < 3; ++k) qr_u.unlike[k] += qr_i.unlike[k];
            merge_ss3_quant_results(qr_u, qr_i, compute_isoforms ? &qr_f : nullptr, static_cast<uint32_t>(idx.gtf.genes.size()), static_cast<uint32_t>(idx.gtf.transcripts.size()));
            vh->last_qr = std::move(qr_u);
        } else {
            const auto gctx = build_genic_prior_context(idx, cal.inferred_strand, intergenic_umi_se);
            vh->last_qr = run_native_quantification(
                mol_acc,
                static_cast<uint32_t>(idx.gtf.genes.size()),
                static_cast<uint32_t>(idx.gtf.transcripts.size()),
                true, wl.empty() ? nullptr : &wl, true, nt, compute_isoforms != 0, gforms, nullptr, true, &gctx, write_sam ? &sam_maps : nullptr, srun.mols()
            );
        }
        close_sidecar(vh, srun, mol_acc, vh->last_qr, nt);
        if (write_sam) {
            finalize_sam_or_bam(sam_stage, out_sam_path, idx, sam_maps, g_vernier_pkg_version);
            sam_stage.cleanup();
        }
        vh->last_obs_blob.clear();
        for (const auto& s : vh->last_qr.obs_names) { vh->last_obs_blob += s; vh->last_obs_blob.push_back('\n'); }

        std::ostringstream os;
        os << "{\"total_reads\":" << total_reads << ",\"total_segments\":" << total_segs
           << ",\"mapped_segments\":" << mapped_segs - vh->last_qr.unlike_reads() << ",\"unlike_genome\":" << vh->last_qr.unlike_reads() << ",\"unlike_genome_frac\":" << (gene_assigned > 0 ? double(vh->last_qr.unlike_reads()) / double(gene_assigned) : 0.0) << ",\"unlike_genome_cells\":" << vh->last_qr.unlike_cells << ",\"quality_informative\":" << (contrast.varies ? "true" : "false") << ",\"quality_excess\":" << contrast.test->excess() << ",\"gene_assigned\":" << gene_assigned - vh->last_qr.unlike_reads()
           << ",\"unanchored_reads\":" << unanchored_reads << ",\"n_umi_reads\":" << n_umi_reads_se << ",\"n_internal_reads\":" << n_internal_reads_se
           << ",\"inferred_strand\":" << int(cal.inferred_strand) << ",\"est_err_rate\":" << cal.est_err_rate
           << ",\"elapsed_sec\":" << map_sec << ",\"quant_sec\":" << vh->last_qr.quant_sec
           << ",\"umi_m_eff\":" << vh->last_qr.umi_m_eff
           << ",\"n_oversaturated_entries\":" << vh->last_qr.n_oversaturated_entries << ",\"n_oligo_barcodes_filtered\":" << vh->last_qr.n_oligo_barcodes_filtered << ",\"n_short_barcodes_merged\":" << vh->last_qr.n_short_barcodes_merged
           << ",\"used_disk_spill\":" << (vh->last_qr.used_disk_spill ? "true" : "false");
        if (!vh->last_qr.merged_linked_spec.empty()) os << ",\"merged_linked_spec\":\"" << json_escape(vh->last_qr.merged_linked_spec) << "\"";
        os << "}";
        vh->last_json = os.str();
        return vh->last_json.c_str();
    } catch (const std::exception& e) { return set_err(vh, e.what()); }
}

void vernier_get_quant_obs(
    void* h,
    uint64_t* n_obs_out,
    const char** obs_blob_out,
    const int64_t** reads_out,
    const float** umis_out,
    const int64_t** genes_out,
    const float** pep_out,
    const float** pcell_out
) {
    auto* vh = static_cast<VernierHandle*>(h);
    const auto& qr = vh->last_qr;
    *n_obs_out = qr.obs_names.size();
    *obs_blob_out = vh->last_obs_blob.c_str();
    *reads_out = qr.obs_reads.data();
    *umis_out = qr.obs_umis.data();
    *genes_out = qr.obs_genes.data();
    *pep_out = qr.obs_pep.data();
    *pcell_out = qr.obs_p_cell.data();
}

void vernier_get_quant_csr(
    void* h,
    int which,
    uint32_t* n_rows_out, uint32_t* n_cols_out, uint64_t* nnz_out,
    const int64_t** indptr_out, const int32_t** indices_out, const float** data_out
) {
    auto* vh = static_cast<VernierHandle*>(h);
    const CSRMatrix* m = &vh->last_qr.X_tot;
    if (which == 1) m = &vh->last_qr.X_spl;
    else if (which == 2) m = &vh->last_qr.X_uns;
    else if (which == 3) m = &vh->last_qr.X_amb;
    else if (which == 4) m = &vh->last_qr.X_iso;
    else if (which == 5) m = &vh->last_qr.X_internal;
    *n_rows_out = m->n_rows; *n_cols_out = m->n_cols; *nnz_out = m->data.size();
    *indptr_out = m->indptr.data(); *indices_out = m->indices.data(); *data_out = m->data.data();
}

void vernier_free_quant_csr(void* h, int which) {
    auto* vh = static_cast<VernierHandle*>(h);
    if (which == 0) vh->last_qr.X_tot.clear_and_free();
    else if (which == 1) vh->last_qr.X_spl.clear_and_free();
    else if (which == 2) vh->last_qr.X_uns.clear_and_free();
    else if (which == 3) vh->last_qr.X_amb.clear_and_free();
    else if (which == 4) vh->last_qr.X_iso.clear_and_free();
    else if (which == 5) vh->last_qr.X_internal.clear_and_free();
#if defined(__GLIBC__)
    malloc_trim(0);
#endif
}

// A sidecar is asked for before the call that maps or merges and taken from the handle after it. Rows whose barcode has fewer
// than `min_umis` molecules and is no cell are left empty.
void vernier_sidecar_begin(void* h, int wanted, double min_umis) {
    auto* vh = static_cast<VernierHandle*>(h);
    vh->side_wanted = wanted != 0;
    vh->side_min_umis = min_umis;
}

const char* vernier_sidecar_info(void* h) {
    auto* vh = static_cast<VernierHandle*>(h);
    return vh->side_out ? vh->side_json.c_str() : "";
}

// One array of it by name: its address, its length and the bytes of an element. Returns 0 if there is no such array.
int vernier_sidecar_array(void* h, const char* name_c, const void** data, uint64_t* n, int* bytes) {
    auto* vh = static_cast<VernierHandle*>(h);
    *data = nullptr; *n = 0; *bytes = 1;
    if (!vh->side_out || !name_c) return 0;
    const SideOutput& s = *vh->side_out;
    const std::string name = name_c;
    const auto give = [&](const auto& v) { *data = v.data(); *n = v.size(); *bytes = int(sizeof(v[0])); return 1; };
    if (name == "junction_chrom") return give(s.j_chrom);
    if (name == "junction_strand") return give(s.j_strand);
    if (name == "junction_start") return give(s.j_start);
    if (name == "junction_end") return give(s.j_end);
    if (name == "outside_keys") return give(s.outside_keys);
    if (name == "outside_counts") return give(s.outside_counts);
    if (name == "first_bin") return give(s.first_bin);
    if (name == "kept") return give(s.kept);
    if (name == "depth") return give(s.depth);
    if (name == "chroms") return give(s.chroms);
    const size_t part = name.rfind("1.", 0) == 0 ? 1 : 0;
    if (part >= s.parts.size() || (part == 0 && name.rfind("0.", 0) != 0)) return 0;
    const std::string t = name.substr(2);
    if (t == "intron") return give(s.parts[part].intron);
    const auto column = [&](const std::string& prefix, const auto& x) {
        if (t == prefix + ".key") return give(x.keys);
        if (t == prefix + ".cells") return give(x.cells);
        if (t == prefix + ".gap") return give(x.gaps);
        if (t == prefix + ".count") return give(x.values);
        return 0;
    };
    const auto& p = s.turned[part];
    if (column("ends", p.ends) || column("links", p.links) || column("unique", p.unique)) return 1;
    return 0;
}

void vernier_sidecar_end(void* h) { static_cast<VernierHandle*>(h)->side_out.reset(); }

void vernier_clear_quant(void* h) {
    auto* vh = static_cast<VernierHandle*>(h);
    vh->last_qr = QuantResult{};
    vh->last_obs_blob.clear();
    vh->last_obs_blob.shrink_to_fit();
#if defined(__GLIBC__)
    malloc_trim(0);
#endif
}


void vernier_free_cstr(char* p) {
    std::free(p);
}


// Preflight of a library (.fastq.gz, .fastq, FIFOs, stdin "-", local .sra): reads at most max_reads spots, validates zlib
// CRC32/ISIZE and 4-line FASTQ structure, computes read-length quantiles and cycles that read N, and reads the layout from a
// pilot of whole spots. The pilot's two reads are returned as well, so that nothing is read twice; without need_pilot only if
// the layout names nothing.
int vernier_probe_fastqs(
    const char* r1_paths_nl,
    const char* r2_paths_nl,
    uint64_t max_reads,
    int n_threads,
    int need_pilot,
    char** stats_json_out,
    char** pilot_blob_out
) {
    if (stats_json_out) *stats_json_out = nullptr;
    if (pilot_blob_out) *pilot_blob_out = nullptr;
    if (max_reads == 0) max_reads = 100000;
#if defined(__GLIBC__)
    vernier_pin_glibc_mmap_threshold();
#endif

    const std::vector<std::string> r1_paths = split_str(r1_paths_nl ? r1_paths_nl : "", '\n');
    const std::vector<std::string> r2_paths = split_str(r2_paths_nl ? r2_paths_nl : "", '\n');
    bool is_paired = !r2_paths.empty();
    const bool is_sra_input = !is_paired && r1_paths.size() == 1 && is_sra_file_path(r1_paths[0]);

    static constexpr size_t CYCLES = 200;
    struct StreamStats {
        bool gzip = false;
        uint64_t bases = 0, n = 0;
        std::vector<uint32_t> lens;
        std::array<uint64_t, CYCLES> seen{}, blank{};
        void observe(const std::string& s) {
            lens.push_back(uint32_t(s.size())); bases += s.size();
            for (size_t i = 0; i < s.size(); ++i) { const bool is_n = s[i] == 'N'; n += is_n; if (i < CYCLES) { ++seen[i]; blank[i] += is_n; } }
        }
        std::string json() {
            std::sort(lens.begin(), lens.end());
            auto at = [&](double q) { return lens.empty() ? 0U : lens[size_t(double(lens.size() - 1) * q)]; };
            const uint32_t med = lens.empty() ? 0 : lens[lens.size() / 2];
            std::ostringstream o;
            o << "{\"is_gzip\":" << (gzip ? "true" : "false") << ",\"min\":" << at(0) << ",\"p10\":" << at(0.1) << ",\"median\":" << med << ",\"p90\":" << at(0.9) << ",\"max\":" << at(1)
              << ",\"n_fraction\":" << (bases ? double(n) / double(bases) : 0.0) << ",\"dead_cycles\":[";
            bool first = true;
            for (size_t i = 0; i < std::min<size_t>(med, CYCLES); ++i) if (2 * blank[i] >= seen[i] && seen[i]) { o << (first ? "" : ",") << i; first = false; }
            o << "]}";
            return o.str();
        }
    };
    StreamStats stats[2];
    std::vector<std::vector<std::string>> pilot;             // by read of the spot
    PilotLayout layout;
    SraLayout archive;
    uint64_t reads_inspected = 0;
    bool header_ok = true, ok = true, file_not_found = false, gzip_corrupt = false;
    std::string term_reason = "eof_clean", err_msg;
    const int nt = (n_threads > 0) ? vernier_thread_plan(n_threads, is_sra_input).nt_work : std::max(1, omp_get_max_threads());

    try {
        if (is_sra_input) {
            archive = inspect_sra_layout(r1_paths[0]);
            is_paired = archive.is_paired;
            std::vector<int> seg;
            if (!archive.passes) for (const auto& s : archive.segments) if (s.median_len > 0) seg.push_back(int(s.seg_idx));
            if (seg.empty()) seg.push_back(0);
            pilot.resize(seg.size());
            if (archive.num_spots == 0) term_reason = "empty_input";
            else {
                // From 64 places of the archive: reads of one corner of a flow cell, or of a sorted file, are no fair sample.
                SraCursor cur;
                cur.open(r1_paths[0], /*need_qual=*/false, /*need_meta=*/true, 8ULL << 20);
                uint64_t bases = 1;                                                                  // a spot, of which a pilot keeps the longest pass
                for (const auto& s : archive.segments) bases = archive.passes ? std::max<uint64_t>(bases, s.median_len) : bases + s.median_len;
                const uint64_t want = std::min<uint64_t>({max_reads, uint64_t(layout::PILOT), layout::PILOT * layout::MOLECULE / bases + 1, archive.num_spots}), places = std::min<uint64_t>(64, want);
                const uint64_t step = std::max<uint64_t>(1, std::min<uint64_t>(4, archive.num_spots / want));
                std::vector<std::string> s;
                for (uint64_t b = 0; b < places; ++b) for (uint64_t k = 0, n = want * (b + 1) / places - want * b / places; k < n; ++k) {
                    const int64_t row = archive.first_row + int64_t(archive.num_spots / places * b + archive.num_spots % places * b / places + k * step);
                    if (!cur.read_segments(row, s)) throw std::runtime_error("libncbi-vdb: failed reading spot " + std::to_string(row) + " in " + r1_paths[0]);
                    if (archive.passes && !s.empty()) std::swap(s[0], *std::max_element(s.begin(), s.end(), [](const auto& a, const auto& b) { return a.size() < b.size(); }));
                    for (size_t q = 0; q < seg.size(); ++q) pilot[q].push_back(size_t(seg[q]) < s.size() ? std::move(s[size_t(seg[q])]) : std::string());
                    ++reads_inspected;
                }
                if (want < archive.num_spots) term_reason = "early_stop_limit";
                if (seg.size() > 1) layout = read_pilot(pilot, nt);
                for (auto& p : layout.tech) p.seg = seg[size_t(p.seg)];
                if (layout.insert >= 0) layout.insert = seg[size_t(layout.insert)];
                if (!layout.name.empty()) archive.choose(layout.reads());
                for (size_t i = 0; i < pilot[0].size(); ++i) {                                        // the reads as they are handed on
                    std::string r[2];
                    for (int w = 0; w < (is_paired ? 2 : 1); ++w) for (const auto& p : archive.read[size_t(w)]) {
                        std::string x = std::move(pilot[size_t(std::find(seg.begin(), seg.end(), p.seg) - seg.begin())][i]);
                        if (p.width > 0) x.resize(size_t(p.width), 'N');
                        r[w] += x;
                    }
                    for (int w = 0; w < (is_paired ? 2 : 1); ++w) { stats[w].observe(r[w]); pilot[size_t(w)][i] = std::move(r[w]); }
                }
                pilot.resize(is_paired ? 2 : 1);
            }
        } else {
            size_t from_stdin = 0;
            for (const auto* v : {&r1_paths, &r2_paths}) from_stdin += size_t(std::count(v->begin(), v->end(), "-"));
            if (from_stdin > 1 || r1_paths.empty() || (is_paired && r1_paths.size() != r2_paths.size())) {
                header_ok = false;
                throw std::runtime_error(from_stdin > 1 ? "Cannot read multiple FASTQ streams from stdin ('-')" : "Invalid input FASTQ list");
            }
            const int reads = is_paired ? 2 : 1;
            pilot.resize(size_t(reads));
            uint64_t step = 1, held = 0;                                                             // one spot in so many joins the pilot; its bases
            bool hit_limit = false;
            for (size_t f = 0; f < r1_paths.size() && ok; ++f) {
                // Every file has its share: lanes and runs of one library differ in quality, not in layout.
                const uint64_t limit = reads_inspected + (max_reads - reads_inspected + r1_paths.size() - f - 1) / (r1_paths.size() - f);
                std::unique_ptr<GzFastqReader> in[2]; bool seekable[2] = {true, true};
                for (int w = 0; w < reads; ++w) {
                    const std::string& p = (w ? r2_paths : r1_paths)[f];
                    struct stat st{};
                    seekable[w] = !is_non_seekable_path(p);
                    if (seekable[w] && p != "-" && ::stat(p.c_str(), &st) != 0) { file_not_found = true; throw std::runtime_error("Cannot open FASTQ: " + p); }
                    in[w] = std::make_unique<GzFastqReader>(p);
                    stats[w].gzip |= in[w]->is_gz;
                }
                std::string id[2], s[2], q[2];
                while (reads_inspected < limit) {
                    bool more[2] = {false, false};
                    for (int w = 0; w < reads; ++w) more[w] = in[w]->next_read_strict(id[w], s[w], q[w]);
                    if (is_paired && more[0] != more[1]) { ok = header_ok = false; term_reason = "mate_count_mismatch"; err_msg = "Paired FASTQ mate count mismatch within inspected prefix"; break; }
                    if (!more[0]) break;
                    for (int w = 0; w < reads; ++w) stats[w].observe(s[w]);
                    if (reads_inspected++ % step == 0) for (int w = 0; w < reads; ++w) { held += s[w].size(); pilot[size_t(w)].push_back(std::move(s[w])); }
                    if (const size_t n = pilot[0].size(); n == 2 * layout::PILOT || (n > 1 && held >= 2 * layout::PILOT * layout::MOLECULE)) {      // thin evenly, and take half as many from here on
                        held = 0;
                        for (auto& v : pilot) { for (size_t i = 0; 2 * i < n; ++i) { if (i) v[i] = std::move(v[2 * i]); held += v[i].size(); } v.resize((n + 1) / 2); }
                        step *= 2;
                    }
                }
                if (ok && reads_inspected >= limit) {
                    bool eof[2] = {true, true};
                    for (int w = 0; w < reads; ++w) eof[w] = in[w]->check_eof_at_limit(seekable[w]);
                    if (is_paired && eof[0] != eof[1] && seekable[0] && seekable[1]) { ok = header_ok = false; term_reason = "mate_count_mismatch"; err_msg = "Paired FASTQ mate count mismatch at inspection limit"; }
                    else hit_limit |= !(eof[0] && eof[1]);
                }
            }
            if (ok) term_reason = reads_inspected == 0 ? "empty_input" : hit_limit ? "early_stop_limit" : "eof_clean";
            if (ok && is_paired) layout = read_pilot(pilot, nt);
        }
    } catch (const std::exception& e) {
        ok = false;
        err_msg = e.what();
        term_reason = file_not_found ? "file_not_found" : dynamic_cast<const MissingDependency*>(&e) ? "missing_dependency" : "truncated_or_corrupt";
        gzip_corrupt = !file_not_found && (err_msg.find("gzip") != std::string::npos || err_msg.find("zlib") != std::string::npos);
        header_ok = header_ok && !file_not_found && err_msg.find("Malformed FASTQ") == std::string::npos && err_msg.find("Truncated FASTQ") == std::string::npos;
    }

    const bool any_gz = stats[0].gzip || stats[1].gzip;
    const char* gzip_eof = gzip_corrupt ? "false" : any_gz && ok && (term_reason == "eof_clean" || term_reason == "empty_input") ? "true" : any_gz && !ok && term_reason == "truncated_or_corrupt" ? "false" : "null";
    std::string pilot_blob;
    if (pilot_blob_out && ok && reads_inspected > 0 && (need_pilot || layout.name.empty())) for (size_t i = 0; i < pilot[0].size(); ++i) {
        pilot_blob += pilot[0][i];
        if (is_paired) { pilot_blob += '\t'; pilot_blob += pilot[1][i]; }
        pilot_blob += '\n';
    }
    std::vector<std::vector<std::string>>().swap(pilot);
    std::ostringstream js;
    js << "{\"ok\":" << (ok ? "true" : "false") << ",\"is_paired\":" << (is_paired ? "true" : "false") << ",\"is_sra\":" << (is_sra_input ? "true" : "false")
       << ",\"num_spots\":" << (is_sra_input && ok ? std::to_string(archive.num_spots) : "null")
       << ",\"sra_has_quality\":" << (is_sra_input && ok ? (archive.has_quality ? "true" : "false") : "null") << ",\"sra_segments\":";
    if (!is_sra_input) js << "null";
    else {
        js << "[";
        for (size_t i = 0; i < archive.segments.size(); ++i) {
            const auto& s = archive.segments[i]; bool chosen = false;
            for (const auto& r : archive.read) for (const auto& p : r) chosen |= p.seg == int(s.seg_idx);
            js << (i ? "," : "") << "{\"index\":" << s.seg_idx << ",\"median_len\":" << s.median_len << ",\"type\":\"" << ((s.read_type & 1u) ? "biological" : "technical") << "\",\"selected\":" << (chosen ? "true" : "false") << "}";
        }
        js << "]";
    }
    js << ",\"reads_inspected\":" << reads_inspected << ",\"max_reads_limit\":" << max_reads << ",\"header_ok\":" << (header_ok ? "true" : "false") << ",\"gzip_eof_clean\":" << gzip_eof
       << ",\"termination_reason\":\"" << json_escape(term_reason) << "\",\"error\":" << (err_msg.empty() ? "null" : "\"" + json_escape(err_msg) + "\"")
       << ",\"layout\":" << (is_paired && ok && reads_inspected > 0 ? layout.json() : "null") << ",\"streams\":[" << stats[0].json();
    if (is_paired) js << "," << stats[1].json();
    js << "]}";
    if (stats_json_out) *stats_json_out = dup_cstr(js.str());
    if (pilot_blob_out) *pilot_blob_out = dup_cstr(pilot_blob);
    std::string().swap(pilot_blob);
    for (int w = 0; w < 2; ++w) std::vector<uint32_t>().swap(stats[w].lens);
#if defined(__GLIBC__)
    malloc_trim(0);
#endif
    return ok ? 0 : 1;
}


const char* vernier_index_signature(void* h) {
    auto* vh = static_cast<VernierHandle*>(h);
    try {
        vh->idx.ready(vh->n_threads);
        if (!vh->idx.is_loaded()) {
            throw std::runtime_error("VERNIER index is not loaded or built");
        }
        vh->last_json = compute_index_sha256(vh->idx);
        return vh->last_json.c_str();
    } catch (const std::exception& e) { return set_err(vh, e.what()); }
}

// Unified paired/SRA mapper supporting:
//   - Standard FASTQ pairs (r1_list_semi, r2_list_semi)
//   - Native in-process .sra archives via optional dlopen("libncbi-vdb") (r1_list_semi = "file.sra", r2_list_semi = "")
//   - 0-based half-open --spot-range [spot_start, spot_end) on .sra files
//   - Raw unfiltered shard export (--emit-shards <path>) skipping cell calling/quantification
const char* vernier_map_and_quantify_paired_ex(
    void* h,
    const char* r1_list_semi,
    const char* r2_list_semi,
    int cb_stream,
    const char* cb_spans_str,
    const char* umi_span_str,
    const char* anchor_spec_cstr,
    const char* whitelist_path,
    int protocol_strand,
    uint64_t max_reads,
    int n_threads,
    const char* out_sam_path,
    int compute_isoforms,
    uint64_t spot_start,
    uint64_t spot_end,
    const char* emit_shard_path,
    const char* layout_json_cstr,
    const char* source_id_cstr,
    const char* segments_cstr
) {
    auto* vh = static_cast<VernierHandle*>(h);
    try {
        vh->idx.ready(n_threads);
        const auto& idx = vh->idx;
        if (!idx.is_loaded()) {
            throw std::runtime_error("VERNIER index is not loaded or built");
        }
        int nt = (n_threads > 0) ? n_threads : omp_get_max_threads();
        if (nt < 1) nt = 1;

        auto r1_paths = split_str(r1_list_semi ? r1_list_semi : "", ';');
        auto r2_paths = split_str(r2_list_semi ? r2_list_semi : "", ';');
        const bool is_sra = (r1_paths.size() == 1 && r2_paths.empty() && is_sra_file_path(r1_paths[0]));
        const bool has_spot_range = (spot_start > 0 || spot_end > 0);
        const bool do_emit_shard = (emit_shard_path && emit_shard_path[0] != '\0');

        if (!is_sra) {
            if (has_spot_range) {
                throw std::runtime_error("--spot-range START:END is only supported on local .sra inputs");
            }
            if (r1_paths.empty() || r1_paths.size() != r2_paths.size()) {
                throw std::runtime_error("r1_paths and r2_paths must be non-empty and equal length");
            }
        } else {
            if (has_spot_range && spot_end <= spot_start) {
                throw std::runtime_error(
                    "Invalid --spot-range: END (" + std::to_string(spot_end) +
                    ") must be strictly greater than START (" + std::to_string(spot_start) + ")"
                );
            }
        }

        std::string anchor_spec = anchor_spec_cstr ? anchor_spec_cstr : "";
        bool is_smartseq = (anchor_spec == "__PAIRED_NO_CB__");
        const bool ask_strand = protocol_strand == 99;
        bool is_ss3 = false;
        std::string ss3_tag, ss3_spacer;
        int ss3_umi_len = 0, ss3_tag_stream = 0;
        // Barcodes whose parts are held by linkers: "__LINKED__ <layout>" is learned again from the whole file before mapping, while
        // "__LINKED_AS_GIVEN__ <layout>" (a saved layout, shared by the shards of one library) is used unchanged.
        LinkedLayout linked;
        bool is_linked = false, linked_refit = false;
        for (const char* tag : {"__LINKED__ ", "__LINKED_AS_GIVEN__ "}) if (anchor_spec.rfind(tag, 0) == 0) {
            if (!linked.parse(anchor_spec.substr(std::strlen(tag)))) throw std::runtime_error("Unreadable linked-barcode layout");
            is_linked = true;
            linked_refit = tag[9] == '_';
            anchor_spec.clear();
        }
        if (!anchor_spec.empty() && !is_smartseq) {
            auto parts = split_keep_empty(anchor_spec, ':');
            if (parts.size() == 5 && parts[0] == "__SS3__") {
                is_ss3 = true;
                ss3_tag = parts[1];
                ss3_umi_len = std::stoi(parts[2]);
                ss3_spacer = parts[3];
                ss3_tag_stream = std::stoi(parts[4]);
            } else throw std::runtime_error("This barcode layout was saved by an earlier version: probe the library again");
        }

        std::vector<std::pair<int, int>> cb_spans;
        for (const auto& sp : split_str(cb_spans_str ? cb_spans_str : "", ',')) {
            auto ab = split_str(sp, ':');
            if (ab.size() != 2) throw std::runtime_error("Invalid cb_span: " + sp);
            int a = std::stoi(ab[0]), b = std::stoi(ab[1]);
            if (a < 0 || b <= a) throw std::runtime_error("Invalid cb_span bounds: " + sp);
            cb_spans.push_back({a, b});
        }
        std::pair<int, int> umi_span{0, 0};
        auto uab = split_str(umi_span_str ? umi_span_str : "", ':');
        if (uab.size() == 2) {
            umi_span = {std::stoi(uab[0]), std::stoi(uab[1])};
            if (umi_span.first < 0 || umi_span.second < umi_span.first) throw std::runtime_error("Invalid umi_span bounds");
        }

        std::unordered_set<std::string> wl;
        load_whitelist_file(whitelist_path, wl);

        const bool write_sam = (out_sam_path && out_sam_path[0] != '\0');
        SamStageFile sam_stage;
        if (write_sam) sam_stage.open_for_write(out_sam_path);

        constexpr size_t BATCH = 262144;
        struct PairRecMeta {
            uint64_t id_off, cb_off, umi_off, cdna_off;
            uint32_t id_len, cb_len, umi_len, cdna_len;
            uint8_t is_internal = 0;
            int8_t read_strand = 99;
            uint8_t has_qual = 0;                            // the read's qualities follow its bases
            uint32_t cache_slot = 0;
        };
        struct PairBatch {
            std::vector<char> data;
            std::vector<PairRecMeta> recs;
            uint64_t first = 0, last = 0;
            void clear() { data.clear(); recs.clear(); }
            bool empty() const { return recs.empty(); }
            size_t size() const { return recs.size(); }
            void swap(PairBatch& o) noexcept {
                data.swap(o.data); recs.swap(o.recs); std::swap(first, o.first); std::swap(last, o.last);
            }
            void append(const PairBatch& o) {
                const uint64_t base = static_cast<uint64_t>(data.size());
                data.insert(data.end(), o.data.begin(), o.data.end());
                for (auto rec : o.recs) {
                    if (rec.id_len > 0) rec.id_off += base;
                    if (rec.cb_len > 0) rec.cb_off += base;
                    if (rec.umi_len > 0) rec.umi_off += base;
                    if (rec.cdna_len > 0) rec.cdna_off += base;
                    recs.push_back(rec);
                }
            }
            uint64_t append_read(const std::string& s, const std::string& q, size_t from) {
                const uint64_t off = append(s.data() + from, s.size() - from);
                if (q.size() == s.size()) append(q.data() + from, q.size() - from);
                return off;
            }
            uint64_t append(const char* p, size_t n) {
                uint64_t off = data.size();
                if (n > 0) {
                    data.resize(off + n);
                    std::memcpy(data.data() + off, p, n);
                }
                return off;
            }
        };

        uint64_t total_reads = 0, mapped_reads = 0, gene_assigned = 0;
        uint64_t n_spliced = 0, n_unspliced = 0, n_ambig = 0;
        uint64_t n_umi_reads = 0, n_internal_reads = 0;
        uint64_t linked_decoded = 0, intergenic_umi_reads = 0, intergenic_internal_reads = 0;
        const bool need_tech_q = is_ss3 || (!is_smartseq && (is_linked ? linked.ub > linked.ua : umi_span.second > umi_span.first));
        const bool need_q1 = is_ss3 ? (ss3_tag_stream == 0) : (need_tech_q && (cb_stream == 0));
        const bool need_q2 = is_ss3 ? (ss3_tag_stream != 0) : (need_tech_q && (cb_stream != 0));
        bool umi_qual_uniform = false;
        // File-wide dead interior UMI cycle bitmask (zero constants: a cycle j is masked ONLY if 0 ACGT bases
        // are observed at j across the entire file and >= 4 live UMI cycles remain; tile-local dead cycles stay unmasked).
        uint64_t umi_dead_mask = 0;
        bool stream_qual_checked = !need_tech_q;
        if (need_tech_q && !is_sra) {
            bool any_ns = false;
            for (const auto& p : (need_q1 ? r1_paths : r2_paths)) if (is_non_seekable_path(p)) any_ns = true;
            if (!any_ns) {
                umi_qual_uniform = detect_uniform_fastq_qual(need_q1 ? r1_paths : r2_paths);
                stream_qual_checked = true;
            }
        }

        auto emit_pair_into = [&](
            PairBatch& dst,
            const std::string& cur_cell_label,
            const std::string& id1, const std::string& s1, const std::string& q1,
            const std::string& id2, const std::string& s2, const std::string& q2,
            MinHashPilot* mhp_ptr,
            std::string& cb_tmp, std::string& umi_tmp, std::string& umiq_tmp,
            uint64_t& loc_umi_reads, uint64_t& loc_int_reads, uint64_t& loc_linked_decoded, uint32_t cache_slot = 0
        ) {
            if (is_ss3) {
                const std::string& t_s = (ss3_tag_stream == 0) ? s1 : s2;
                const std::string& t_q = (ss3_tag_stream == 0) ? q1 : q2;
                const std::string& m_s = (ss3_tag_stream == 0) ? s2 : s1;
                const std::string& m_q = (ss3_tag_stream == 0) ? q2 : q1;
                if (mhp_ptr && m_s.size() >= 20) mhp_ptr->consider(m_s, m_q);
                const std::string t_id = (ss3_tag_stream == 0) ? (id1 + "/1") : (id2 + "/2");
                const std::string m_id = (ss3_tag_stream == 0) ? (id2 + "/2") : (id1 + "/1");
                const int8_t tag_st = (protocol_strand == 0) ? 0 : ((protocol_strand == -1) ? -1 : 1);
                const int8_t mate_st = static_cast<int8_t>(-tag_st);
                if (match_ss3_prefix(t_s, ss3_tag, ss3_umi_len, ss3_spacer)) {
                    umi_tmp.assign(t_s, ss3_tag.size(), ss3_umi_len);
                    umiq_tmp.clear();
                    if (ss3_tag.size() + ss3_umi_len <= t_q.size()) umiq_tmp.assign(t_q, ss3_tag.size(), ss3_umi_len);
                    if (umi_is_valid(umi_tmp, umiq_tmp, umi_qual_uniform)) {
                        size_t trim = ss3_tag.size() + static_cast<size_t>(ss3_umi_len) + ss3_spacer.size();
                        size_t tlen = (t_s.size() > trim) ? (t_s.size() - trim) : 0;
                        if (tlen >= 20) {
                            uint64_t io = write_sam ? dst.append(t_id.data(), t_id.size()) : 0;
                            uint64_t co = dst.append(cur_cell_label.data(), cur_cell_label.size());
                            uint64_t uo = dst.append(umi_tmp.data(), umi_tmp.size());
                            uint64_t so = dst.append_read(t_s, t_q, trim);
                            dst.recs.push_back({io, co, uo, so, write_sam ? uint32_t(t_id.size()) : 0U, uint32_t(cur_cell_label.size()), uint32_t(umi_tmp.size()), uint32_t(tlen), 0, tag_st});
                            dst.recs.back().has_qual = t_q.size() == t_s.size();
                        }
                        if (m_s.size() >= 20) {
                            uint64_t io = write_sam ? dst.append(m_id.data(), m_id.size()) : 0;
                            uint64_t co = dst.append(cur_cell_label.data(), cur_cell_label.size());
                            uint64_t uo = dst.append(umi_tmp.data(), umi_tmp.size());
                            uint64_t so = dst.append_read(m_s, m_q, 0);
                            dst.recs.push_back({io, co, uo, so, write_sam ? uint32_t(m_id.size()) : 0U, uint32_t(cur_cell_label.size()), uint32_t(umi_tmp.size()), uint32_t(m_s.size()), 0, mate_st});
                            dst.recs.back().has_qual = m_q.size() == m_s.size();
                        }
                        loc_umi_reads++;
                    }
                } else {
                    if (s1.size() >= 20) {
                        std::string id1_1 = id1 + "/1";
                        uint64_t io = write_sam ? dst.append(id1_1.data(), id1_1.size()) : 0;
                        uint64_t co = dst.append(cur_cell_label.data(), cur_cell_label.size());
                        uint64_t so = dst.append_read(s1, q1, 0);
                        dst.recs.push_back({io, co, 0, so, write_sam ? uint32_t(id1_1.size()) : 0U, uint32_t(cur_cell_label.size()), 0U, uint32_t(s1.size()), 1, 0});
                        dst.recs.back().has_qual = q1.size() == s1.size();
                    }
                    if (s2.size() >= 20) {
                        std::string id2_2 = id2 + "/2";
                        uint64_t io = write_sam ? dst.append(id2_2.data(), id2_2.size()) : 0;
                        uint64_t co = dst.append(cur_cell_label.data(), cur_cell_label.size());
                        uint64_t so = dst.append_read(s2, q2, 0);
                        dst.recs.push_back({io, co, 0, so, write_sam ? uint32_t(id2_2.size()) : 0U, uint32_t(cur_cell_label.size()), 0U, uint32_t(s2.size()), 1, 0});
                        dst.recs.back().has_qual = q2.size() == s2.size();
                    }
                    loc_int_reads++;
                }
            } else if (is_smartseq) {
                if (mhp_ptr && s1.size() >= 20) mhp_ptr->consider(s1, q1);
                if (s1.size() >= 20) {
                    uint64_t io = write_sam ? dst.append((id1 + "/1").data(), id1.size() + 2) : 0;
                    uint64_t co = dst.append(cur_cell_label.data(), cur_cell_label.size());
                    uint64_t so = dst.append_read(s1, q1, 0);
                    dst.recs.push_back({io, co, 0, so, write_sam ? uint32_t(id1.size() + 2) : 0U, uint32_t(cur_cell_label.size()), 0U, uint32_t(s1.size())});
                    dst.recs.back().has_qual = q1.size() == s1.size();
                }
                if (s2.size() >= 20) {
                    uint64_t io = write_sam ? dst.append((id2 + "/2").data(), id2.size() + 2) : 0;
                    uint64_t co = dst.append(cur_cell_label.data(), cur_cell_label.size());
                    uint64_t so = dst.append_read(s2, q2, 0);
                    dst.recs.push_back({io, co, 0, so, write_sam ? uint32_t(id2.size() + 2) : 0U, uint32_t(cur_cell_label.size()), 0U, uint32_t(s2.size())});
                    dst.recs.back().has_qual = q2.size() == s2.size();
                }
            } else {
                const std::string& tech = (cb_stream == 0) ? s1 : s2;
                const std::string& tech_q = (cb_stream == 0) ? q1 : q2;
                const std::string& cdna = (cb_stream == 0) ? s2 : s1;
                const std::string& cdna_q = (cb_stream == 0) ? q2 : q1;
                if (mhp_ptr && cdna.size() >= 20) { if (!is_smartseq) mhp_ptr->consider_mol(tech, "", cdna, cdna_q); else mhp_ptr->consider(cdna, cdna_q); }
                cb_tmp.clear(); umi_tmp.clear(); umiq_tmp.clear();
                bool ok_cb = true;
                if (is_linked) {
                    static thread_local LinkedLayout::Work lw;
                    static thread_local std::vector<uint8_t> lbuf;
                    int well[16], u0 = 0, u1 = 0;
                    ok_cb = linked.decode(tech.data(), int(tech.size()), lw, lbuf, well, u0, u1);
                    if (ok_cb) {
                        ++loc_linked_decoded;
                        const auto& at = LinkedLayout::spans_tls();                          // of parts that draw on no list the read's own bases
                        for (size_t pi = 0; pi < linked.parts.size(); ++pi)
                            if (well[pi] >= 0) cb_tmp += linked.parts[pi].wells[size_t(well[pi])].seq; else cb_tmp.append(tech, size_t(at[pi].first), size_t(at[pi].second - at[pi].first));
                        umi_tmp.assign(tech, size_t(u0), size_t(u1 - u0));
                        if (u1 <= int(tech_q.size())) umiq_tmp.assign(tech_q, size_t(u0), size_t(u1 - u0));
                    }
                } else {
                    for (auto& [a, b] : cb_spans) {
                        if (b > int(tech.size())) { ok_cb = false; break; }
                        cb_tmp.append(tech, a, b - a);
                    }
                    if (umi_span.second > umi_span.first) {
                        if (umi_span.second > int(tech.size())) ok_cb = false;
                        else if (__builtin_expect(umi_dead_mask == 0, 1)) {
                            umi_tmp.assign(tech, umi_span.first, umi_span.second - umi_span.first);
                            if (umi_span.second <= int(tech_q.size()))
                                umiq_tmp.assign(tech_q, umi_span.first, umi_span.second - umi_span.first);
                        } else {
                            const int ulen_raw = umi_span.second - umi_span.first;
                            const bool has_tq = (umi_span.second <= int(tech_q.size()));
                            for (int uj = 0; uj < ulen_raw; ++uj) {
                                if (uj < 64 && ((umi_dead_mask >> uj) & 1ULL)) continue;
                                umi_tmp.push_back(tech[umi_span.first + uj]);
                                if (has_tq) umiq_tmp.push_back(tech_q[umi_span.first + uj]);
                            }
                        }
                    }
                }
                if (ok_cb && cb_has_valid_bases(cb_tmp) && umi_is_valid(umi_tmp, umiq_tmp, umi_qual_uniform) && cdna.size() >= 20) {
                    uint64_t io = write_sam ? dst.append(id1.data(), id1.size()) : 0;
                    uint64_t co = dst.append(cb_tmp.data(), cb_tmp.size());
                    uint64_t uo = dst.append(umi_tmp.data(), umi_tmp.size());
                    uint64_t so = dst.append_read(cdna, cdna_q, 0);
                    dst.recs.push_back({io, co, uo, so, write_sam ? uint32_t(id1.size()) : 0U, uint32_t(cb_tmp.size()), uint32_t(umi_tmp.size()), uint32_t(cdna.size())});
                    dst.recs.back().has_qual = cdna_q.size() == cdna.size();
                    dst.recs.back().cache_slot = cache_slot;
                }
            }
        };

        MolAccumulator mol_acc, internal_acc, full_iso_acc;
        mol_acc.single_gene_eq_id.assign(idx.gtf.genes.size(), UINT32_MAX);
        if (is_ss3) {
            internal_acc.single_gene_eq_id.assign(idx.gtf.genes.size(), UINT32_MAX);
            if (compute_isoforms) full_iso_acc.single_gene_eq_id.assign(idx.gtf.genes.size(), UINT32_MAX);
        }
        for (uint32_t sh = 0; sh < MolAccumulator::N_SHARDS; ++sh) mol_acc.cb_counts_sh[sh].reserve(4096);
        auto side = begin_sidecar(vh, mol_acc, internal_acc);

        struct BatchHit {
            uint32_t rec_idx;
            uint64_t cb_pk;
            uint64_t umi_pk;
            uint32_t g_off, g_len;
            uint32_t t_off, t_len;
            uint8_t status;
            uint8_t genic_q8;
            float pep;
            uint16_t evidence;
        };
        const VernierThreadPlan th_plan = vernier_thread_plan(nt, is_sra);
        const int gz_r2_budget = th_plan.gz_r2;
        const int gz_r1_budget = th_plan.gz_r1;
        const int nt_work = th_plan.nt_work;
        struct LocalEqTable {
            using GeneEqKey = MolAccumulator::GeneEqKey;
            using GeneEqKeyHash = MolAccumulator::GeneEqKeyHash;
            std::vector<uint32_t> single_gene_id;
            std::unordered_map<GeneEqKey, uint32_t, GeneEqKeyHash> multi_gene;
            std::vector<GeneEqKey> gene_keys;
            std::vector<uint32_t> single_tx_id;
            std::unordered_map<std::vector<uint32_t>, uint32_t, VecU32Hash> multi_tx;
            std::vector<std::vector<uint32_t>> tx_keys;
            void clear() {
                single_gene_id.clear(); multi_gene.clear(); gene_keys.clear();
                single_tx_id.clear(); multi_tx.clear(); tx_keys.clear();
            }
            uint32_t intern_gene(const uint32_t* gp, uint32_t gl, uint8_t status, const uint8_t* mp, const uint8_t* wp, uint8_t gq8) {
                if (__builtin_expect(gl == 1 && gq8 == 255, 1)) {
                    const uint32_t g = gp[0];
                    if (__builtin_expect(g >= single_gene_id.size(), 0)) single_gene_id.resize(g + 1024, UINT32_MAX);
                    uint32_t& id = single_gene_id[g];
                    if (__builtin_expect(id == UINT32_MAX, 0)) {
                        id = static_cast<uint32_t>(gene_keys.size());
                        GeneEqKey k; k.genes.assign(1, g); k.genic_q8 = 255;
                        gene_keys.push_back(std::move(k));
                    }
                    return id;
                }
                GeneEqKey key;
                key.genes.assign(gp, gp + gl);
                key.genic_q8 = gq8;
                if (gl > 1 || gq8 < 255) {
                    if (mp) key.masks.assign(mp, mp + gl);
                    else key.masks.assign(gl, static_cast<uint8_t>(1u << std::min<uint8_t>(2, status)));
                }
                if (gl > 1 && wp) {
                    bool all_255 = true;
                    for (uint32_t i = 0; i < gl; ++i) if (wp[i] != 255) { all_255 = false; break; }
                    if (!all_255) key.weights.assign(wp, wp + gl);
                }
                auto [it, ins] = multi_gene.emplace(std::move(key), static_cast<uint32_t>(gene_keys.size()));
                if (ins) gene_keys.push_back(it->first);
                return it->second;
            }
            uint32_t intern_tx(const uint32_t* tp, uint32_t tl) {
                if (tl == 0) return UINT32_MAX;
                if (__builtin_expect(tl == 1, 1)) {
                    const uint32_t t = tp[0];
                    if (__builtin_expect(t >= single_tx_id.size(), 0)) single_tx_id.resize(t + 4096, UINT32_MAX);
                    uint32_t& id = single_tx_id[t];
                    if (__builtin_expect(id == UINT32_MAX, 0)) {
                        id = static_cast<uint32_t>(tx_keys.size());
                        tx_keys.emplace_back(1, t);
                    }
                    return id;
                }
                std::vector<uint32_t> v(tp, tp + tl);
                auto [it, ins] = multi_tx.emplace(std::move(v), static_cast<uint32_t>(tx_keys.size()));
                if (ins) tx_keys.push_back(it->first);
                return it->second;
            }
        };
        struct LocalRec {
            PackedRec rec;
            uint8_t sh;
        };
        struct ThreadBatch {
            std::vector<BatchHit> hits;
            std::vector<uint32_t> g_buf, t_buf;
            std::vector<uint8_t> gm_buf, gw_buf;
            LocalEqTable local_eq;
            std::vector<uint32_t> g_remap, t_remap;
            std::vector<LocalRec> local_recs;
            struct Outside { OutsideRec r; uint32_t rec_idx; };       // rec_idx: a barcode or UMI too long for 64 bits is read there
            std::vector<uint64_t> hit_words, rec_words;               // with a sidecar: the words of hits and local_recs
            std::vector<Outside> outside;
            uint64_t umi_base_cnt[4]{};
            uint64_t umi_len_sum = 0, umi_n_obs = 0;
            size_t min_umi_len = SIZE_MAX, max_umi_len = 0;
        };
        std::vector<ThreadBatch> tls_b(static_cast<size_t>(nt_work));
        for (auto& a : tls_b) { a.hits.reserve(256); a.g_buf.reserve(512); a.gm_buf.reserve(512); a.gw_buf.reserve(512); a.t_buf.reserve(512); a.local_recs.reserve(BATCH / static_cast<size_t>(nt_work) + 256); }
        std::vector<MoleculeRun> pending[MolAccumulator::N_SHARDS];
        std::vector<PackedRec> stage_shards[MolAccumulator::N_SHARDS];
        for (uint32_t sh = 0; sh < MolAccumulator::N_SHARDS; ++sh) stage_shards[sh].reserve(BATCH / MolAccumulator::N_SHARDS + 256);
        std::vector<std::string> tls_sam(static_cast<size_t>(nt_work));
        std::vector<uint64_t> tls_sam_cnt(static_cast<size_t>(nt_work), 0ULL);
        std::unique_ptr<ReadCache> cache;
        ReadSchedule schedule;

        PilotCalibration cal{};
        double t0 = 0.0;
        uint64_t eff_spot_start = spot_start;
        uint64_t eff_spot_end = spot_end;

        QualityContrast contrast;                            // settled from the order-free calibration reads
        std::vector<std::string> calibration_reads, calibration_quals;
        std::unique_ptr<VernierIndex::Projection> projection;
        // Seekable inputs already visit the whole library for calibration.
        // A pipe, an unobserved second cDNA segment or an in-memory index
        // stays on the complete reader.
        const auto start_plan = [&] {
            if (idx.v4) {
                idx.release_resident();
                projection = std::make_unique<VernierIndex::Projection>(idx);
                if (!projection->begin(nt, {}, write_sam)) projection.reset();
                if (projection && !is_smartseq && !is_ss3 && !write_sam && !compute_isoforms) {
                    schedule.begin(std::min<size_t>(idx.genome.bits.size() * sizeof(uint64_t), 640ULL << 20));
                }
                return;
            }
            if (idx.mmap_fd < 0 || !idx.is_ver6 || is_smartseq || is_ss3) return;
            idx.release_resident();
            projection = std::make_unique<VernierIndex::Projection>(idx);
            if (!projection->begin(nt_work, mol_acc.spill_prefix)) projection.reset();
            if (projection && !write_sam && !compute_isoforms) schedule.begin(idx.genome.bits.size() * sizeof(uint64_t));
        };
        PacketTeam workers(nt_work, true);
        // An earlier call may have left more OpenMP threads than nt_work: shrink the pool before gzip readers start.
        workers.run([](int) {});
        const auto merge_words = [&] {
            if (projection && !projection->merge(workers)) projection.reset();
        };
        SharedSample voters;
        const auto calibrate = [&](const std::vector<std::string>& pilot) {
            schedule.build(mol_acc.spill_prefix, nt_work, 2 * BATCH, idx.v4 != nullptr);
            if (projection && projection->is_direct_v4()) {
                projection->observe_calibration_set(pilot);
                voters.for_each([&](const std::string& vs) { projection->observe_raw_only(vs); });
            }
            if (projection && !projection->build(nt_work)) projection.reset();
            // Fragments without a tag, in a library where others carry one, are read from either end.
            cal = run_pilot_calibration(pilot, idx, static_cast<int8_t>(protocol_strand), nt_work, !is_smartseq && !is_ss3, [&] { return voters.take(); }, projection.get(), &workers);
            voters = SharedSample{};
            if (projection) projection->check();
            calibration_reads = pilot;
        };
        struct alignas(64) Counts { uint64_t mapped, assigned, spliced, unspliced, ambiguous, ig_umi, ig_int; };
        std::vector<Counts> counts{static_cast<size_t>(nt_work)};
        const auto drain_outside = [&](ThreadBatch& ar, const PairBatch& batch) {
            const char* text = batch.data.data();
            for (auto& o : ar.outside) {
                if (o.rec_idx != UINT32_MAX) {
                    const auto& rec = batch.recs[o.rec_idx];
                    const std::string cb(text + rec.cb_off, rec.cb_len), umi(text + rec.umi_off, rec.umi_len);
                    if (!pack_dna_inline(cb, o.r.cb_pk)) o.r.cb_pk = SideStore::pooled(cb, side->cb_pool, side->cb_at);
                    if (!pack_dna_inline(umi, o.r.umi_pk)) o.r.umi_pk = SideStore::pooled(umi, side->umi_pool, side->umi_at);
                }
                side->add_outside(MolAccumulator::shard_for_inline(o.r.cb_pk), o.r);
            }
            ar.outside.clear();
        };
        struct DeferredHit {
            std::string canon_seq;
            std::string cb_str, umi_str; // populated only when is_ss3 || >28bp fallback
            uint64_t cb_pk = UINT64_MAX, umi_pk = UINT64_MAX;
            double eff_score = 0.0, base_thr = 0.0;
            uint32_t g_off = 0, g_len = 0, t_off = 0, t_len = 0;
            uint16_t umi_len = 0, evidence = 0;
            uint8_t umi_cnt[4]{};
            uint8_t status = 0, genic_q8 = 0, is_internal = 0;
            uint64_t word = SideWord::NONE;                  // what the read adds to a sidecar, once it is accepted
        };
        struct DeferredTLS {
            std::vector<DeferredHit> items;
            std::vector<uint32_t> g_buf, t_buf;
            std::vector<uint8_t> gm_buf, gw_buf;
        };
        std::vector<DeferredTLS> tls_def(static_cast<size_t>(nt_work));

        auto flush_deferred_decoys = [&]() {
            size_t tot_def = 0;
            for (const auto& td : tls_def) tot_def += td.items.size();
            if (!tot_def) return;

            std::unordered_map<std::string, uint32_t> seq_to_id;
            seq_to_id.reserve(tot_def / 2 + 16);
            std::vector<std::string> unique_canon;
            unique_canon.reserve(tot_def / 2 + 16);
            std::vector<double> seq_base_thr;
            seq_base_thr.reserve(tot_def / 2 + 16);
            std::vector<std::vector<uint32_t>> item_seq_ids(static_cast<size_t>(nt_work));
            for (int t_i = 0; t_i < nt_work; ++t_i) {
                const auto& items = tls_def[size_t(t_i)].items;
                auto& ids = item_seq_ids[size_t(t_i)];
                ids.resize(items.size());
                for (size_t i = 0; i < items.size(); ++i) {
                    auto [it, ins] = seq_to_id.try_emplace(items[i].canon_seq, uint32_t(unique_canon.size()));
                    if (ins) {
                        unique_canon.push_back(items[i].canon_seq);
                        seq_base_thr.push_back(items[i].base_thr);
                    }
                    ids[i] = it->second;
                }
            }
            seq_to_id.clear();

            const size_t n_uniq = unique_canon.size();
            std::vector<std::string> shufs(n_uniq);
            VernierIndex::Projection dec_proj(idx);
            dec_proj.begin(nt_work, {}, false);
            #pragma omp parallel for num_threads(nt_work) schedule(static)
            for (size_t i = 0; i < n_uniq; ++i) {
                shufs[i] = eulerian_dinuc_shuffle(unique_canon[i], 99991ULL + fnv1a_hash(unique_canon[i]));
                dec_proj.observe_raw_only(shufs[i]);
            }
            std::vector<std::string>().swap(unique_canon);
            dec_proj.build(nt_work);

            std::vector<double> dec_scores(n_uniq, 0.0);
            #pragma omp parallel for num_threads(nt_work) schedule(dynamic, 16)
            for (size_t i = 0; i < n_uniq; ++i) {
                auto rs = align_read_fast(shufs[i], idx, cal.sm, 0, false, false,
                                          seq_base_thr[i] - PilotCalibration::ALPHA_BITS, true, &dec_proj);
                if (rs.mapped) {
                    size_t sn = 0;
                    dec_scores[i] = std::max(0.0, rs.score + mdl_null_adjustment_bits(shufs[i], rs, idx.genome.bg_freq, sn));
                }
            }
            std::vector<std::string>().swap(shufs);
            idx.release_resident();

            for (uint32_t sh = 0; sh < MolAccumulator::N_SHARDS; ++sh) stage_shards[sh].clear();
            uint64_t add_bg = 0;
            std::vector<uint32_t> tmp_g, tmp_t;
            std::vector<uint8_t> tmp_gm, tmp_gw;
            for (int t_i = 0; t_i < nt_work; ++t_i) {
                auto& td = tls_def[size_t(t_i)];
                const auto& ids = item_seq_ids[size_t(t_i)];
                for (size_t i = 0; i < td.items.size(); ++i) {
                    const auto& dh = td.items[i];
                    const double thr = std::max(dh.base_thr, dec_scores[ids[i]] + PilotCalibration::ALPHA_BITS);
                    if (dh.eff_score < thr) continue;
                    mapped_reads++;
                    if (dh.g_len == 0) {
                        if (is_ss3 && dh.is_internal) intergenic_internal_reads++; else intergenic_umi_reads++;
                        if (side) {
                            const uint64_t cb = dh.cb_pk != UINT64_MAX ? dh.cb_pk : SideStore::pooled(dh.cb_str, side->cb_pool, side->cb_at);
                            const uint64_t umi = dh.umi_pk != UINT64_MAX ? dh.umi_pk : SideStore::pooled(dh.umi_str, side->umi_pool, side->umi_at);
                            side->add_outside(MolAccumulator::shard_for_inline(cb), {cb, umi, dh.word});
                        }
                        continue;
                    }
                    gene_assigned++;
                    add_bg++;
                    if (dh.status == 0) n_spliced++;
                    else if (dh.status == 1) n_unspliced++;
                    else n_ambig++;
                    const float pep = static_cast<float>(1.0 / (1.0 + std::exp(0.693147 * std::clamp(dh.eff_score - thr, -60.0, 60.0))));
                    if (!is_ss3 && dh.umi_len > 0) {
                        mol_acc.umi_n_obs++;
                        mol_acc.umi_len_sum += dh.umi_len;
                        if (dh.umi_len < mol_acc.min_umi_len) mol_acc.min_umi_len = dh.umi_len;
                        if (dh.umi_len > mol_acc.max_umi_len) mol_acc.max_umi_len = dh.umi_len;
                        for (int b = 0; b < 4; ++b) mol_acc.umi_base_cnt[b] += dh.umi_cnt[b];
                    }
                    if (__builtin_expect(is_ss3, 0)) {
                        tmp_g.assign(td.g_buf.begin() + dh.g_off, td.g_buf.begin() + dh.g_off + dh.g_len);
                        tmp_gm.assign(td.gm_buf.begin() + dh.g_off, td.gm_buf.begin() + dh.g_off + dh.g_len);
                        tmp_gw.assign(td.gw_buf.begin() + dh.g_off, td.gw_buf.begin() + dh.g_off + dh.g_len);
                        if (compute_isoforms && dh.t_len > 0) tmp_t.assign(td.t_buf.begin() + dh.t_off, td.t_buf.begin() + dh.t_off + dh.t_len);
                        else tmp_t.clear();
                        if (dh.is_internal) {
                            internal_acc.add(dh.cb_str, "", tmp_g, tmp_t, dh.status, pep, &tmp_gm, &tmp_gw, dh.evidence, dh.genic_q8, dh.word);
                            if (compute_isoforms) full_iso_acc.add(dh.cb_str, "", tmp_g, tmp_t, dh.status, pep, &tmp_gm, &tmp_gw, dh.evidence, dh.genic_q8);
                        } else {
                            mol_acc.add(dh.cb_str, dh.umi_str, tmp_g, tmp_t, dh.status, pep, &tmp_gm, &tmp_gw, dh.evidence, dh.genic_q8, dh.word);
                            if (compute_isoforms) full_iso_acc.add(dh.cb_str, "", tmp_g, tmp_t, dh.status, pep, &tmp_gm, &tmp_gw, dh.evidence, dh.genic_q8);
                        }
                    } else {
                        uint64_t cb_pk = (dh.cb_pk != UINT64_MAX) ? dh.cb_pk : mol_acc.encode_cb(dh.cb_str);
                        uint64_t umi_pk = (dh.umi_pk != UINT64_MAX) ? dh.umi_pk : mol_acc.encode_umi(dh.umi_str);
                        uint32_t gid = mol_acc.intern_gene_eq_raw(
                            td.g_buf.data() + dh.g_off, dh.g_len, dh.status,
                            td.gm_buf.data() + dh.g_off, td.gw_buf.data() + dh.g_off, dh.genic_q8);
                        uint32_t tid_eq = (compute_isoforms && dh.t_len > 0)
                            ? mol_acc.intern_tx_eq_raw(td.t_buf.data() + dh.t_off, dh.t_len) : UINT32_MAX;
                        uint32_t sh = mol_acc.shard_for(cb_pk);
                        stage_shards[sh].push_back({cb_pk, umi_pk, gid, tid_eq, PackedRec::with(dh.status, dh.evidence), pep});
                        if (side) mol_acc.side[sh].push(dh.word);
                    }
                }
                td.items.clear(); td.g_buf.clear(); td.gm_buf.clear(); td.gw_buf.clear(); td.t_buf.clear();
            }
            if (!is_ss3 && add_bg > 0) {
                for (size_t sh = 0; sh < MolAccumulator::N_SHARDS; ++sh) {
                    const auto& stg = stage_shards[sh];
                    if (stg.empty()) continue;
                    auto& cm = mol_acc.cb_counts_sh[sh];
                    for (const auto& pr : stg) cm[pr.cb_pk]++;
                    if (!mol_acc.spilled) pending[sh].emplace_back(stg);
                    else {
                        auto& buf = mol_acc.shard_bufs[sh];
                        buf.insert(buf.end(), stg.begin(), stg.end());
                        if (buf.size() >= 8192) mol_acc.flush_shard_to_disk(uint32_t(sh));
                    }
                    stage_shards[sh].clear();
                }
                mol_acc.total_recs += add_bg;
                if (!mol_acc.spilled && mol_acc.total_recs >= mol_acc.spill_threshold) {
                    for (uint32_t sh = 0; sh < MolAccumulator::N_SHARDS; ++sh) {
                        for (auto& run : pending[sh]) {
                            run.append(mol_acc.shard_bufs[sh]);
                            mol_acc.flush_shard_to_disk(sh);
                        }
                        pending[sh].clear();
                        mol_acc.flush_shard_to_disk(sh);
                    }
                    mol_acc.trigger_spill();
                }
            }
        };

        auto process_batch = [&](PairBatch& batch) {
            if (batch.empty()) return;
            // CIGARs and transcript lists are not kept in the cache.
            if (!cache) {
                const size_t max_v4_slots = (64ULL << 20) / ReadCache::line;
                const size_t fallback_slots = idx.v4 ? max_v4_slots : (size_t(1) << ReadCache::direct_bits);
                size_t slots = schedule.ready() ? schedule.slots(ReadCache::line) : fallback_slots;
                if (idx.v4) slots = std::min(slots, max_v4_slots);
                cache = std::make_unique<ReadCache>((write_sam || compute_isoforms) ? 0 : slots, side != nullptr);
            }
            ReadCache& read_cache = *cache;
            if (projection) projection->activate(batch.first, batch.last);
            if (!contrast.decided) contrast.decide(calibration_reads, calibration_quals, idx, cal, nt_work, projection.get(), &workers);
            uint64_t bm = 0, bg = 0, bs = 0, bu = 0, ba = 0;
            const char* bdata = batch.data.data();
            const size_t nrec = batch.size();
            std::atomic<size_t> next{0};
            workers.run([&](int tid) {
                uint64_t bm = 0, bg = 0, bs = 0, bu = 0, ba = 0, big_u = 0, big_i = 0;
                auto& ar = tls_b[tid];
                ar.hits.clear(); ar.g_buf.clear(); ar.gm_buf.clear(); ar.gw_buf.clear(); ar.t_buf.clear();
                ar.local_recs.clear();
                ar.hit_words.clear(); ar.rec_words.clear(); ar.outside.clear();
                ar.umi_base_cnt[0] = ar.umi_base_cnt[1] = ar.umi_base_cnt[2] = ar.umi_base_cnt[3] = 0;
                ar.umi_len_sum = 0; ar.umi_n_obs = 0; ar.min_umi_len = SIZE_MAX; ar.max_umi_len = 0;
                auto& lsam = tls_sam[tid];
                uint64_t lsam_n = 0;
                // Reads are looked up and seeded in small groups so that their waits on memory overlap.
                constexpr size_t GROUP = 16;
                std::string grp_seq[GROUP];
                const std::string* todo_seq[GROUP];
                size_t seed_of[GROUP];                     // which of the group's seed lists belongs to a read
                size_t slot[GROUP];
                const char* qual[GROUP];
                ReadCache::Result res[GROUP];
                bool known[GROUP], eligible[GROUP];
                uint64_t words[GROUP]{};
                static thread_local VernierIndex::ReadSeeds grp[GROUP];
                // Claim the same pair of prefetch groups as one unit.
                for (;;) {
                    const size_t lo = next.fetch_add(2 * GROUP, std::memory_order_relaxed);
                    if (lo >= nrec) break;
                    for (size_t g0 = lo; g0 < std::min(lo + 2 * GROUP, nrec); g0 += GROUP) {
                const size_t g_n = std::min(GROUP, nrec - g0);
                auto strand_of = [&](size_t g) -> int8_t { const int8_t st = batch.recs[g0 + g].read_strand; return (st == 99) ? cal.inferred_strand : st; };
                for (size_t g = 0; g < g_n; ++g) {
                    const auto& rec = batch.recs[g0 + g];
                    grp_seq[g].assign(bdata + rec.cdna_off, rec.cdna_len);
                    qual[g] = rec.has_qual ? bdata + rec.cdna_off + rec.cdna_len : nullptr;
                    eligible[g] = !write_sam && read_cache.on() && (!schedule.ready() || rec.cache_slot);
                    if (eligible[g]) {
                        const size_t hint = rec.cache_slot ? rec.cache_slot - 1U : mix64(fnv1a_hash(grp_seq[g]));
                        slot[g] = read_cache.prefetch(hint);
                    }
                }
                size_t n_todo = 0;
                for (size_t g = 0; g < g_n; ++g) {
                    known[g] = eligible[g] && read_cache.get(slot[g], grp_seq[g], strand_of(g), qual[g], *contrast.test, res[g], &words[g]);
                    if (!known[g]) { seed_of[g] = n_todo; todo_seq[n_todo++] = &grp_seq[g]; }
                }
                idx.seed_reads(todo_seq, n_todo, grp, projection.get());
                for (size_t g = 0; g < g_n; ++g) {
                    const size_t i = g0 + g;
                    const auto& rec = batch.recs[i];
                    const std::string& seq_tmp = grp_seq[g];
                    ReadCache::Result& o = res[g];
                    const uint32_t* genes = o.genes;
                    const uint8_t *masks = o.mask, *weights = o.weight;
                    uint32_t gl = o.n_genes;
                    const uint32_t* txs = nullptr;
                    uint32_t tl = 0;
                    AlignmentResult r;
                    if (!known[g]) {
                        r = align_seeded(seq_tmp, grp[seed_of[g]], idx, cal.sm, strand_of(g), write_sam, compute_isoforms != 0, cal.threshold_for_len(seq_tmp.size()));
                        const bool can_defer = !write_sam && projection && projection->is_direct_v4() && !projection->has_decoys();
                        double def_eff = 0.0, def_thr = 0.0;
                        if (!apply_null_gate_or_defer(seq_tmp, r, idx, cal, projection.get(), can_defer, &def_eff, &def_thr)) {
                            uint16_t def_ev = SourceTest::Evidence{}.bits();
                            if (!r.gene_hits.empty()) {
                                def_ev = source_evidence(seq_tmp, qual[g], contrast.flat_q, *contrast.test, r,
                                                         idx, cal, strand_of(g), projection.get(), nullptr).bits();
                            }
                            auto& td = tls_def[size_t(tid)];
                            DeferredHit dh{};
                            std::string rc_s = rc_dna_canon(seq_tmp);
                            dh.canon_seq = (seq_tmp < rc_s) ? seq_tmp : std::move(rc_s);
                            dh.eff_score = def_eff;
                            dh.base_thr = def_thr;
                            dh.evidence = def_ev;
                            dh.status = r.splice_status;
                            dh.genic_q8 = r.genic_q8;
                            dh.is_internal = rec.is_internal ? 1 : 0;
                            const uint32_t d_gl = static_cast<uint32_t>(r.gene_hits.size());
                            if (side) {
                                dh.word = side_word_of(r, seq_tmp, idx, cal.sm, strand_of(g), *side);
                                if (d_gl == 0) {
                                    if (!pack_dna_inline_ptr(bdata + rec.cb_off, rec.cb_len, dh.cb_pk)) { dh.cb_pk = UINT64_MAX; dh.cb_str.assign(bdata + rec.cb_off, rec.cb_len); }
                                    if (!pack_dna_inline_ptr(bdata + rec.umi_off, rec.umi_len, dh.umi_pk)) { dh.umi_pk = UINT64_MAX; dh.umi_str.assign(bdata + rec.umi_off, rec.umi_len); }
                                }
                            }
                            if (d_gl > 0) {
                                if (r.gene_splice_mask.size() != d_gl) r.gene_splice_mask.assign(d_gl, static_cast<uint8_t>(1u << std::min<uint8_t>(2, r.splice_status)));
                                if (r.gene_weight_q8.size() != d_gl) r.gene_weight_q8.assign(d_gl, uint8_t(255));
                                dh.g_off = static_cast<uint32_t>(td.g_buf.size());
                                dh.g_len = d_gl;
                                td.g_buf.insert(td.g_buf.end(), r.gene_hits.begin(), r.gene_hits.end());
                                td.gm_buf.insert(td.gm_buf.end(), r.gene_splice_mask.begin(), r.gene_splice_mask.end());
                                td.gw_buf.insert(td.gw_buf.end(), r.gene_weight_q8.begin(), r.gene_weight_q8.end());
                                if (compute_isoforms && !r.tx_hits.empty()) {
                                    dh.t_off = static_cast<uint32_t>(td.t_buf.size());
                                    dh.t_len = static_cast<uint32_t>(r.tx_hits.size());
                                    td.t_buf.insert(td.t_buf.end(), r.tx_hits.begin(), r.tx_hits.end());
                                }
                                if (__builtin_expect(is_ss3, 0)) {
                                    dh.cb_str.assign(bdata + rec.cb_off, rec.cb_len);
                                    dh.umi_str.assign(bdata + rec.umi_off, rec.umi_len);
                                } else {
                                    if (!pack_dna_inline_ptr(bdata + rec.cb_off, rec.cb_len, dh.cb_pk))
                                        dh.cb_str.assign(bdata + rec.cb_off, rec.cb_len);
                                    const char* up = bdata + rec.umi_off;
                                    const size_t ul = rec.umi_len;
                                    if (!pack_dna_inline_ptr(up, ul, dh.umi_pk))
                                        dh.umi_str.assign(up, ul);
                                    dh.umi_len = static_cast<uint16_t>(ul);
                                    for (size_t ui = 0; ui < ul; ++ui) {
                                        uint8_t ub = base2bit(up[ui]);
                                        if (ub < 4 && dh.umi_cnt[ub] < 255) dh.umi_cnt[ub]++;
                                    }
                                }
                            }
                            td.items.push_back(std::move(dh));
                            continue;
                        }
                        const std::string* replay = nullptr;
                        uint16_t evidence = SourceTest::Evidence{}.bits();
                        if (r.mapped && !r.gene_hits.empty()) {
                            evidence = source_evidence(seq_tmp, qual[g], contrast.flat_q, *contrast.test, r,
                                                       idx, cal, strand_of(g), projection.get(), &replay).bits();
                        }
                        o = ReadCache::Result{};
                        o.evidence = evidence;
                        o.mapped = r.mapped ? 1 : 0;
                        gl = 0;
                        if (r.mapped) {
                            o.status = r.splice_status;
                            o.genic_q8 = r.genic_q8;
                            o.pep = static_cast<float>(r.pep);
                            gl = static_cast<uint32_t>(r.gene_hits.size());
                            if (r.gene_splice_mask.size() != gl) r.gene_splice_mask.assign(gl, static_cast<uint8_t>(1u << std::min<uint8_t>(2, r.splice_status)));
                            if (r.gene_weight_q8.size() != gl) r.gene_weight_q8.assign(gl, uint8_t(255));
                            genes = r.gene_hits.data(); masks = r.gene_splice_mask.data(); weights = r.gene_weight_q8.data();
                            txs = r.tx_hits.data(); tl = static_cast<uint32_t>(r.tx_hits.size());
                            if (side) words[g] = side_word_of(r, seq_tmp, idx, cal.sm, strand_of(g), *side);
                        }
                        if (eligible[g] && gl <= ReadCache::max_genes) {
                            o.n_genes = static_cast<uint8_t>(gl);
                            std::copy(genes, genes + gl, o.genes);
                            std::copy(masks, masks + gl, o.mask);
                            std::copy(weights, weights + gl, o.weight);
                            read_cache.put(slot[g], seq_tmp, strand_of(g), rec.has_qual, o, replay, words[g]);
                        }
                    }
                    if (!o.mapped) continue;
                    bm++;
                    if (write_sam) {
                        auto srec = make_sam_stage_rec(
                            bdata + rec.id_off, rec.id_len, r, seq_tmp,
                            qual[g], rec.has_qual ? rec.cdna_len : 0U,
                            bdata + rec.cb_off, rec.cb_len,
                            bdata + rec.umi_off, rec.umi_len,
                            idx
                        );
                        SamStageFile::pack_record(lsam, srec);
                        lsam_n++;
                    }
                    if (side && gl == 0) {
                        OutsideRec x{0, 0, words[g]};
                        const bool fits = pack_dna_inline_ptr(bdata + rec.cb_off, rec.cb_len, x.cb_pk) && pack_dna_inline_ptr(bdata + rec.umi_off, rec.umi_len, x.umi_pk);
                        ar.outside.push_back({x, fits ? UINT32_MAX : static_cast<uint32_t>(i)});
                    }
                    if (gl == 0) { if (is_ss3 && rec.is_internal) big_i++; else big_u++; } else {
                        bg++;
                        if (o.status == 0) bs++;
                        else if (o.status == 1) bu++;
                        else ba++;
                        uint64_t cb_pk = UINT64_MAX, umi_pk = UINT64_MAX;
                        pack_dna_inline_ptr(bdata + rec.cb_off, rec.cb_len, cb_pk);
                        const char* up = bdata + rec.umi_off;
                        const size_t ul = rec.umi_len;
                        pack_dna_inline_ptr(up, ul, umi_pk);
                        if (ul > 0) {
                            ar.umi_n_obs++;
                            ar.umi_len_sum += ul;
                            if (ul < ar.min_umi_len) ar.min_umi_len = ul;
                            if (ul > ar.max_umi_len) ar.max_umi_len = ul;
                            for (size_t ui = 0; ui < ul; ++ui) {
                                uint8_t b = base2bit(up[ui]);
                                if (b < 4) ar.umi_base_cnt[b]++;
                            }
                        }
                        if (__builtin_expect(!is_ss3 && cb_pk != UINT64_MAX && umi_pk != UINT64_MAX, 1)) {
                            const uint32_t lgid = ar.local_eq.intern_gene(genes, gl, o.status, masks, weights, o.genic_q8);
                            const uint32_t ltid = (compute_isoforms && tl > 0) ? ar.local_eq.intern_tx(txs, tl) : UINT32_MAX;
                            const uint32_t sh = MolAccumulator::shard_for_inline(cb_pk);
                            ar.local_recs.push_back({{cb_pk, umi_pk, lgid, ltid, PackedRec::with(o.status, o.evidence), o.pep}, static_cast<uint8_t>(sh)});
                            if (side) ar.rec_words.push_back(words[g]);
                        } else {
                            const uint32_t go = static_cast<uint32_t>(ar.g_buf.size());
                            ar.g_buf.insert(ar.g_buf.end(), genes, genes + gl);
                            ar.gm_buf.insert(ar.gm_buf.end(), masks, masks + gl);
                            ar.gw_buf.insert(ar.gw_buf.end(), weights, weights + gl);
                            uint32_t to = 0;
                            if (compute_isoforms) {
                                to = static_cast<uint32_t>(ar.t_buf.size());
                                ar.t_buf.insert(ar.t_buf.end(), txs, txs + tl);
                            } else tl = 0;
                            ar.hits.push_back({static_cast<uint32_t>(i), cb_pk, umi_pk, go, gl, to, tl, o.status, o.genic_q8, o.pep, o.evidence});
                            if (side) ar.hit_words.push_back(words[g]);
                        }
                    }
                }
                }
                }
                tls_sam_cnt[tid] = lsam_n;
                counts[tid] = {bm, bg, bs, bu, ba, big_u, big_i};
            });
            uint64_t big_u = 0, big_i = 0;
            for (const auto& x : counts) {
                bm += x.mapped; bg += x.assigned; bs += x.spliced; bu += x.unspliced; ba += x.ambiguous;
                big_u += x.ig_umi; big_i += x.ig_int;
            }
            mapped_reads += bm; gene_assigned += bg; n_spliced += bs; n_unspliced += bu; n_ambig += ba;
            intergenic_umi_reads += big_u; intergenic_internal_reads += big_i;
            if (projection) projection->check();

            {
                size_t cur_def = 0;
                for (const auto& td : tls_def) cur_def += td.items.size();
                if (cur_def >= 2097152ULL) flush_deferred_decoys();
            }
            for (uint32_t sh = 0; sh < MolAccumulator::N_SHARDS; ++sh) stage_shards[sh].clear();
            if (__builtin_expect(is_ss3, 0)) {
                std::vector<uint32_t> tmp_g, tmp_t;
                std::vector<uint8_t> tmp_gm, tmp_gw;
                for (int t_i = 0; t_i < nt_work; ++t_i) {
                    auto& ar = tls_b[t_i];
                    if (side) drain_outside(ar, batch);
                    for (const auto& bh : ar.hits) {
                        const uint64_t word = side ? ar.hit_words[size_t(&bh - ar.hits.data())] : SideWord::NONE;
                        const auto& rec = batch.recs[bh.rec_idx];
                        std::string cb_s(bdata + rec.cb_off, rec.cb_len);
                        std::string umi_s(bdata + rec.umi_off, rec.umi_len);
                        tmp_g.assign(ar.g_buf.begin() + bh.g_off, ar.g_buf.begin() + bh.g_off + bh.g_len);
                        tmp_gm.assign(ar.gm_buf.begin() + bh.g_off, ar.gm_buf.begin() + bh.g_off + bh.g_len);
                        tmp_gw.assign(ar.gw_buf.begin() + bh.g_off, ar.gw_buf.begin() + bh.g_off + bh.g_len);
                        if (compute_isoforms && bh.t_len > 0) tmp_t.assign(ar.t_buf.begin() + bh.t_off, ar.t_buf.begin() + bh.t_off + bh.t_len);
                        else tmp_t.clear();
                        if (rec.is_internal) {
                            internal_acc.add(cb_s, "", tmp_g, tmp_t, bh.status, bh.pep, &tmp_gm, &tmp_gw, bh.evidence, bh.genic_q8, word);
                            if (compute_isoforms) full_iso_acc.add(cb_s, "", tmp_g, tmp_t, bh.status, bh.pep, &tmp_gm, &tmp_gw, bh.evidence, bh.genic_q8);
                        } else {
                            mol_acc.add(cb_s, umi_s, tmp_g, tmp_t, bh.status, bh.pep, &tmp_gm, &tmp_gw, bh.evidence, bh.genic_q8, word);
                            if (compute_isoforms) full_iso_acc.add(cb_s, "", tmp_g, tmp_t, bh.status, bh.pep, &tmp_gm, &tmp_gw, bh.evidence, bh.genic_q8);
                        }
                    }
                    ar.hits.clear(); ar.g_buf.clear(); ar.gm_buf.clear(); ar.gw_buf.clear(); ar.t_buf.clear();
                    if (write_sam && !tls_sam[t_i].empty()) { sam_stage.append_blob(tls_sam[t_i], tls_sam_cnt[t_i]); tls_sam[t_i].clear(); tls_sam_cnt[t_i] = 0; }
                }
                batch.clear();
                return;
            }
            for (int t_i = 0; t_i < nt_work; ++t_i) {
                auto& ar = tls_b[t_i];
                for (int b = 0; b < 4; ++b) mol_acc.umi_base_cnt[b] += ar.umi_base_cnt[b];
                mol_acc.umi_len_sum += ar.umi_len_sum;
                mol_acc.umi_n_obs += ar.umi_n_obs;
                if (ar.min_umi_len < mol_acc.min_umi_len) mol_acc.min_umi_len = ar.min_umi_len;
                if (ar.max_umi_len > mol_acc.max_umi_len) mol_acc.max_umi_len = ar.max_umi_len;
                auto& gr = ar.g_remap;
                const size_t g_prev = gr.size(), g_now = ar.local_eq.gene_keys.size();
                if (g_prev < g_now) {
                    gr.resize(g_now);
                    for (size_t k = g_prev; k < g_now; ++k) {
                        const auto& gk = ar.local_eq.gene_keys[k];
                        gr[k] = mol_acc.intern_gene_eq_raw(
                            gk.genes.data(), static_cast<uint32_t>(gk.genes.size()), 0,
                            gk.masks.empty() ? nullptr : gk.masks.data(),
                            gk.weights.empty() ? nullptr : gk.weights.data(),
                            gk.genic_q8
                        );
                    }
                }
                if (compute_isoforms) {
                    auto& tr = ar.t_remap;
                    const size_t t_prev = tr.size(), t_now = ar.local_eq.tx_keys.size();
                    if (t_prev < t_now) {
                        tr.resize(t_now);
                        for (size_t k = t_prev; k < t_now; ++k) {
                            const auto& tk = ar.local_eq.tx_keys[k];
                            tr[k] = mol_acc.intern_tx_eq_raw(tk.data(), static_cast<uint32_t>(tk.size()));
                        }
                    }
                }
                for (const auto& bh : ar.hits) {
                    uint64_t cb_pk = bh.cb_pk;
                    uint64_t umi_pk = bh.umi_pk;
                    if (__builtin_expect(cb_pk == UINT64_MAX, 0)) {
                        const auto& rec = batch.recs[bh.rec_idx];
                        cb_pk = mol_acc.encode_cb(std::string(bdata + rec.cb_off, rec.cb_len));
                    }
                    if (__builtin_expect(umi_pk == UINT64_MAX, 0)) {
                        const auto& rec = batch.recs[bh.rec_idx];
                        umi_pk = mol_acc.encode_umi(std::string(bdata + rec.umi_off, rec.umi_len));
                    }
                    uint32_t gid = mol_acc.intern_gene_eq_raw(
                        ar.g_buf.data() + bh.g_off, bh.g_len, bh.status,
                        ar.gm_buf.data() + bh.g_off, ar.gw_buf.data() + bh.g_off, bh.genic_q8);
                    uint32_t tid = (compute_isoforms && bh.t_len > 0)
                        ? mol_acc.intern_tx_eq_raw(ar.t_buf.data() + bh.t_off, bh.t_len) : UINT32_MAX;
                    uint32_t sh = mol_acc.shard_for(cb_pk);
                    stage_shards[sh].push_back({cb_pk, umi_pk, gid, tid, PackedRec::with(bh.status, bh.evidence), bh.pep});
                    if (side) mol_acc.side[sh].push(ar.hit_words[size_t(&bh - ar.hits.data())]);
                }
                const auto& tr_map = ar.t_remap;
                for (const auto& lr : ar.local_recs) {
                    PackedRec pr = lr.rec;
                    pr.g_eq_id = gr[pr.g_eq_id];
                    if (pr.t_eq_id != UINT32_MAX) pr.t_eq_id = tr_map[pr.t_eq_id];
                    stage_shards[lr.sh].push_back(pr);
                }
                if (side) {
                    for (size_t x = 0; x < ar.local_recs.size(); ++x) mol_acc.side[ar.local_recs[x].sh].push(ar.rec_words[x]);
                    drain_outside(ar, batch);
                }
                ar.local_recs.clear();
                ar.hits.clear(); ar.g_buf.clear(); ar.gm_buf.clear(); ar.gw_buf.clear(); ar.t_buf.clear();
                if (write_sam && !tls_sam[t_i].empty()) { sam_stage.append_blob(tls_sam[t_i], tls_sam_cnt[t_i]); tls_sam[t_i].clear(); tls_sam_cnt[t_i] = 0; }
            }
            workers.ranges(MolAccumulator::N_SHARDS, [&](size_t, size_t first, size_t last) {
                for (size_t sh = first; sh < last; ++sh) {
                    auto& stg = stage_shards[sh];
                    if (stg.empty()) continue;
                    auto& cm = mol_acc.cb_counts_sh[sh];
                    for (const auto& pr : stg) cm[pr.cb_pk]++;
                    if (!mol_acc.spilled) pending[sh].emplace_back(stg);
                    else {
                        auto& buf = mol_acc.shard_bufs[sh];
                        buf.insert(buf.end(), stg.begin(), stg.end());
                    }
                }
            });
            mol_acc.total_recs += bg;
            if (!mol_acc.spilled && mol_acc.total_recs >= mol_acc.spill_threshold) {
                for (uint32_t sh = 0; sh < MolAccumulator::N_SHARDS; ++sh) {
                    for (auto& run : pending[sh]) {
                        run.append(mol_acc.shard_bufs[sh]);
                        mol_acc.flush_shard_to_disk(sh);
                    }
                    pending[sh].clear();
                }
                mol_acc.trigger_spill();
#if defined(__GLIBC__)
                malloc_trim(0);
#endif
            } else if (mol_acc.spilled) {
                for (uint32_t sh = 0; sh < MolAccumulator::N_SHARDS; ++sh) {
                    if (mol_acc.shard_bufs[sh].size() >= 8192) mol_acc.flush_shard_to_disk(sh);
                }
            }
            batch.clear();
        };

        if (is_sra) {
            const std::string& sra_path = r1_paths[0];
            SraLayout slay = inspect_sra_layout(sra_path);
            if (segments_cstr && segments_cstr[0]) slay.choose(segments_cstr);
            if (!slay.is_paired && !is_smartseq) {
                throw std::runtime_error("Input .sra archive has only 1 read segment (not paired): " + sra_path);
            }
            if (has_spot_range) {
                if (spot_start >= slay.num_spots) {
                    throw std::runtime_error(
                        "--spot-range START (" + std::to_string(spot_start) +
                        ") is >= total spots (" + std::to_string(slay.num_spots) + ") in " + sra_path
                    );
                }
                eff_spot_start = spot_start;
                eff_spot_end = std::min<uint64_t>(spot_end, slay.num_spots);
            } else {
                eff_spot_start = 0;
                eff_spot_end = (max_reads > 0) ? std::min<uint64_t>(max_reads, slay.num_spots) : slay.num_spots;
            }

            const uint64_t pilot_end = (!has_spot_range && max_reads > 0)
                ? std::min<uint64_t>(max_reads, slay.num_spots)
                : slay.num_spots;
            const int cdna_seg = is_ss3
                ? ((ss3_tag_stream == 0) ? (slay.is_paired ? 1 : -1) : 0)
                : (is_smartseq ? 0 : ((cb_stream == 0) ? 1 : 0));

            const int p_nt = std::min<int>(nt_work, static_cast<int>(std::max<uint64_t>(1, pilot_end / 10000ULL)));
            std::vector<MinHashPilot> tls_mhp, tls_tech;
            tls_mhp.reserve(static_cast<size_t>(p_nt));
            for (int i = 0; i < p_nt; ++i) tls_mhp.emplace_back(1000);
            if (linked_refit) for (int i = 0; i < p_nt; ++i) tls_tech.emplace_back(4 * layout::PILOT);
            const int sra_ulen_chk = (!is_ss3 && !is_smartseq && !is_linked && umi_span.second > umi_span.first) ? (umi_span.second - umi_span.first) : 0;
            const uint64_t sra_full_umi_mask = (sra_ulen_chk > 0 && sra_ulen_chk <= 64) ? ((sra_ulen_chk == 64) ? ~0ULL : ((1ULL << sra_ulen_chk) - 1ULL)) : 0ULL;
            std::vector<uint64_t> tls_umi_acgt(static_cast<size_t>(p_nt), 0ULL);
            std::vector<uint8_t> tls_umi_any(static_cast<size_t>(p_nt), 0);
            std::string p_err;
            uint64_t pilot_spots_read = 0;
            // Preserve the contiguous calibration partitions and their row
            // order. After each group of BATCH spots reduce the observed
            // words, rather than keeping one record per seed for the run.
            start_plan();
            auto* tags = schedule.extend(eff_spot_end - eff_spot_start);
            std::vector<SraCursor> readers(static_cast<size_t>(p_nt));
            const uint64_t parts = uint64_t(p_nt);
            const uint64_t stride = (BATCH + parts - 1) / parts;
            const uint64_t longest = (pilot_end + parts - 1) / parts;
            std::mutex p_err_mu;
            std::vector<uint64_t> p_read_loc(static_cast<size_t>(p_nt), 0ULL);
            for (uint64_t base = 0; base < longest; base += stride) {
                std::fill(p_read_loc.begin(), p_read_loc.end(), 0ULL);
                workers.run([&](int part) {
                    if (part >= p_nt) return;
                    const uint64_t begin = pilot_end * uint64_t(part) / parts;
                    const uint64_t end = pilot_end * uint64_t(part + 1) / parts;
                    const uint64_t lo = begin + base, hi = std::min(end, lo + stride);
                    uint64_t loc_read = 0;
                    try {
                        auto& cur = readers[static_cast<size_t>(part)];
                        if (!base) cur.open(sra_path, slay, /*need_qual=*/false);
                        std::string ps, pq, dummy1, dummy2;
                        auto& lm = tls_mhp[static_cast<size_t>(part)];
                        for (uint64_t idx_s = lo; idx_s < hi; ++idx_s) {
                            int64_t rid = slay.first_row + static_cast<int64_t>(idx_s);
                            const int tech_seg_p = (!is_smartseq && !is_ss3)
                                ? ((cb_stream == 0) ? 0 : 1)
                                : ((idx.v4 && slay.is_paired && cdna_seg >= 0) ? (1 - cdna_seg) : -1);
                            if (cur.read_spot(rid, cdna_seg, tech_seg_p, false, false, ps, pq, dummy1, dummy2)) {
                                if ((is_smartseq || is_ss3) && projection && projection->is_direct_v4() && dummy1.size() >= 20) {
                                    projection->observe(dummy1, size_t(part));
                                }
                                loc_read++;
                                if (__builtin_expect(sra_full_umi_mask != 0ULL && tls_umi_acgt[static_cast<size_t>(part)] != sra_full_umi_mask, 0) &&
                                    tech_seg_p >= 0 && int(dummy1.size()) >= umi_span.second) {
                                    tls_umi_any[static_cast<size_t>(part)] = 1;
                                    uint64_t m_loc = tls_umi_acgt[static_cast<size_t>(part)];
                                    for (int uj = 0; uj < sra_ulen_chk; ++uj) {
                                        if (base2bit(dummy1[umi_span.first + uj]) < 4) m_loc |= (1ULL << uj);
                                    }
                                    tls_umi_acgt[static_cast<size_t>(part)] = m_loc;
                                }
                                if (ps.size() >= 20) {
                                    if (ask_strand) voters.add(dummy1, ps);
                                    const uint64_t key = MinHashPilot::canon_seq_hash(ps);
                                    if (idx_s >= eff_spot_start && idx_s < eff_spot_end) {
                                        const uint64_t row = idx_s - eff_spot_start;
                                        if (tags) tags[row] = uint32_t(key) ? uint32_t(key) : 1U;
                                        if (projection) projection->observe(ps, size_t(part), 1 + row / BATCH);
                                    }
                                    if (tech_seg_p >= 0 && !dummy1.empty()) {
                                        lm.consider_key(MinHashPilot::mol_key(dummy1, "", key), ps, {}, rid);
                                        if (!tls_tech.empty()) tls_tech[static_cast<size_t>(part)].consider(dummy1);
                                    }
                                    else lm.consider_key(key, ps, {}, rid);
                                }
                            }
                        }
                    } catch (const std::exception& e) {
                        const std::lock_guard<std::mutex> lk(p_err_mu);
                        if (p_err.empty()) p_err = e.what();
                    }
                    p_read_loc[static_cast<size_t>(part)] = loc_read;
                });
                for (uint64_t v : p_read_loc) pilot_spots_read += v;
                if (!p_err.empty()) throw std::runtime_error(p_err);
                merge_words();
            }
            readers.clear();
            if (pilot_spots_read != pilot_end) {
                throw std::runtime_error("Internal error: .sra pilot read count mismatch (" +
                                         std::to_string(pilot_spots_read) + " vs " + std::to_string(pilot_end) + ")");
            }
            MinHashPilot mhp(1000);
            for (auto& lm : tls_mhp) {
                for (const auto& it : lm.extract_items()) {
                    if (!it.rows.empty()) {
                        for (int64_t r_dup : it.rows) mhp.consider_key(it.key, it.seq, it.qual, r_dup);
                    } else {
                        mhp.consider_key(it.key, it.seq, it.qual, it.row);
                    }
                }
            }
            if (!tls_tech.empty()) refit_linked(linked, tls_tech, nt);
            uint64_t sra_umi_acgt = 0ULL;
            bool sra_umi_any = false;
            for (int part = 0; part < p_nt; ++part) {
                sra_umi_acgt |= tls_umi_acgt[static_cast<size_t>(part)];
                if (tls_umi_any[static_cast<size_t>(part)]) sra_umi_any = true;
            }
            if (sra_umi_any && sra_full_umi_mask != 0ULL && sra_umi_acgt != sra_full_umi_mask &&
                __builtin_popcountll(sra_umi_acgt) >= 4) {
                umi_dead_mask = sra_full_umi_mask ^ sra_umi_acgt;
            }
            if (need_tech_q) {
                SraCursor qcur;
                qcur.open(sra_path, slay, /*need_qual=*/true, 1ULL << 20);
                uint8_t q_lo = 255, q_hi = 0; uint64_t q_cnt = 0;
                const int tech_seg_q = need_q1 ? 0 : 1;
                std::string qs_tmp, qq_tmp, d1_tmp, d2_tmp;
                uint64_t q_end = std::min<uint64_t>(eff_spot_end, eff_spot_start + 4000ULL);
                for (uint64_t rid = eff_spot_start; rid < q_end; ++rid) {
                    if (qcur.read_spot(static_cast<int64_t>(rid), tech_seg_q, -1, true, false, qs_tmp, qq_tmp, d1_tmp, d2_tmp)) {
                        for (unsigned char qc : qq_tmp) {
                            if (qc < q_lo) q_lo = qc;
                            if (qc > q_hi) q_hi = qc;
                            q_cnt++;
                        }
                        if (q_lo < q_hi) break;
                    }
                }
                umi_qual_uniform = (q_cnt >= 32 && q_lo == q_hi);
                stream_qual_checked = true;
            }
            auto pilot_items = mhp.extract_items();
            std::vector<std::string> pilot;
            pilot.reserve(pilot_items.size());
            std::vector<std::pair<int64_t, size_t>> row_to_slot;
            for (size_t i = 0; i < pilot_items.size(); ++i) {
                pilot.push_back(std::move(pilot_items[i].seq));
                if (!pilot_items[i].rows.empty()) {
                    for (int64_t rid : pilot_items[i].rows) row_to_slot.emplace_back(rid, i);
                } else if (pilot_items[i].row >= 0) {
                    row_to_slot.emplace_back(pilot_items[i].row, i);
                }
            }
            std::sort(row_to_slot.begin(), row_to_slot.end());
            {   // the qualities of all copies of chosen pilot keys (exact canonical-min parity with FASTQ!)
                SraCursor qcur;
                qcur.open(sra_path, slay, /*need_qual=*/true, 4ULL << 20);
                calibration_quals.assign(pilot.size(), {});
                std::string qs, qq, none_s, none_q;
                for (const auto& [rid, i] : row_to_slot) {
                    if (!qcur.read_spot(rid, cdna_seg, -1, true, false, qs, qq, none_s, none_q)) continue;
                    if (qq.size() != pilot[i].size()) continue;
                    std::string qk = MinHashPilot::canon_qual_key(qs, qq);
                    if (calibration_quals[i].empty() || qk < calibration_quals[i]) calibration_quals[i] = std::move(qk);
                }
                for (size_t i = 0; i < pilot.size(); ++i) {
                    if (!calibration_quals[i].empty() && MinHashPilot::canon_seq_dir(pilot[i]) < 0) {
                        std::reverse(calibration_quals[i].begin(), calibration_quals[i].end());
                    }
                }
            }
            calibrate(pilot);

            t0 = omp_get_wtime();
            const std::string cell_label = file_stem(sra_path);
            const int r_nt = std::min<int>(nt_work, static_cast<int>(std::max<uint64_t>(1, (eff_spot_end - eff_spot_start) / 4096ULL)));
            std::vector<SraCursor> cursors(static_cast<size_t>(r_nt));
            for (int i = 0; i < r_nt; ++i) {
                cursors[static_cast<size_t>(i)].open(sra_path, slay, /*need_qual=*/slay.has_quality || need_tech_q);
            }
            std::vector<PairBatch> t_batches(static_cast<size_t>(r_nt));
            for (auto& tb : t_batches) {
                tb.recs.reserve(BATCH / static_cast<size_t>(r_nt) + 1024);
                tb.data.reserve((BATCH / static_cast<size_t>(r_nt) + 1024) * 140);
            }

            PairBatch cur_batch;
            cur_batch.recs.reserve(BATCH);
            cur_batch.data.reserve(BATCH * 140);

            for (uint64_t chunk_lo = eff_spot_start; chunk_lo < eff_spot_end; chunk_lo += BATCH) {
                const uint64_t chunk_hi = std::min<uint64_t>(chunk_lo + BATCH, eff_spot_end);
                const uint64_t chunk_n = chunk_hi - chunk_lo;
                const auto* slots = schedule.take(chunk_n);
                std::string r_err;
                uint64_t c_umi = 0, c_int = 0;

                uint64_t chunk_spots_read = 0;
                std::mutex r_err_mu;
                std::vector<uint64_t> loc_u(static_cast<size_t>(r_nt), 0ULL), loc_i(static_cast<size_t>(r_nt), 0ULL), loc_ld(static_cast<size_t>(r_nt), 0ULL), loc_r(static_cast<size_t>(r_nt), 0ULL);
                workers.run([&](int part) {
                    if (part >= r_nt) return;
                    auto& dst = t_batches[static_cast<size_t>(part)];
                    dst.clear();
                    uint64_t lo = chunk_lo + (chunk_n * static_cast<uint64_t>(part)) / static_cast<uint64_t>(r_nt);
                    uint64_t hi = chunk_lo + (chunk_n * static_cast<uint64_t>(part + 1)) / static_cast<uint64_t>(r_nt);
                    std::string id1, s1, q1, s2, q2, cb_tmp, umi_tmp, umiq_tmp;
                    uint64_t lu = 0, li = 0, lld = 0, lread = 0;
                    try {
                        const auto& cur = cursors[static_cast<size_t>(part)];
                        for (uint64_t sp_i = lo; sp_i < hi; ++sp_i) {
                            int64_t rid = slay.first_row + static_cast<int64_t>(sp_i);
                            if (!cur.read_spot(rid, 0, slay.is_paired ? 1 : -1, slay.has_quality || need_q1, slay.has_quality || need_q2, s1, q1, s2, q2)) {
                                throw std::runtime_error("libncbi-vdb: read failed at spot " + std::to_string(rid));
                            }
                            lread++;
                            if (write_sam) id1 = cell_label + "." + std::to_string(rid);
                            emit_pair_into(dst, cell_label, id1, s1, q1, id1, s2, q2, nullptr, cb_tmp, umi_tmp, umiq_tmp, lu, li, lld,
                                           slots ? slots[sp_i - chunk_lo] : 0);
                        }
                    } catch (const std::exception& e) {
                        const std::lock_guard<std::mutex> lk(r_err_mu);
                        if (r_err.empty()) r_err = e.what();
                    }
                    loc_u[static_cast<size_t>(part)] = lu;
                    loc_i[static_cast<size_t>(part)] = li;
                    loc_ld[static_cast<size_t>(part)] = lld;
                    loc_r[static_cast<size_t>(part)] = lread;
                });
                for (int t_i = 0; t_i < r_nt; ++t_i) {
                    c_umi += loc_u[static_cast<size_t>(t_i)];
                    c_int += loc_i[static_cast<size_t>(t_i)];
                    linked_decoded += loc_ld[static_cast<size_t>(t_i)];
                    chunk_spots_read += loc_r[static_cast<size_t>(t_i)];
                }
                if (!r_err.empty()) throw std::runtime_error(r_err);
                if (chunk_spots_read != chunk_n) {
                    throw std::runtime_error("Internal error: .sra batch read count mismatch (" +
                                             std::to_string(chunk_spots_read) + " vs " + std::to_string(chunk_n) + ")");
                }
                total_reads += chunk_spots_read;
                n_umi_reads += c_umi;
                n_internal_reads += c_int;

                cur_batch.clear();
                cur_batch.first = cur_batch.last = 1 + (chunk_lo - eff_spot_start) / BATCH;
                for (int t_i = 0; t_i < r_nt; ++t_i) {
                    const auto& tb = t_batches[static_cast<size_t>(t_i)];
                    if (tb.empty()) continue;
                    cur_batch.append(tb);
                }
                process_batch(cur_batch);
            }
        } else {
            PairBatch cur_batch, next_batch;
            cur_batch.recs.reserve(BATCH); cur_batch.data.reserve(BATCH * 140);
            size_t limit = BATCH;

            bool any_stream = false;
            for (const auto& p : r1_paths) if (is_non_seekable_path(p)) { any_stream = true; break; }
            if (!any_stream) {
                for (const auto& p : r2_paths) if (is_non_seekable_path(p)) { any_stream = true; break; }
            }
            // Files are decompressed ahead by a few threads and parsed in blocks; pipes are read in small steps, in order.
            // While reads are being aligned one decompressing thread per file and 8 mapping threads keeps up easily.
            using Blocks = FastqBlocks<GzFastqReader>;
            const size_t block_bytes = any_stream ? (size_t(1) << 20) : (size_t(1) << 22);
            auto open_blocks = [&](const std::string& p, int workers) { return std::make_unique<Blocks>(std::make_unique<GzFastqReader>(p, workers), block_bytes); };
            const int gz_p1_cdna = th_plan.gz_p1_cdna;
            const int gz_p1_tech = th_plan.gz_p1_tech;
            const int gz_single = th_plan.gz_single;
            // Construct Pass-2 FastqPairs lazily AFTER Pass-1 closes so Pass-1 and Pass-2 ParallelGzip pools never overlap!
            std::unique_ptr<FastqPairs<GzFastqReader>> pairs_ptr;
            auto ensure_pairs = [&]() -> FastqPairs<GzFastqReader>& {
                if (!pairs_ptr) {
                    pairs_ptr = std::make_unique<FastqPairs<GzFastqReader>>(
                        r1_paths.size(), [&](size_t i, int mate) { return open_blocks(mate ? r2_paths[i] : r1_paths[i], mate ? gz_r2_budget : gz_r1_budget); }
                    );
                }
                return *pairs_ptr;
            };
            const bool need_id2 = write_sam && (is_smartseq || is_ss3);
            auto fill_next = [&](PairBatch& dst, MinHashPilot* mhp_ptr) {
                auto& pairs = ensure_pairs();
                dst.clear();
                dst.first = 1 + total_reads / BATCH;
                std::string id1, s1, q1, id2, s2, q2, cb_tmp, umi_tmp, umiq_tmp;
                if (!stream_qual_checked && need_tech_q) {
                    struct RawP { std::string lbl, id1, s1, q1, id2, s2, q2; };
                    std::vector<RawP> pre;
                    pre.reserve(64);
                    uint8_t q_lo = 255, q_hi = 0; uint64_t q_cnt = 0;
                    while (pre.size() < 64 && (max_reads == 0 || total_reads < max_reads)) {
                        if (pairs.ready(1) == 0) break;
                        pairs.a->load(0, write_sam, true, id1, s1, q1);
                        pairs.b->load(0, need_id2, true, id2, s2, q2);
                        pairs.take(1);
                        total_reads++;
                        const std::string& tq = need_q1 ? q1 : q2;
                        for (unsigned char qc : tq) {
                            if (qc < q_lo) q_lo = qc;
                            if (qc > q_hi) q_hi = qc;
                            q_cnt++;
                        }
                        pre.push_back({file_stem(r1_paths[pairs.file()]), std::move(id1), std::move(s1), std::move(q1), std::move(id2), std::move(s2), std::move(q2)});
                        if (q_lo < q_hi) break;
                    }
                    umi_qual_uniform = (q_cnt >= 32 && q_lo == q_hi);
                    stream_qual_checked = true;
                    const auto* slots = schedule.take(pre.size());
                    for (size_t i = 0; i < pre.size(); ++i) {
                        auto& rp = pre[i];
                        emit_pair_into(dst, rp.lbl, rp.id1, rp.s1, rp.q1, rp.id2, rp.s2, rp.q2, mhp_ptr, cb_tmp, umi_tmp, umiq_tmp, n_umi_reads, n_internal_reads, linked_decoded, slots ? slots[i] : 0);
                    }
                }
                const size_t per_pair = (is_smartseq || is_ss3) ? 2 : 1;
                while (dst.size() < limit && (max_reads == 0 || total_reads < max_reads)) {
                    size_t n = pairs.ready(1);
                    if (n == 0) break;
                    n = std::min(n, (limit - dst.size() + per_pair - 1) / per_pair);
                    if (max_reads > 0) n = std::min<size_t>(n, static_cast<size_t>(max_reads - total_reads));
                    const std::string cell_label = file_stem(r1_paths[pairs.file()]);
                    const auto* slots = schedule.take(n);
                    for (size_t i = 0; i < n; ++i) {
                        pairs.a->load(i, write_sam, true, id1, s1, q1);
                        pairs.b->load(i, need_id2, true, id2, s2, q2);
                        emit_pair_into(dst, cell_label, id1, s1, q1, id2, s2, q2, mhp_ptr, cb_tmp, umi_tmp, umiq_tmp,
                                       n_umi_reads, n_internal_reads, linked_decoded, slots ? slots[i] : 0);
                    }
                    total_reads += n;
                    pairs.take(n);
                }
                dst.last = total_reads ? 1 + (total_reads - 1) / BATCH : 0;
            };

            MinHashPilot mhp(1000);
            if (any_stream) {
                if (idx.v4) {
                    projection = std::make_unique<VernierIndex::Projection>(idx);
                    projection->build_all_v4(nt);
                }
                fill_next(cur_batch, &mhp);
                if (ask_strand) for (const auto& rec : cur_batch.recs) voters.add("", std::string(cur_batch.data.data() + rec.cdna_off, rec.cdna_len));
            } else {
                // Calibration sample: the 1000 molecules with the smallest hashes in the whole library, whatever their order.
                const auto& cdna_paths = is_ss3 ? ((ss3_tag_stream == 0) ? r2_paths : r1_paths) : (is_smartseq ? r1_paths : ((cb_stream == 0) ? r2_paths : r1_paths));
                const auto& tech_paths = (cb_stream == 0) ? r1_paths : r2_paths;
                const bool use_mol_dedup = (!is_smartseq && !is_ss3 && tech_paths.size() == cdna_paths.size());
                const int ulen_chk = (!is_linked && use_mol_dedup && umi_span.second > umi_span.first) ? (umi_span.second - umi_span.first) : 0;
                const uint64_t full_umi_mask = (ulen_chk > 0 && ulen_chk <= 64) ? ((ulen_chk == 64) ? ~0ULL : ((1ULL << ulen_chk) - 1ULL)) : 0ULL;
                std::vector<uint64_t> tls_umi_acgt(static_cast<size_t>(nt_work), 0ULL);
                std::vector<uint8_t> tls_umi_any(static_cast<size_t>(nt_work), 0);
                std::vector<MinHashPilot> tls_mhp, tls_tech;
                tls_mhp.reserve(static_cast<size_t>(nt_work));
                for (int i = 0; i < nt_work; ++i) tls_mhp.emplace_back(1000);
                if (linked_refit && use_mol_dedup) for (int i = 0; i < nt_work; ++i) tls_tech.emplace_back(4 * layout::PILOT);
                    uint64_t seen = 0;
                start_plan();
                auto sample = [&](size_t n, const Blocks& cdna, const Blocks* tech) {
                    uint32_t* tags = schedule.extend(n);
                    workers.ranges(n, [&](size_t tid, size_t first, size_t last) {
                        MinHashPilot& lm = tls_mhp[tid];
                        uint64_t loc_acgt = tls_umi_acgt[tid];
                        uint8_t loc_any = tls_umi_any[tid];
                        std::string id, s, q, t;
                        for (size_t i = first; i < last; ++i) {
                            bool t_loaded = false;
                            if (tech && __builtin_expect(full_umi_mask != 0ULL && loc_acgt != full_umi_mask, 0)) {
                                tech->load(i, false, false, id, t, q);
                                t_loaded = true;
                                if (int(t.size()) >= umi_span.second) {
                                    loc_any = 1;
                                    for (int uj = 0; uj < ulen_chk; ++uj) {
                                        if (base2bit(t[umi_span.first + uj]) < 4) loc_acgt |= (1ULL << uj);
                                    }
                                }
                            }
                            cdna.load(i, false, false, id, s, q);
                            if (s.size() < 20) continue;
                            if (ask_strand) { if (tech && !t_loaded) { tech->load(i, false, false, id, t, q); t_loaded = true; } voters.add(tech ? t : std::string(), s); }
                            if (projection) projection->observe(s, tid, 1 + (seen + i) / BATCH);
                            const uint64_t seq_key = MinHashPilot::canon_seq_hash(s);
                            if (tags) tags[i] = uint32_t(seq_key) ? uint32_t(seq_key) : 1U;
                            if (tech) {
                                if (!t_loaded) tech->load(i, false, false, id, t, q);
                                const uint64_t key = MinHashPilot::mol_key(t, "", seq_key);
                                if (lm.wanted(key)) { std::string x; cdna.load(i, false, true, id, x, q); lm.consider_key(key, s, q); }
                                if (!tls_tech.empty()) tls_tech[tid].consider(t);
                            } else {
                                const uint64_t key = seq_key;
                                if (lm.wanted(key)) { std::string x; cdna.load(i, false, true, id, x, q); lm.consider_key(key, s, q); }
                            }
                        }
                        tls_umi_acgt[tid] = loc_acgt;
                        tls_umi_any[tid] = loc_any;
                    });
                    merge_words();
                    seen += n;
                };
                auto upto = [&](size_t n) { return (max_reads > 0) ? std::min<size_t>(n, static_cast<size_t>(max_reads - seen)) : n; };
                if (use_mol_dedup) {
                    FastqPairs<GzFastqReader> pp(cdna_paths.size(), [&](size_t i, int mate) { return open_blocks(mate ? tech_paths[i] : cdna_paths[i], mate ? gz_p1_tech : gz_p1_cdna); });
                    while (max_reads == 0 || seen < max_reads) {
                        const size_t n = upto(pp.ready(1));
                        if (n == 0) break;
                        sample(n, *pp.a, pp.b.get());
                        pp.take(n);
                    }
                } else {
                    for (const auto& p : cdna_paths) {
                        const auto one = open_blocks(p, gz_single);
                        while (max_reads == 0 || seen < max_reads) {
                            const size_t n = upto(one->ready(1));
                            if (n == 0) break;
                            sample(n, *one, nullptr);
                            one->take(n);
                        }
                        if (max_reads > 0 && seen >= max_reads) break;
                    }
                    if (projection && projection->is_direct_v4() && (is_smartseq || is_ss3)) {
                        const auto& mate2_paths = is_ss3 ? ((ss3_tag_stream == 0) ? r1_paths : r2_paths) : r2_paths;
                        uint64_t seen2 = 0;
                        for (const auto& p : mate2_paths) {
                            const auto one = open_blocks(p, gz_single);
                            while (max_reads == 0 || seen2 < max_reads) {
                                const size_t n = (max_reads > 0) ? std::min<size_t>(one->ready(1), size_t(max_reads - seen2)) : one->ready(1);
                                if (n == 0) break;
                                workers.ranges(n, [&](size_t tid, size_t first, size_t last) {
                                    std::string id, s, q;
                                    for (size_t i = first; i < last; ++i) {
                                        one->load(i, false, false, id, s, q);
                                        if (s.size() >= 20) projection->observe(s, tid);
                                    }
                                });
                                seen2 += n;
                                one->take(n);
                            }
                            if (max_reads > 0 && seen2 >= max_reads) break;
                        }
                    }
                }
                    uint64_t umi_acgt_seen = 0ULL;
                bool umi_any_seen = false;
                for (int i = 0; i < nt_work; ++i) {
                    umi_acgt_seen |= tls_umi_acgt[static_cast<size_t>(i)];
                    if (tls_umi_any[static_cast<size_t>(i)]) umi_any_seen = true;
                }
                if (umi_any_seen && full_umi_mask != 0ULL && umi_acgt_seen != full_umi_mask &&
                    __builtin_popcountll(umi_acgt_seen) >= 4) {
                    umi_dead_mask = full_umi_mask ^ umi_acgt_seen;
                }
                for (auto& lm : tls_mhp) for (const auto& it : lm.extract_items()) mhp.consider_key(it.key, it.seq, it.qual, it.row);
                if (!tls_tech.empty()) refit_linked(linked, tls_tech, nt_work);
            }
            calibration_quals.clear();
            auto pilot = mhp.extract(&calibration_quals);
            calibrate(pilot);

            t0 = omp_get_wtime();
            if (!any_stream) fill_next(cur_batch, nullptr);
            // Set the read-ahead size from the first batch's actual bytes
            // per record. Preserve input order, including paired segments.
            if (!cur_batch.empty() && !write_sam) {
                const size_t width = sizeof(PairRecMeta) + cur_batch.data.size() / cur_batch.size();
                limit = std::clamp<size_t>(block_bytes / width, 1, BATCH);
            }
            bool discard_first = limit < BATCH;

            // One reader for the call, rather than a new reader and nested
            // OpenMP team for every packet. A handoff joins both tasks,
            // including on exceptions, before the input buffers are swapped.
            PacketTeam pipeline(nt > 1 ? 2 : 1);
            while (!cur_batch.empty()) {
                pipeline.run([&](int worker) {
                    if (worker == 0) process_batch(cur_batch);
                    if (worker != 0 || nt == 1) fill_next(next_batch, nullptr);
                });
                cur_batch.swap(next_batch);
                if (discard_first) { next_batch = PairBatch{}; discard_first = false; }
            }
        }

        workers.close();
        // Release primary mapping structures BEFORE resolving any deferred decoys so peak RAM never stacks!
        tls_b.clear(); tls_b.shrink_to_fit();
        schedule.reset();
        cache.reset();
        projection.reset();
        idx.release_resident();
        flush_deferred_decoys();
        tls_def.clear(); tls_def.shrink_to_fit();
        for (auto& v : stage_shards) std::vector<PackedRec>().swap(v);
        mol_acc.merge_shard_cb_counts();
        double map_sec = omp_get_wtime() - t0;
        // Only a library that stayed below the spill threshold needs the
        // batches joined in RAM, after the mapping index has been released.
        for (uint32_t sh = 0; sh < MolAccumulator::N_SHARDS; ++sh) if (!pending[sh].empty()) {
            auto& buf = mol_acc.shard_bufs[sh];
            size_t n = 0;
            for (const auto& run : pending[sh]) n += run.size();
            buf.reserve(n);
            for (const auto& run : pending[sh]) run.append(buf);
            pending[sh].clear();
        }
#if defined(__GLIBC__)
        malloc_trim(0);
#endif

        if (do_emit_shard) {
            ShardHeaderMeta smeta;
            smeta.version = VERNIER_SHARD_VERSION;
            smeta.flags = 0;
            if (is_ss3) smeta.flags |= SHARD_FLAG_IS_SS3;
            if (compute_isoforms) smeta.flags |= SHARD_FLAG_COMPUTE_ISOFORMS;
            if (has_spot_range) smeta.flags |= SHARD_FLAG_HAS_SPOT_RANGE;
            smeta.index_sha256 = compute_index_sha256(idx);
            smeta.n_genes = static_cast<uint32_t>(idx.gtf.genes.size());
            smeta.n_txs = static_cast<uint32_t>(idx.gtf.transcripts.size());
            std::string lj = (layout_json_cstr && layout_json_cstr[0]) ? std::string(layout_json_cstr) : std::string("{}");
            if (umi_dead_mask != 0ULL) {
                const size_t close_pos = lj.rfind('}');
                if (close_pos != std::string::npos) {
                    const size_t open_pos = lj.find('{');
                    const bool empty_obj = (open_pos != std::string::npos && lj.find_first_not_of(" \t\r\n", open_pos + 1) == close_pos);
                    lj.insert(close_pos, (empty_obj ? "\"umi_dead_mask\":" : ",\"umi_dead_mask\":") + std::to_string(umi_dead_mask));
                }
            }
            smeta.layout_json = lj;
            smeta.source_id = (source_id_cstr && source_id_cstr[0]) ? std::string(source_id_cstr) : file_stem(r1_paths[0]);
            smeta.spot_start = eff_spot_start;
            smeta.spot_end = eff_spot_end;
            smeta.total_reads = total_reads;
            smeta.mapped_reads = mapped_reads;
            smeta.gene_assigned = gene_assigned;
            smeta.n_spliced = n_spliced;
            smeta.n_unspliced = n_unspliced;
            smeta.n_ambig = n_ambig;
            smeta.n_umi_reads = n_umi_reads;
            smeta.n_internal_reads = n_internal_reads;
            smeta.inferred_strand = static_cast<int32_t>(cal.inferred_strand);
            smeta.flags |= (SHARD_FLAG_HAS_EXT_STATS | SHARD_FLAG_HAS_GENIC_LOG2);
            smeta.linked_decoded = linked_decoded;
            smeta.intergenic_umi_reads = intergenic_umi_reads;
            smeta.intergenic_internal_reads = intergenic_internal_reads;

            std::string vsh_sha;
            write_vernier_shard(
                emit_shard_path, smeta, mol_acc,
                is_ss3 ? &internal_acc : nullptr,
                (is_ss3 && compute_isoforms) ? &full_iso_acc : nullptr, &vsh_sha
            );
            if (side) write_sidecar_shard(SideShard::path_beside(emit_shard_path), smeta.index_sha256, vsh_sha, *side, mol_acc, is_ss3 ? &internal_acc : nullptr);

            std::ostringstream os;
            os << "{\"emitted_shard\":true,\"shard_path\":\"" << json_escape(emit_shard_path) << "\""
               << ",\"index_sha256\":\"" << smeta.index_sha256 << "\""
               << ",\"spot_start\":" << smeta.spot_start << ",\"spot_end\":" << smeta.spot_end
               << ",\"total_reads\":" << total_reads << ",\"quality_informative\":" << (contrast.varies ? "true" : "false") << ",\"quality_excess\":" << contrast.test->excess() << ",\"mapped_reads\":" << mapped_reads
               << ",\"gene_assigned\":" << gene_assigned << ",\"n_spliced\":" << n_spliced
               << ",\"n_unspliced\":" << n_unspliced << ",\"n_ambiguous\":" << n_ambig
               << ",\"inferred_strand\":" << int(cal.inferred_strand) << ",\"est_err_rate\":" << cal.est_err_rate
               << ",\"elapsed_sec\":" << map_sec << ",\"reads_per_sec\":" << (total_reads / std::max(1e-6, map_sec))
               << ",\"n_umi_reads\":" << n_umi_reads << ",\"n_internal_reads\":" << n_internal_reads << ",\"umi_qual_uniform\":" << (umi_qual_uniform ? "true" : "false") << ",\"linked_decode_rate\":" << (is_linked && total_reads > 0 ? (double(linked_decoded) / double(total_reads)) : 1.0) << ",\"strand_fwd_votes\":" << cal.strand_fwd_votes << ",\"strand_rev_votes\":" << cal.strand_rev_votes << ",\"strand_intron_fwd_votes\":" << cal.strand_intron_fwd_votes << ",\"strand_intron_rev_votes\":" << cal.strand_intron_rev_votes << ",\"strand_exon_genes\":" << cal.strand_exon_genes << ",\"strand_exon_share\":" << cal.strand_exon_share << ",\"strand_intron_share\":" << cal.strand_intron_share << ",\"pilot_unique_seqs\":" << cal.pilot_unique_seqs << "}";
            vh->last_json = os.str();
            return vh->last_json.c_str();
        }

        SamCorrectionMaps sam_maps;
        double intern_sec = 0.0;
        SideRun srun = open_sidecar(idx, std::move(side), is_ss3);
        if (is_ss3) {
            const auto gforms = gene_forms(idx.gtf);
            const auto gctx_u = build_genic_prior_context(idx, cal.inferred_strand, intergenic_umi_reads);
            const auto gctx_i = build_genic_prior_context(idx, cal.inferred_strand, intergenic_internal_reads);
            const auto gctx_f = build_genic_prior_context(idx, cal.inferred_strand, intergenic_umi_reads + intergenic_internal_reads);
            QuantResult qr_u = run_native_quantification(mol_acc, static_cast<uint32_t>(idx.gtf.genes.size()), static_cast<uint32_t>(idx.gtf.transcripts.size()), true, nullptr, true, nt_work, false, gforms, nullptr, true, &gctx_u, write_sam ? &sam_maps : nullptr, srun.mols());
            QuantResult qr_i = run_native_quantification(internal_acc, static_cast<uint32_t>(idx.gtf.genes.size()), static_cast<uint32_t>(idx.gtf.transcripts.size()), false, nullptr, false, nt_work, false, gforms, nullptr, false, &gctx_i, nullptr, srun.reads());
            if (srun.store) { srun.mol_names = qr_u.obs_names; srun.internal_names = qr_i.obs_names; }
            QuantResult qr_f;
            if (compute_isoforms) qr_f = run_native_quantification(full_iso_acc, static_cast<uint32_t>(idx.gtf.genes.size()), static_cast<uint32_t>(idx.gtf.transcripts.size()), false, nullptr, false, nt_work, true, gforms, nullptr, false, &gctx_f);
            for (int k = 0; k < 3; ++k) qr_u.unlike[k] += qr_i.unlike[k];
            merge_ss3_quant_results(qr_u, qr_i, compute_isoforms ? &qr_f : nullptr, static_cast<uint32_t>(idx.gtf.genes.size()), static_cast<uint32_t>(idx.gtf.transcripts.size()));
            vh->last_qr = std::move(qr_u);
        } else {
            const auto gctx = build_genic_prior_context(idx, cal.inferred_strand, intergenic_umi_reads);
            vh->last_qr = run_native_quantification(
                mol_acc,
                static_cast<uint32_t>(idx.gtf.genes.size()),
                static_cast<uint32_t>(idx.gtf.transcripts.size()),
                true, wl.empty() ? nullptr : &wl, true, nt_work, compute_isoforms != 0,
                gene_forms(idx.gtf),
                is_linked ? &linked : nullptr,
                true,
                &gctx,
                write_sam ? &sam_maps : nullptr,
                srun.mols()
            );
        }
        close_sidecar(vh, srun, mol_acc, vh->last_qr, nt_work);
        if (write_sam) {
            finalize_sam_or_bam(sam_stage, out_sam_path, idx, sam_maps, g_vernier_pkg_version);
            sam_stage.cleanup();
        }
        vh->last_obs_blob.clear();
        for (const auto& s : vh->last_qr.obs_names) { vh->last_obs_blob += s; vh->last_obs_blob.push_back('\n'); }

        std::ostringstream os;
        const double ul_frac_p = gene_assigned > 0 ? double(vh->last_qr.unlike_reads()) / double(gene_assigned) : 0.0;
        os << "{\"total_reads\":" << total_reads << ",\"unlike_genome\":" << vh->last_qr.unlike_reads() << ",\"unlike_genome_frac\":" << ul_frac_p << ",\"unlike_genome_cells\":" << vh->last_qr.unlike_cells << ",\"quality_informative\":" << (contrast.varies ? "true" : "false") << ",\"quality_excess\":" << contrast.test->excess() << ",\"mapped_reads\":" << mapped_reads - vh->last_qr.unlike_reads()
           << ",\"gene_assigned\":" << gene_assigned - vh->last_qr.unlike_reads() << ",\"n_spliced\":" << n_spliced - vh->last_qr.unlike[0]
           << ",\"n_unspliced\":" << n_unspliced - vh->last_qr.unlike[1] << ",\"n_ambiguous\":" << n_ambig - vh->last_qr.unlike[2]
           << ",\"inferred_strand\":" << int(cal.inferred_strand) << ",\"est_err_rate\":" << cal.est_err_rate
           << ",\"elapsed_sec\":" << map_sec << ",\"quant_sec\":" << (vh->last_qr.quant_sec + intern_sec)
           << ",\"reads_per_sec\":" << (total_reads / std::max(1e-6, map_sec))
           << ",\"umi_m_eff\":" << vh->last_qr.umi_m_eff << ",\"n_oversaturated_entries\":" << vh->last_qr.n_oversaturated_entries << ",\"n_oligo_barcodes_filtered\":" << vh->last_qr.n_oligo_barcodes_filtered << ",\"n_short_barcodes_merged\":" << vh->last_qr.n_short_barcodes_merged
           << ",\"used_disk_spill\":" << (vh->last_qr.used_disk_spill ? "true" : "false")
           << ",\"n_umi_reads\":" << n_umi_reads << ",\"n_internal_reads\":" << n_internal_reads << ",\"umi_qual_uniform\":" << (umi_qual_uniform ? "true" : "false") << ",\"linked_decode_rate\":" << (is_linked && total_reads > 0 ? (double(linked_decoded) / double(total_reads)) : 1.0) << ",\"strand_fwd_votes\":" << cal.strand_fwd_votes << ",\"strand_rev_votes\":" << cal.strand_rev_votes << ",\"strand_intron_fwd_votes\":" << cal.strand_intron_fwd_votes << ",\"strand_intron_rev_votes\":" << cal.strand_intron_rev_votes << ",\"strand_exon_genes\":" << cal.strand_exon_genes << ",\"strand_exon_share\":" << cal.strand_exon_share << ",\"strand_intron_share\":" << cal.strand_intron_share << ",\"pilot_unique_seqs\":" << cal.pilot_unique_seqs;
        if (!vh->last_qr.merged_linked_spec.empty()) os << ",\"merged_linked_spec\":\"" << json_escape(vh->last_qr.merged_linked_spec) << "\"";
        os << "}";
        vh->last_json = os.str();
        return vh->last_json.c_str();
    } catch (const std::exception& e) { return set_err(vh, e.what()); }
}

const char* vernier_merge_shards(
    void* h,
    const char* shard_list_semi,
    const char* whitelist_path,
    int n_threads,
    int compute_isoforms
) {
    auto* vh = static_cast<VernierHandle*>(h);
    try {
        vh->idx.ready(n_threads > 0 ? n_threads : vh->n_threads);
        const auto& idx = vh->idx;
        if (!idx.is_loaded()) {
            throw std::runtime_error("VERNIER index is not loaded or built");
        }
        int nt = (n_threads > 0) ? n_threads : omp_get_max_threads();
        if (nt < 1) nt = 1;

        auto shard_paths = split_str(shard_list_semi ? shard_list_semi : "", ';');
        if (shard_paths.empty()) throw std::runtime_error("vernier merge requires at least one shard file");

        std::unordered_set<std::string> wl;
        load_whitelist_file(whitelist_path, wl);

        double t0 = omp_get_wtime();
        MolAccumulator mol_acc, internal_acc, full_iso_acc;
        auto side = begin_sidecar(vh, mol_acc, internal_acc);
        const std::string expected_sha = compute_index_sha256(idx);
        ShardHeaderMeta combined = read_and_merge_vernier_shards(
            shard_paths, expected_sha,
            static_cast<uint32_t>(idx.gtf.genes.size()),
            static_cast<uint32_t>(idx.gtf.transcripts.size()),
            mol_acc, internal_acc, full_iso_acc, side.get()
        );
        double merge_io_sec = omp_get_wtime() - t0;

        const bool is_ss3 = (combined.flags & SHARD_FLAG_IS_SS3) != 0;
        const bool want_iso = (compute_isoforms != 0) && ((combined.flags & SHARD_FLAG_COMPUTE_ISOFORMS) != 0);
        if (compute_isoforms != 0 && ((combined.flags & SHARD_FLAG_COMPUTE_ISOFORMS) == 0)) {
            throw std::runtime_error("Requested --isoforms during vernier merge, but input shards were mapped without isoform transcript equivalence classes");
        }

        bool has_merged_linked = false;
        SideRun srun = open_sidecar(idx, std::move(side), is_ss3);
        if (is_ss3) {
            const auto gforms = gene_forms(idx.gtf);
            const auto gctx_u = build_genic_prior_context(idx, static_cast<int8_t>(combined.inferred_strand), combined.intergenic_umi_reads);
            const auto gctx_i = build_genic_prior_context(idx, static_cast<int8_t>(combined.inferred_strand), combined.intergenic_internal_reads);
            const auto gctx_f = build_genic_prior_context(idx, static_cast<int8_t>(combined.inferred_strand), combined.intergenic_umi_reads + combined.intergenic_internal_reads);
            QuantResult qr_u = run_native_quantification(mol_acc, static_cast<uint32_t>(idx.gtf.genes.size()), static_cast<uint32_t>(idx.gtf.transcripts.size()), true, nullptr, true, nt, false, gforms, nullptr, true, &gctx_u, nullptr, srun.mols());
            QuantResult qr_i = run_native_quantification(internal_acc, static_cast<uint32_t>(idx.gtf.genes.size()), static_cast<uint32_t>(idx.gtf.transcripts.size()), false, nullptr, false, nt, false, gforms, nullptr, false, &gctx_i, nullptr, srun.reads());
            if (srun.store) { srun.mol_names = qr_u.obs_names; srun.internal_names = qr_i.obs_names; }
            QuantResult qr_f;
            if (want_iso) qr_f = run_native_quantification(full_iso_acc, static_cast<uint32_t>(idx.gtf.genes.size()), static_cast<uint32_t>(idx.gtf.transcripts.size()), false, nullptr, false, nt, true, gforms, nullptr, false, &gctx_f);
            for (int k = 0; k < 3; ++k) qr_u.unlike[k] += qr_i.unlike[k];
            merge_ss3_quant_results(qr_u, qr_i, want_iso ? &qr_f : nullptr, static_cast<uint32_t>(idx.gtf.genes.size()), static_cast<uint32_t>(idx.gtf.transcripts.size()));
            vh->last_qr = std::move(qr_u);
        } else {
            LinkedLayout merged_linked;
            if (!combined.layout_json.empty()) {
                const std::string key_toks[3] = {"\"linked_layout\":\"", "\"anchor_spec\":\"__LINKED__ ", "\"anchor_spec\":\"__LINKED_AS_GIVEN__ "};
                for (const auto& key_tok : key_toks) {
                    const size_t kpos = combined.layout_json.find(key_tok);
                    if (kpos == std::string::npos) continue;
                    size_t p = kpos + key_tok.size();
                    std::string val;
                    while (p < combined.layout_json.size() && combined.layout_json[p] != '"') {
                        if (combined.layout_json[p] == '\\' && p + 1 < combined.layout_json.size()) { ++p; }
                        val.push_back(combined.layout_json[p++]);
                    }
                    if (val.empty()) continue;
                    if (!merged_linked.parse(val)) throw std::runtime_error("Unreadable linked-barcode layout");
                    has_merged_linked = true;
                    break;
                }
            }
            const auto gctx = build_genic_prior_context(idx, static_cast<int8_t>(combined.inferred_strand), combined.intergenic_umi_reads);
            vh->last_qr = run_native_quantification(
                mol_acc,
                static_cast<uint32_t>(idx.gtf.genes.size()),
                static_cast<uint32_t>(idx.gtf.transcripts.size()),
                true, wl.empty() ? nullptr : &wl, true, nt, want_iso, gene_forms(idx.gtf),
                has_merged_linked ? &merged_linked : nullptr,
                true,
                &gctx, nullptr, srun.mols()
            );
        }
        close_sidecar(vh, srun, mol_acc, vh->last_qr, nt);
        vh->last_obs_blob.clear();
        for (const auto& s : vh->last_qr.obs_names) { vh->last_obs_blob += s; vh->last_obs_blob.push_back('\n'); }

        std::ostringstream os;
        os << "{\"n_shards\":" << shard_paths.size()
           << ",\"index_sha256\":\"" << combined.index_sha256 << "\""
           << ",\"layout_json\":\"" << json_escape(combined.layout_json.empty() ? std::string("{}") : combined.layout_json) << "\""
           << ",\"total_reads\":" << combined.total_reads << ",\"mapped_reads\":" << combined.mapped_reads - vh->last_qr.unlike_reads() << ",\"unlike_genome\":" << vh->last_qr.unlike_reads() << ",\"unlike_genome_frac\":" << (combined.gene_assigned > 0 ? double(vh->last_qr.unlike_reads()) / double(combined.gene_assigned) : 0.0) << ",\"unlike_genome_cells\":" << vh->last_qr.unlike_cells
           << ",\"gene_assigned\":" << combined.gene_assigned - vh->last_qr.unlike_reads() << ",\"n_spliced\":" << combined.n_spliced - vh->last_qr.unlike[0]
           << ",\"n_unspliced\":" << combined.n_unspliced - vh->last_qr.unlike[1] << ",\"n_ambiguous\":" << combined.n_ambig - vh->last_qr.unlike[2]
           << ",\"inferred_strand\":" << combined.inferred_strand
           << ",\"merge_io_sec\":" << merge_io_sec << ",\"quant_sec\":" << vh->last_qr.quant_sec
           << ",\"umi_m_eff\":" << vh->last_qr.umi_m_eff << ",\"n_oversaturated_entries\":" << vh->last_qr.n_oversaturated_entries << ",\"n_oligo_barcodes_filtered\":" << vh->last_qr.n_oligo_barcodes_filtered << ",\"n_short_barcodes_merged\":" << vh->last_qr.n_short_barcodes_merged
           << ",\"used_disk_spill\":" << (vh->last_qr.used_disk_spill ? "true" : "false")
           << ",\"n_umi_reads\":" << combined.n_umi_reads << ",\"n_internal_reads\":" << combined.n_internal_reads << ",\"linked_decode_rate\":" << (has_merged_linked && combined.total_reads > 0 && (combined.flags & SHARD_FLAG_HAS_EXT_STATS) ? (double(combined.linked_decoded) / double(combined.total_reads)) : 1.0);
        if (!vh->last_qr.merged_linked_spec.empty()) os << ",\"merged_linked_spec\":\"" << json_escape(vh->last_qr.merged_linked_spec) << "\"";
        os << "}";
        vh->last_json = os.str();
        return vh->last_json.c_str();
    } catch (const std::exception& e) { return set_err(vh, e.what()); }
}

} // extern "C"


extern "C" int64_t vernier_call_cells(int64_t n_obs, int64_t n_features, const int64_t* indptr, const int32_t* indices, const float* data, double error, int n_threads, const char* names, float* out_p_cell) {
    try {
        if (n_features < 0 || n_features > INT32_MAX) throw std::invalid_argument("the number of features");
        if (n_obs > 0 && !out_p_cell) throw std::invalid_argument("out_p_cell is null");
        std::vector<std::string> barcodes;
        if (names) {
            barcodes.reserve(static_cast<size_t>(std::max<int64_t>(n_obs, 0)));
            for (const char* a = names; *a;) {
                const char* b = std::strchr(a, '\n');
                if (!b) throw std::invalid_argument("a name without an end");
                barcodes.emplace_back(a, b);
                a = b + 1;
            }
        }
        const auto calls = vernier::cells::call_cells({indptr, indices, data, n_obs, static_cast<int32_t>(n_features)}, names ? &barcodes : nullptr, error, n_threads);
        std::copy(calls.p_cell.begin(), calls.p_cell.end(), out_p_cell);
        return calls.called;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "vernier_call_cells: %s\n", e.what());
        return -1;
    }
}
