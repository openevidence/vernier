#pragma once
#include "vernier_centre.hpp"
#include "vernier_index_io.hpp"
#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <cerrno>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <exception>
#include <fcntl.h>
#include <limits>
#include <memory>
#include <numeric>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <sstream>
#include <stdexcept>
#include <string>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <unordered_map>
#include <utility>
#include <vector>
#include <zlib.h>
#if defined(__GLIBC__)
#include <malloc.h>
#endif

namespace vernier::direct_v4 {

using U = uint32_t;
using O = uint64_t;

inline constexpr uint32_t MAGIC_V7 = 0x56455237U; // "7REV"
inline constexpr uint32_t VERSION_V4 = 4U;
inline constexpr uint32_t TRAILER_VERE = 0x56455245U;
inline constexpr size_t ALIGN64 = 64;
inline constexpr unsigned STRIPE_BITS = 22;
inline constexpr uint64_t STRIPE_BP = 1ULL << STRIPE_BITS;
inline constexpr unsigned PART_BITS = 11;
inline constexpr size_t PARTS = size_t(1) << PART_BITS;

inline void need(bool ok, const char* msg) {
    if (!ok) throw std::runtime_error(msg);
}

struct ChunkHdr {
    O size = 0, stored = 0;
};

struct RepeatTileV4 {
    static constexpr size_t TILE = 32;
    O suffix = 0;
    U reverse = 0;
    U clear = 0;
};
static_assert(sizeof(RepeatTileV4) == 16, "Unexpected RepeatTileV4 layout");

template<class Index, class PosAt>
inline std::vector<RepeatTileV4> build_repeat_tiles_v4(
    const Index& idx,
    const std::vector<O>& hv_keys,
    const std::vector<O>& hv_off,
    size_t n_hv_pos,
    int nt,
    PosAt&& pos_at
) {
    (void)nt;
    if (!n_hv_pos || hv_keys.empty()) return {};
    const size_t n_tiles = (n_hv_pos + RepeatTileV4::TILE - 1ULL) / RepeatTileV4::TILE;
    std::vector<RepeatTileV4> out(n_tiles);
    const auto& g = idx.genome;
    constexpr size_t span = 32ULL * Index::HV_BLOCKS;
    const O* ends = hv_off.data() + 1;
    const size_t groups = hv_keys.size();
    const bool can_evict = (idx.private_image && idx.packed_base != nullptr && g.bits.data() == static_cast<const O*>(idx.packed_base));
    constexpr size_t WAVE_TILES = 262144ULL;
    for (size_t w0 = 0; w0 < n_tiles; w0 += WAVE_TILES) {
        const size_t w1 = std::min(n_tiles, w0 + WAVE_TILES);
        #pragma omp parallel for num_threads(nt) schedule(static)
        for (size_t t_i = w0; t_i < w1; ++t_i) {
        const size_t first = t_i * RepeatTileV4::TILE;
        const size_t last = std::min(n_hv_pos, first + RepeatTileV4::TILE);
        size_t h = static_cast<size_t>(std::upper_bound(ends, ends + groups, first) - ends);
        RepeatTileV4 row{};
        for (size_t i = first; i < last; ++i) {
            if (i == ends[h]) ++h;
            const O p = pos_at(i);
            const bool rev = g.get_kmer(p, idx.k) != hv_keys[h];
            const U bit = U(1U) << (i - first);
            if (rev) row.reverse |= bit;
            O local = 0;
            const auto& chr = g.chroms[g.global_to_chrom(p, local)];
            const size_t from = rev ? size_t(p - span) : size_t(p);
            if ((!rev || local >= span) && from + size_t(idx.k) + span <= chr.offset + chr.length &&
                !g.has_n(from, size_t(idx.k) + span)) row.clear |= bit;
            if (i + 1 == last) row.suffix = idx.context(p, rev, 0);
        }
        out[t_i] = row;
        }
        if (can_evict) madvise(idx.packed_base, idx.packed_size, MADV_DONTNEED);
    }
    return out;
}

struct HeaderV4 {
    U magic = MAGIC_V7;
    U version = VERSION_V4;
    U k = 16, s = 8, t = 4;
    U bkt_mask = 0;
    U pos_bytes = 4;
    U flags = 0;
    O length = 0;
    O header_bytes = 0;
    O dna_bytes = 0;
    O n_orbits = 0;
    std::array<O, 15> entries{};
    O n_keys = 0;
    O n_primary = 0;
    O n_pair_keys = 0;
    O n_pair_vals = 0;
    O n_hv_keys = 0;
    O n_hv_pos = 0;
    O reachable_keys = 0;
    O reachable_vals = 0;
    double mean_annot_junc_bits = 12.0;
    double mean_annot_pwm_bits = 18.0;
    char index_sha256[64]{};
    O meta_end_off = 0;
    O meta_csum = 0;
    O probe_csum = 0;
    O full_csum = 0;
    O hdr_self_csum = 0;
};
static_assert(sizeof(HeaderV4) == 368, "Unexpected HeaderV4 layout");

inline O compute_header_self_csum(const HeaderV4& m) noexcept {
    O h = 0xcbf29ce484222325ULL;
    const auto* p = reinterpret_cast<const uint8_t*>(&m);
    constexpr size_t N = offsetof(HeaderV4, hdr_self_csum) / 8;
    for (size_t i = 0; i < N; ++i) {
        O w = 0;
        std::memcpy(&w, p + i * 8, 8);
        h ^= mix64(w ^ (i + 1ULL));
    }
    return h;
}

inline O xor_header_delta_v4(const HeaderV4& old_h, const HeaderV4& new_h, O cur_csum) noexcept {
    const auto* po = reinterpret_cast<const uint8_t*>(&old_h);
    const auto* pn = reinterpret_cast<const uint8_t*>(&new_h);
    for (size_t i = 0; i < sizeof(HeaderV4) / 8ULL; ++i) {
        O wo = 0, wn = 0;
        std::memcpy(&wo, po + i * 8, 8);
        std::memcpy(&wn, pn + i * 8, 8);
        if (wo != wn) cur_csum ^= mix64(wo ^ (i + 1ULL)) ^ mix64(wn ^ (i + 1ULL));
    }
    return cur_csum;
}

inline bool verify_v4_fast_integrity(int fd, const uint8_t* base, size_t fsz, int nt) {
    (void)nt;
    if (fsz < sizeof(HeaderV4) + 12ULL) return false;
    const size_t payload_end = fsz - 8ULL;
    HeaderV4 m{};
    std::memcpy(&m, base, sizeof(HeaderV4));
    if (m.magic != MAGIC_V7 || m.version != VERSION_V4) return false;
    if (m.hdr_self_csum != compute_header_self_csum(m)) return false;
    if (m.meta_end_off < sizeof(HeaderV4) || m.meta_end_off > payload_end - 4ULL) return false;

    U vere = 0;
    O trailing_full = 0;
    if (fd >= 0) {
        if (!index_read(fd, payload_end - 4ULL, &vere, 4) || !index_read(fd, payload_end, &trailing_full, 8)) return false;
    } else {
        std::memcpy(&vere, base + payload_end - 4ULL, 4);
        std::memcpy(&trailing_full, base + payload_end, 8);
    }
    const O expected_trailing = xor_header_delta_v4(HeaderV4{}, m, m.full_csum);
    if (vere != TRAILER_VERE || trailing_full != expected_trailing) return false;

    // 1. Verify entire compressed metadata prefix [sizeof(HeaderV4) .. meta_end_off) via parallel pread (~22 MiB -> ~0.08s cold!)
    const size_t meta_off = sizeof(HeaderV4);
    const size_t meta_len = size_t(m.meta_end_off) - meta_off;
    const size_t nw_tot = meta_len / 8ULL;
    constexpr size_t STEP = (1ULL << 19); // 4 MiB in words
    O actual_meta = 0xcbf29ce484222325ULL;
    int rd_fail = 0;
    #pragma omp parallel num_threads(std::max(1, nt)) reduction(^:actual_meta) reduction(|:rd_fail)
    {
        std::vector<O> blk;
        #pragma omp for schedule(static)
        for (size_t s = 0; s < nw_tot; s += STEP) {
            const size_t n = std::min(STEP, nw_tot - s);
            const O* ptr = nullptr;
            if (fd >= 0) {
                blk.resize(n);
                if (!index_read(fd, meta_off + s * 8ULL, blk.data(), n * 8ULL)) { rd_fail = 1; continue; }
                ptr = blk.data();
            } else {
                ptr = reinterpret_cast<const O*>(base + meta_off + s * 8ULL);
            }
            for (size_t i = 0; i < n; ++i) actual_meta ^= mix64(ptr[i] ^ (O(s + i) + 1ULL));
        }
    }
    if (rd_fail) return false;
    for (size_t i = nw_tot * 8ULL; i < meta_len; ++i) {
        uint8_t b = 0;
        if (fd >= 0) { if (!index_read(fd, meta_off + i, &b, 1)) return false; }
        else b = base[meta_off + i];
        actual_meta ^= mix64(O(b) | (O(i) << 8));
    }
    if (actual_meta != m.meta_csum) return false;

    // 2. Verify mid-file & tail 64-KiB probes (128 KiB total -> ~0.002s cold, catches mid-file & tail bit flips immediately!)
    O h_probe = 0x9e3779b97f4a7c15ULL ^ mix64(payload_end);
    auto mix_probe_fd = [&](size_t off, size_t len) -> bool {
        std::vector<uint8_t> buf(len);
        if (fd >= 0) { if (!index_read(fd, off, buf.data(), len)) return false; }
        else std::memcpy(buf.data(), base + off, len);
        for (size_t i = 0; i + 8 <= len; i += 8) {
            O w = 0; std::memcpy(&w, buf.data() + i, 8);
            h_probe ^= mix64(w ^ ((off + i) + 1ULL));
        }
        for (size_t i = (len & ~7ULL); i < len; ++i) h_probe ^= mix64(O(buf[i]) | (O(off + i) << 8));
        return true;
    };
    const size_t win = 65536ULL;
    const size_t mid = std::max<size_t>(sizeof(HeaderV4), payload_end / 2ULL);
    if (mid < payload_end && !mix_probe_fd(mid, std::min(win, payload_end - mid))) return false;
    const size_t tail_off = std::max<size_t>(sizeof(HeaderV4), (payload_end > win) ? (payload_end - win) : sizeof(HeaderV4));
    if (tail_off < payload_end && !mix_probe_fd(tail_off, payload_end - tail_off)) return false;
    return h_probe == m.probe_csum;
}

struct Census16 {
    static constexpr U limit = 8U, high = 257U;
    static constexpr U shift = std::bit_width(high), mask = (1U << shift) - 1U;
    static U total(uint16_t x) { return x & mask; }
    static U fwd(uint16_t x) { return std::min(limit, U(x) >> shift); }
    static U rev(uint16_t x) {
        const U n = U(x) >> shift;
        return n >= limit ? n - limit : std::min(limit, total(x) - n);
    }
    static uint16_t plus(uint16_t x, bool side) {
        const U a = std::min(limit, fwd(x) + !side), b = std::min(limit, rev(x) + side);
        return uint16_t(std::min(high, total(x) + 1U) | ((a < limit ? a : limit + b) << shift));
    }
    static U record(uint16_t* at, bool side) {
        uint16_t old = __atomic_load_n(at, __ATOMIC_RELAXED);
        for (;;) {
            uint16_t next = plus(old, side);
            if (old == next || __atomic_compare_exchange_n(at, &old, next, true, __ATOMIC_RELAXED, __ATOMIC_RELAXED))
                return total(old);
        }
    }
};

// Optional unlinked scratch file used ONLY during index construction when TMPDIR supports POSIX mmap;
// gracefully stays disabled (fd == -1) when TMPDIR is absent, read-only, or gcsfuse.
struct OptionalScratch {
    int fd = -1;
    static std::string prefix() {
        const char* p = std::getenv("VERNIER_TMPDIR");
        if (!p || !*p) p = std::getenv("TMPDIR");
        return std::string(p && *p ? p : "/tmp") + "/vernier-v4-build.XXXXXX";
    }
    OptionalScratch() {
        std::string s = prefix();
        fd = ::mkstemp(s.data());
        if (fd >= 0) {
            if (::unlink(s.c_str()) != 0 || ::fcntl(fd, F_SETFD, FD_CLOEXEC) != 0) {
                ::close(fd);
                fd = -1;
            }
        }
    }
    OptionalScratch(const OptionalScratch&) = delete;
    OptionalScratch& operator=(const OptionalScratch&) = delete;
    ~OptionalScratch() { if (fd >= 0) ::close(fd); }

    bool write_all(O at, const void* src, size_t n) const noexcept {
        if (fd < 0) return false;
        const auto* p = static_cast<const uint8_t*>(src);
        while (n) {
            ssize_t got = ::pwrite(fd, p, n, static_cast<off_t>(at));
            if (got < 0 && errno == EINTR) continue;
            if (got <= 0) return false;
            p += size_t(got);
            at += O(got);
            n -= size_t(got);
        }
        return true;
    }
    bool read_all(O at, void* dst, size_t n) const noexcept {
        if (fd < 0) return false;
        return index_read(fd, size_t(at), dst, n);
    }
};

// Streaming writer that computes the 64-bit VERNIER integrity checksum in one pass
// into either an unlinked fd or an anonymous mmap buffer (zero named files in TMPDIR!).
class SealedImageBuilder {
    OptionalScratch file;
    std::vector<uint8_t> anon_buf;
    bool use_file = false;
    O offset = 0;
    uint8_t tail[8]{};
    size_t tail_len = 0;
    O word_idx = 0;
    O csum = 0xcbf29ce484222325ULL;
    HeaderV4 init_hdr{};
    O saved_meta_end = 0;
    O saved_meta_csum = 0xcbf29ce484222325ULL;

    void feed_csum(const uint8_t* p, size_t n) noexcept {
        if (!n) return;
        if (tail_len > 0) {
            size_t take = std::min(n, 8 - tail_len);
            std::memcpy(tail + tail_len, p, take);
            tail_len += take;
            p += take;
            n -= take;
            if (tail_len == 8) {
                O w = 0;
                std::memcpy(&w, tail, 8);
                csum ^= mix64(w ^ (++word_idx));
                tail_len = 0;
            }
        }
        size_t nw = n / 8;
        for (size_t i = 0; i < nw; ++i) {
            O w = 0;
            std::memcpy(&w, p + i * 8, 8);
            csum ^= mix64(w ^ (word_idx + i + 1ULL));
        }
        word_idx += nw;
        size_t rem = n - nw * 8;
        if (rem > 0) {
            std::memcpy(tail, p + nw * 8, rem);
            tail_len = rem;
        }
    }

    void raw_write(const void* src, size_t n) {
        if (!n) return;
        if (use_file) {
            if (file.write_all(offset, src, n)) {
                offset += n;
                return;
            }
            // Fallback seamlessly from partial file to RAM if TMPDIR ran out of space mid-build
            anon_buf.resize(size_t(offset));
            need(file.read_all(0, anon_buf.data(), size_t(offset)), "Cannot recover partial reference image");
            use_file = false;
        }
        size_t old = anon_buf.size();
        anon_buf.resize(old + n);
        std::memcpy(anon_buf.data() + old, src, n);
        offset += n;
    }

public:
    SealedImageBuilder() : use_file(file.fd >= 0) {}

    O tell() const noexcept { return offset; }

    void append(const void* src, size_t n) {
        if (!n) return;
        feed_csum(static_cast<const uint8_t*>(src), n);
        raw_write(src, n);
    }

    void pad64() {
        size_t rem = size_t(offset) & (ALIGN64 - 1);
        if (rem) {
            uint8_t z[ALIGN64]{};
            append(z, ALIGN64 - rem);
        }
    }

    void append_mapped_dna(void* base, size_t n, bool retire) {
        auto* p = static_cast<uint8_t*>(base);
        constexpr size_t BLOCK = 1ULL << 22;
        for (size_t a = 0; a < n; a += BLOCK) {
            size_t z = std::min(n - a, BLOCK);
            append(p + a, z);
            if (retire) madvise(p + a, z, MADV_DONTNEED);
        }
    }

    template<class V>
    void pack_vec(const V& v, bool compress = true) {
        const size_t n = v.size() * sizeof(v[0]);
        pack_bytes(v.data(), n, compress);
    }

    void pack_bytes(const void* src, size_t n, bool compress = true) {
        ChunkHdr c{n, n};
        std::vector<uint8_t> tmp;
        const void* out_src = src;
        if (n > 0 && compress) {
            uLongf bound = compressBound(static_cast<uLong>(n));
            tmp.resize(bound);
            need(compress2(tmp.data(), &bound, static_cast<const Bytef*>(src), static_cast<uLong>(n), 1) == Z_OK,
                 "Cannot compress V4 metadata chunk");
            if (bound < n) {
                c.stored = bound;
                out_src = tmp.data();
            }
        }
        append(&c, sizeof(c));
        if (c.stored) append(out_src, size_t(c.stored));
    }

    void begin_header(const HeaderV4& m) {
        init_hdr = m;
        append(&m, sizeof(HeaderV4));
    }

    void mark_meta_end() {
        pad64();
        saved_meta_end = offset;
        // csum currently equals 0xcbf29... ^ XOR(header words 0..H-1) ^ XOR(meta words H..M-1)
        // Re-index meta words cleanly from 0..(meta_len/8 - 1) so verify_v4_fast_integrity is independent of HeaderV4 edits!
        const size_t meta_off = sizeof(HeaderV4);
        const size_t meta_len = size_t(offset) - meta_off;
        const size_t nw = meta_len / 8ULL;
        O mc = 0xcbf29ce484222325ULL;
        std::vector<O> blk(std::min<size_t>(nw, 1ULL << 18));
        for (size_t s = 0; s < nw; s += blk.size()) {
            const size_t n = std::min(blk.size(), nw - s);
            if (use_file) need(file.read_all(meta_off + s * 8ULL, blk.data(), n * 8ULL), "Cannot read V4 meta for checksum");
            else std::memcpy(blk.data(), anon_buf.data() + meta_off + s * 8ULL, n * 8ULL);
            for (size_t i = 0; i < n; ++i) mc ^= mix64(blk[i] ^ (O(s + i) + 1ULL));
        }
        saved_meta_csum = mc;
    }

    // Finalize with "VERE" + patched HeaderV4 + 8-byte checksum and return read-only mmap (and fd if file-backed).
    std::tuple<void*, size_t, int> finish() {
        U vere = TRAILER_VERE;
        append(&vere, sizeof(vere));
        const O payload_end = offset;
        const O base_byte = word_idx * 8ULL;
        for (size_t i = 0; i < tail_len; ++i) {
            csum ^= mix64(O(tail[i]) | ((base_byte + i) << 8));
        }

        // Compute probe_csum over mid & tail 64-KiB windows (128 KiB total -> O(1)!)
        O p_csum = 0x9e3779b97f4a7c15ULL ^ mix64(payload_end);
        auto mix_out_span = [&](size_t off, size_t len) {
            std::vector<uint8_t> buf(len);
            if (use_file) need(file.read_all(off, buf.data(), len), "Cannot read V4 probe window");
            else std::memcpy(buf.data(), anon_buf.data() + off, len);
            // If span overlaps HeaderV4 [0..sizeof(HeaderV4)), we patch HeaderV4 first unless payload_end >= 2*65536;
            // For tiny <128 KiB files, we recompute p_csum after patching HeaderV4 below!
            for (size_t i = 0; i + 8 <= len; i += 8) {
                O w = 0; std::memcpy(&w, buf.data() + i, 8);
                p_csum ^= mix64(w ^ ((off + i) + 1ULL));
            }
            for (size_t i = (len & ~7ULL); i < len; ++i) p_csum ^= mix64(O(buf[i]) | (O(off + i) << 8));
        };
        const size_t win = 65536ULL;
        HeaderV4 final_hdr = init_hdr;
        final_hdr.meta_end_off = saved_meta_end;
        final_hdr.meta_csum = saved_meta_csum;
        const size_t mid = std::max<size_t>(sizeof(HeaderV4), size_t(payload_end) / 2ULL);
        if (mid < size_t(payload_end)) mix_out_span(mid, std::min(win, size_t(payload_end) - mid));
        const size_t tail_off = std::max<size_t>(sizeof(HeaderV4), (size_t(payload_end) > win) ? (size_t(payload_end) - win) : sizeof(HeaderV4));
        if (tail_off < size_t(payload_end)) mix_out_span(tail_off, size_t(payload_end) - tail_off);
        final_hdr.probe_csum = p_csum;

        const O base_full = xor_header_delta_v4(init_hdr, HeaderV4{}, csum);
        final_hdr.full_csum = base_full;
        final_hdr.hdr_self_csum = compute_header_self_csum(final_hdr);
        csum = xor_header_delta_v4(HeaderV4{}, final_hdr, base_full);

        if (use_file) need(file.write_all(0, &final_hdr, sizeof(HeaderV4)), "Cannot patch V4 header");
        else std::memcpy(anon_buf.data(), &final_hdr, sizeof(HeaderV4));

        raw_write(&csum, sizeof(csum));
        const size_t total_bytes = size_t(payload_end + sizeof(csum));
        if (use_file) {
            void* m = ::mmap(nullptr, total_bytes, PROT_READ, MAP_PRIVATE, file.fd, 0);
            if (m != MAP_FAILED) {
                madvise(m, total_bytes, MADV_DONTNEED);
                int out_fd = std::exchange(file.fd, -1);
                return {m, total_bytes, out_fd};
            }
            anon_buf.resize(total_bytes);
            need(file.read_all(0, anon_buf.data(), total_bytes), "Cannot read compiled reference image");
        }
        void* m = ::mmap(nullptr, total_bytes, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
        need(m != MAP_FAILED, "Cannot map anonymous reference image");
        std::memcpy(m, anon_buf.data(), total_bytes);
        ::mprotect(m, total_bytes, PROT_READ);
        std::vector<uint8_t>().swap(anon_buf);
        return {m, total_bytes, -1};
    }
};

struct ReachablePairsV4 {
    std::vector<O> keys;
    std::vector<O> starts;
    std::vector<U> pos_lo;
    std::vector<uint8_t> pos_hi;
    std::vector<O> directory;
    unsigned shift = 64;

    void prepare() {
        unsigned bits = keys.empty() ? 0U : unsigned(std::bit_width((keys.size() - 1) / (64 / sizeof(O))));
        shift = bits ? (64U - bits) : 64U;
        directory.resize((bits ? (size_t(1) << bits) : 1ULL) + 1ULL);
        size_t written = 0;
        for (size_t i = 0; i < keys.size(); ++i) {
            const size_t b = bits ? size_t(keys[i] >> shift) : 0ULL;
            while (written <= b) directory[written++] = O(i);
        }
        while (written < directory.size()) directory[written++] = O(keys.size());
    }

    std::pair<U, U> find32(O key) const noexcept {
        if (keys.empty()) return {0U, 0U};
        const size_t b = (shift == 64U) ? 0ULL : size_t(key >> shift);
        for (O i = directory[b]; i < directory[b + 1]; ++i) {
            if (keys[i] == key) return {U(starts[i]), U(starts[i + 1])};
        }
        return {0U, 0U};
    }

    O position_at(size_t i) const noexcept {
        O lo = pos_lo[i];
        return pos_hi.empty() ? lo : (lo | (O(pos_hi[i]) << 32));
    }
};

// Loaded zero-scratch direct-query V4 state attached to VernierIndex.
struct DirectStateV4 {
    HeaderV4 meta{};
    std::unique_ptr<CentreRanks> r16;
    std::unique_ptr<CentreRanks17> r17;
    ReachablePairsV4 iso;
    std::string header_blob;
    const O* present_orbits = nullptr;
    size_t present_words = 0;
    const U* hv_pos_lo = nullptr;
    const uint8_t* hv_pos_hi = nullptr;
    const RepeatTileV4* hv_tiles = nullptr;
    size_t n_hv_tiles = 0;
    const O* dna = nullptr;
    std::vector<U> hv_hash; // open-addressed map over idx.hv_keys (UINT32_MAX = empty)

    void init_ranks(int nt) {
        if (meta.k == 16) r16 = std::make_unique<CentreRanks>();
        else if (meta.k == 17) r17 = std::make_unique<CentreRanks17>(nt);
        else throw std::runtime_error("Unsupported V4 rank seed length");
    }

    U n_orbits() const noexcept {
        return r16 ? r16->size() : r17->size();
    }

    inline bool valid_msb(O km) const noexcept {
        if (r16) return km <= UINT32_MAX && r16->valid(CentreRanks::msb_to_raw(km));
        return km < (1ULL << 34) && r17->valid(CentreRanks17::msb_to_raw(km));
    }

    inline U orbit_id_msb(O km) const noexcept {
        if (r16) return r16->id(CentreRanks::msb_to_raw(km));
        return r17->id(CentreRanks17::msb_to_raw(km));
    }

    inline bool is_primary_present(U id) const noexcept {
        return ((present_orbits[id >> 6] >> (id & 63U)) & 1ULL) != 0ULL;
    }

    inline O hv_at(O i) const noexcept {
        O lo = hv_pos_lo[i];
        return hv_pos_hi ? (lo | (O(hv_pos_hi[i]) << 32)) : lo;
    }

    void build_hv_hash(const O* keys, size_t n) {
        if (!n) return;
        size_t cap = std::bit_ceil(n * 2 + 16);
        hv_hash.assign(cap, UINT32_MAX);
        const size_t mask = cap - 1;
        for (size_t i = 0; i < n; ++i) {
            size_t j = size_t(mix64(keys[i])) & mask;
            while (hv_hash[j] != UINT32_MAX) j = (j + 1) & mask;
            hv_hash[j] = U(i);
        }
    }

    size_t find_hv(O km, const O* keys, size_t n) const noexcept {
        if (hv_hash.empty()) return n;
        const size_t mask = hv_hash.size() - 1;
        size_t j = size_t(mix64(km)) & mask;
        while (hv_hash[j] != UINT32_MAX) {
            if (keys[hv_hash[j]] == km) return hv_hash[j];
            j = (j + 1) & mask;
        }
        return n;
    }

    // `ahead(id)` is called some seeds before `fn` sees the same one, to request the memory `fn` will read.
    template<class Genome, class Ahead, class Fn>
    void scan_stripes(const Genome& g, int nt, bool release_dna_pages, Ahead&& ahead, Fn&& fn) const {
        struct Hit { O km, pos; U id; bool rev; };
        constexpr size_t HELD = 64;
        const size_t page = size_t(sysconf(_SC_PAGESIZE));
        if (r16) {
            auto spans = CentreRanks::intervals(g, STRIPE_BP);
            const size_t wave = size_t(std::max(1, nt)) * 4ULL;
            for (size_t base = 0; base < spans.size(); base += wave) {
                const size_t hi_i = std::min(spans.size(), base + wave);
                #pragma omp parallel for num_threads(nt) schedule(dynamic, 1)
                for (size_t si = base; si < hi_i; ++si) {
                    const int tid = omp_get_thread_num();
                    Hit held[HELD];
                    size_t n = 0;
                    const auto flush = [&] { for (size_t h = 0; h < n; ++h) fn(tid, held[h].id, held[h].rev, held[h].km, held[h].pos); n = 0; };
                    r16->visit(g.bits.data(), spans[si].lo, spans[si].hi, [&](U raw, O pos) {
                        const U id = r16->id(raw);
                        const U km = CentreRanks::reverse_pairs(raw);
                        const U rc = ~raw;
                        ahead(id);
                        held[n++] = {O(km), pos, id, km > rc};
                        if (n == HELD) flush();
                    });
                    flush();
                }
                if (release_dna_pages && page > 0 && dna != nullptr) {
                    const O b0 = spans[base].lo / 4ULL;
                    const O b1 = std::min<O>(meta.dna_bytes, (spans[hi_i - 1].hi + 31ULL) / 4ULL);
                    const uintptr_t a = (uintptr_t(dna) + b0) & ~(page - 1);
                    const uintptr_t b = (uintptr_t(dna) + b1) & ~(page - 1);
                    if (b > a) madvise(reinterpret_cast<void*>(a), b - a, MADV_DONTNEED);
                }
            }
        } else {
            auto spans = CentreRanks17::intervals(g, STRIPE_BP);
            const size_t wave = size_t(std::max(1, nt)) * 4ULL;
            for (size_t base = 0; base < spans.size(); base += wave) {
                const size_t hi_i = std::min(spans.size(), base + wave);
                #pragma omp parallel for num_threads(nt) schedule(dynamic, 1)
                for (size_t si = base; si < hi_i; ++si) {
                    const int tid = omp_get_thread_num();
                    Hit held[HELD];
                    size_t n = 0;
                    const auto flush = [&] { for (size_t h = 0; h < n; ++h) fn(tid, held[h].id, held[h].rev, held[h].km, held[h].pos); n = 0; };
                    r17->visit(g.bits.data(), spans[si].lo, spans[si].hi, [&](O raw, O pos) {
                        const U id = r17->id(raw);
                        const O km = CentreRanks17::raw_to_msb(raw);
                        const O rc = CentreRanks17::rc_msb(raw);
                        ahead(id);
                        held[n++] = {km, pos, id, km > rc};
                        if (n == HELD) flush();
                    });
                    flush();
                }
                if (release_dna_pages && page > 0 && dna != nullptr) {
                    const O b0 = spans[base].lo / 4ULL;
                    const O b1 = std::min<O>(meta.dna_bytes, (spans[hi_i - 1].hi + 31ULL) / 4ULL);
                    const uintptr_t a = (uintptr_t(dna) + b0) & ~(page - 1);
                    const uintptr_t b = (uintptr_t(dna) + b1) & ~(page - 1);
                    if (b > a) madvise(reinterpret_cast<void*>(a), b - a, MADV_DONTNEED);
                }
            }
        }
    }
    template<class Genome, class Fn>
    void scan_stripes(const Genome& g, int nt, bool release_dna_pages, Fn&& fn) const { scan_stripes(g, nt, release_dna_pages, [](U) {}, fn); }
};

// Parse and bind a checksum-verified V4 buffer [archive .. archive + payload_end).
inline std::unique_ptr<DirectStateV4> load_v4(
    int fd,
    const uint8_t* archive,
    size_t payload_end,
    std::vector<U>& junc_bkt_out,
    std::vector<O>& junc_keys_out,
    std::vector<U>& junc_off_out,
    std::vector<O>& junc_vals_out,
    std::vector<O>& hv_keys_out,
    std::vector<O>& hv_off_out,
    int nt
) {
    nt = std::max(1, nt);
    auto st = std::make_unique<DirectStateV4>();
    need(sizeof(HeaderV4) <= payload_end, "Truncated V4 header");
    size_t pos = 0;
    auto rd_bytes = [&](void* dst, size_t n) {
        need(n <= payload_end - pos, "Truncated V4 stream");
        if (fd >= 0) need(index_read(fd, pos, dst, n), "Cannot read V4 index");
        else std::memcpy(dst, archive + pos, n);
        pos += n;
    };
    auto unpack_bytes = [&](void* dst, size_t expected_bytes) {
        ChunkHdr c{};
        rd_bytes(&c, sizeof(c));
        need(c.size == expected_bytes && c.stored <= c.size && c.stored <= payload_end - pos, "Invalid V4 chunk");
        if (c.stored == c.size) {
            if (c.size) rd_bytes(dst, size_t(c.size));
        } else {
            need(c.stored > 0 && c.size <= 1032ULL * c.stored, "Corrupt compressed V4 chunk");
            std::vector<uint8_t> tmp(static_cast<size_t>(c.stored));
            rd_bytes(tmp.data(), tmp.size());
            uLongf out_len = static_cast<uLongf>(expected_bytes);
            int zrc = uncompress(static_cast<Bytef*>(dst), &out_len, tmp.data(), static_cast<uLong>(tmp.size()));
            need(zrc == Z_OK && out_len == expected_bytes, "Corrupt compressed V4 payload");
        }
    };
    auto unpack_vec = [&]<class V>(V& v, size_t count) {
        const size_t stride = sizeof(typename V::value_type);
        need(count <= (SIZE_MAX / stride), "Oversized V4 vector");
        const size_t nbytes = count * stride;
        // Validate ChunkHdr BEFORE resizing vector (DoS / OOM protection on crafted files!)
        need(sizeof(ChunkHdr) <= payload_end - pos, "Truncated V4 chunk header");
        ChunkHdr peek{};
        if (fd >= 0) need(index_read(fd, pos, &peek, sizeof(peek)), "Cannot peek V4 chunk");
        else std::memcpy(&peek, archive + pos, sizeof(peek));
        need(peek.size == nbytes && peek.stored <= peek.size && peek.stored <= payload_end - pos - sizeof(ChunkHdr), "Invalid V4 chunk bounds");
        if (peek.stored < peek.size) need(peek.stored > 0 && peek.size <= 1032ULL * peek.stored, "Corrupt V4 compression ratio");
        v.resize(count);
        unpack_bytes(v.data(), nbytes);
    };

    rd_bytes(&st->meta, sizeof(HeaderV4));
    const auto& m = st->meta;
    need(m.magic == MAGIC_V7 && m.version == VERSION_V4, "Invalid V4 magic/version");
    need((m.k == 16 && m.s == 8 && m.t == 4) || (m.k == 17 && m.s == 9 && m.t == 4), "Invalid V4 seed parameters");
    need(m.length > 0 && m.length < (1ULL << 40), "Invalid V4 genome length");
    need(m.pos_bytes == (m.length > UINT32_MAX ? 5U : 4U), "Invalid V4 coordinate width");
    need(std::has_single_bit(O(m.bkt_mask) + 1ULL) && O(m.bkt_mask) + 1ULL >= PARTS, "Invalid V4 bucket mask");
    need(m.entries[0] == (m.length + 31ULL) / 32ULL + 2ULL && m.dna_bytes == 8ULL * m.entries[0] && m.dna_bytes <= payload_end,
         "Invalid V4 DNA dimensions");
    need(m.header_bytes <= (1ULL << 30), "Oversized V4 metadata header");

    st->init_ranks(nt);
    need(m.n_orbits == st->n_orbits(), "Inconsistent V4 orbit count");

    (void)unpack_bytes; (void)unpack_vec;
    struct PendingChunk {
        void* dst = nullptr;
        size_t expected = 0;
        size_t data_off = 0;
        size_t stored = 0;
    };
    std::vector<PendingChunk> pchunks;
    pchunks.reserve(12);
    auto queue_raw = [&](void* dst, size_t expected_bytes) {
        need(sizeof(ChunkHdr) <= payload_end - pos, "Truncated V4 chunk header");
        ChunkHdr c{};
        if (fd >= 0) need(index_read(fd, pos, &c, sizeof(c)), "Cannot read V4 chunk header");
        else std::memcpy(&c, archive + pos, sizeof(c));
        pos += sizeof(c);
        need(c.size == expected_bytes && c.stored <= c.size && c.stored <= payload_end - pos, "Invalid V4 chunk");
        if (c.stored < c.size) need(c.stored > 0 && c.size <= 1032ULL * c.stored, "Corrupt compressed V4 chunk");
        pchunks.push_back({dst, expected_bytes, pos, size_t(c.stored)});
        pos += size_t(c.stored);
    };
    auto queue_vec = [&]<class V>(V& v, size_t count) {
        const size_t stride = sizeof(typename V::value_type);
        need(count <= (SIZE_MAX / stride), "Oversized V4 vector");
        const size_t nbytes = count * stride;
        need(sizeof(ChunkHdr) <= payload_end - pos, "Truncated V4 chunk header");
        ChunkHdr peek{};
        if (fd >= 0) need(index_read(fd, pos, &peek, sizeof(peek)), "Cannot peek V4 chunk");
        else std::memcpy(&peek, archive + pos, sizeof(peek));
        need(peek.size == nbytes && peek.stored <= peek.size && peek.stored <= payload_end - pos - sizeof(ChunkHdr), "Invalid V4 chunk bounds");
        if (peek.stored < peek.size) need(peek.stored > 0 && peek.size <= 1032ULL * peek.stored, "Corrupt V4 compression ratio");
        v.resize(count);
        queue_raw(v.data(), nbytes);
    };

    st->header_blob.resize(size_t(m.header_bytes));
    queue_raw(st->header_blob.data(), size_t(m.header_bytes));
    queue_vec(junc_bkt_out, size_t(m.entries[8]));
    queue_vec(junc_keys_out, size_t(m.entries[9]));
    queue_vec(junc_off_out, size_t(m.entries[10]));
    queue_vec(junc_vals_out, size_t(m.entries[11]));
    queue_vec(st->iso.keys, size_t(m.reachable_keys));
    queue_vec(st->iso.starts, size_t(m.reachable_keys + 1ULL));
    queue_vec(st->iso.pos_lo, size_t(m.reachable_vals));
    if (m.pos_bytes == 5U) queue_vec(st->iso.pos_hi, size_t(m.reachable_vals));
    queue_vec(hv_keys_out, size_t(m.n_hv_keys));
    queue_vec(hv_off_out, size_t(m.n_hv_keys + 1ULL));

    int chunk_err = 0;
    #pragma omp parallel for num_threads(nt) schedule(dynamic, 1) reduction(|:chunk_err)
    for (size_t ci = 0; ci < pchunks.size(); ++ci) {
        const auto& pc = pchunks[ci];
        if (!pc.expected) continue;
        if (pc.stored == pc.expected) {
            if (fd >= 0) { if (!index_read(fd, pc.data_off, pc.dst, pc.expected)) chunk_err = 1; }
            else std::memcpy(pc.dst, archive + pc.data_off, pc.expected);
        } else {
            std::vector<uint8_t> tmp(pc.stored);
            if (fd >= 0) { if (!index_read(fd, pc.data_off, tmp.data(), pc.stored)) { chunk_err = 1; continue; } }
            else std::memcpy(tmp.data(), archive + pc.data_off, pc.stored);
            uLongf out_len = static_cast<uLongf>(pc.expected);
            int zrc = uncompress(static_cast<Bytef*>(pc.dst), &out_len, tmp.data(), static_cast<uLong>(pc.stored));
            if (zrc != Z_OK || out_len != pc.expected) chunk_err = 1;
        }
    }
    need(!chunk_err, "Corrupt compressed V4 payload");

    need(st->iso.starts.front() == 0 && st->iso.starts.back() == m.reachable_vals, "Invalid V4 reachable terminal");
    for (size_t i = 0; i < st->iso.keys.size(); ++i) {
        need((i == 0 || st->iso.keys[i] > st->iso.keys[i - 1]) && st->iso.starts[i] < st->iso.starts[i + 1], "Invalid V4 reachable key order");
    }
    st->iso.prepare();
    need(hv_off_out.front() == 0 && hv_off_out.back() == m.n_hv_pos, "Invalid V4 repeat terminal");
    const O max_km = (1ULL << (2 * m.k)) - 1ULL;
    for (size_t j = 0; j < m.n_hv_keys; ++j) {
        const O key = hv_keys_out[j];
        need(key <= max_km && (!j || key > hv_keys_out[j - 1]) &&
             hv_off_out[j + 1] <= m.n_hv_pos && hv_off_out[j + 1] > hv_off_out[j] &&
             hv_off_out[j + 1] - hv_off_out[j] > 256ULL, "Invalid ordered repeat table");
    }
    st->build_hv_hash(hv_keys_out.data(), hv_keys_out.size());

    auto align_pos = [&]() { pos = (pos + ALIGN64 - 1ULL) & ~(ALIGN64 - 1ULL); };
    align_pos();
    st->present_words = size_t((m.n_orbits + 63ULL) / 64ULL);
    const size_t pres_bytes = st->present_words * sizeof(O);
    need(pos <= payload_end && pres_bytes <= payload_end - pos, "Truncated V4 orbit bitmap");
    st->present_orbits = reinterpret_cast<const O*>(archive + pos);
    pos += pres_bytes;

    align_pos();
    const size_t hv_lo_bytes = size_t(m.n_hv_pos) * sizeof(U);
    need(pos <= payload_end && hv_lo_bytes <= payload_end - pos, "Truncated V4 repeat positions");
    st->hv_pos_lo = reinterpret_cast<const U*>(archive + pos);
    pos += hv_lo_bytes;

    if (m.pos_bytes == 5U) {
        align_pos();
        const size_t hv_hi_bytes = size_t(m.n_hv_pos);
        need(pos <= payload_end && hv_hi_bytes <= payload_end - pos, "Truncated V4 repeat high positions");
        st->hv_pos_hi = archive + pos;
        pos += hv_hi_bytes;
    }

    align_pos();
    st->n_hv_tiles = size_t((m.n_hv_pos + RepeatTileV4::TILE - 1ULL) / RepeatTileV4::TILE);
    const size_t hv_tile_bytes = st->n_hv_tiles * sizeof(RepeatTileV4);
    need(pos <= payload_end && hv_tile_bytes <= payload_end - pos, "Truncated V4 repeat tiles");
    st->hv_tiles = reinterpret_cast<const RepeatTileV4*>(archive + pos);
    pos += hv_tile_bytes;

    align_pos();
    need(pos <= payload_end && m.dna_bytes + sizeof(U) == payload_end - pos, "Invalid V4 packed genome span");
    st->dna = reinterpret_cast<const O*>(archive + pos);
    pos += size_t(m.dna_bytes);

    U marker = 0;
    std::memcpy(&marker, archive + pos, sizeof(U));
    need(marker == TRAILER_VERE, "Invalid V4 trailer");
    return st;
}

// Streaming low-RAM V4 compiler supporting (k=16, s=8, t=4) and (k=17, s=9, t=4) up to 1.1 Tb.
template<class Index, class ShaFn>
class CompilerV4 {
    Index& idx;
    const int nt;
    const double start_t;
    ShaFn sha_fn;
    HeaderV4 m{};
    std::unique_ptr<CentreRanks> r16;
    std::unique_ptr<CentreRanks17> r17;
    std::vector<O> present_orbits;
    std::vector<O> med_orbits;
    std::vector<O> hv_keys, hv_off;
    ReachablePairsV4 reachable;
    OptionalScratch disk;
    std::vector<uint8_t> freq_mem; // fallback only if disk.fd < 0

    struct HvSlot { O raw = UINT64_MAX, offset = 0; U count = 0; };
    std::vector<HvSlot> hv_map;
    size_t hv_mask = 0;

    struct Link { O key, middle, pos; };

    void init_hv_map() {
        if (hv_keys.empty()) return;
        size_t cap = std::bit_ceil(hv_keys.size() * 2 + 16);
        hv_map.assign(cap, {});
        hv_mask = cap - 1;
        for (size_t i = 0; i < hv_keys.size(); ++i) {
            size_t b = size_t(mix64(hv_keys[i])) & hv_mask;
            while (hv_map[b].raw != UINT64_MAX) b = (b + 1) & hv_mask;
            hv_map[b] = {hv_keys[i], hv_off[i], U(hv_off[i + 1] - hv_off[i])};
        }
    }
    const HvSlot* lookup_hv(O ck) const noexcept {
        if (hv_map.empty()) return nullptr;
        size_t b = size_t(mix64(ck)) & hv_mask;
        while (hv_map[b].raw != ck && hv_map[b].raw != UINT64_MAX) b = (b + 1) & hv_mask;
        return hv_map[b].raw == ck ? &hv_map[b] : nullptr;
    }

    template<class Fn>
    void parallel(size_t n, Fn work) {
        std::exception_ptr err;
        #pragma omp parallel for num_threads(nt) schedule(dynamic, 1)
        for (size_t i = 0; i < n; ++i) {
            try { work(i); }
            catch (...) {
                #pragma omp critical(vn_v4_err)
                { if (!err) err = std::current_exception(); }
            }
        }
        if (err) std::rethrow_exception(err);
    }

    std::vector<CentreRanks::Span> make_spans() const {
        return r16 ? CentreRanks::intervals(idx.genome, STRIPE_BP) : CentreRanks17::intervals(idx.genome, STRIPE_BP);
    }

    template<class Visit, class Retire>
    void scan_waves(const std::vector<CentreRanks::Span>& spans, Visit visit, Retire retire) {
        const size_t n = spans.size();
        const size_t step = size_t(std::max(1, nt));
        const size_t page = size_t(sysconf(_SC_PAGESIZE));
        for (size_t lo = 0; lo < n; lo += step) {
            const size_t cnt = std::min(step, n - lo);
            parallel(cnt, [&](size_t j) {
                const auto& sp = spans[lo + j];
                if (r16) {
                    r16->visit(idx.genome.bits.data(), sp.lo, sp.hi, [&](U raw, O pos) {
                        const U id = r16->id(raw);
                        const O km = CentreRanks::reverse_pairs(raw);
                        const O rc = U(~raw);
                        visit(j, id, km, rc, pos);
                    });
                } else {
                    r17->visit(idx.genome.bits.data(), sp.lo, sp.hi, [&](O raw, O pos) {
                        const U id = r17->id(raw);
                        const O km = CentreRanks17::raw_to_msb(raw);
                        const O rc = CentreRanks17::rc_msb(raw);
                        visit(j, id, km, rc, pos);
                    });
                }
            });
            for (size_t j = 0; j < cnt; ++j) retire(j, lo + j);
            if (idx.private_image && idx.packed_base != nullptr && page > 0) {
                // Only evict file-backed DNA pages (private_image tracks file-backed attach here)
                const O b0 = (spans[lo].lo / 4ULL) & ~O(page - 1);
                const O b1 = std::min<O>(m.dna_bytes, (spans[lo + cnt - 1].hi / 4ULL)) & ~O(page - 1);
                if (b1 > b0) madvise(static_cast<uint8_t*>(idx.packed_base) + b0, size_t(b1 - b0), MADV_DONTNEED);
            }
        }
    }

public:
    CompilerV4(Index& ref, int threads, double t0, ShaFn sfn)
        : idx(ref), nt(std::max(1, threads)), start_t(t0), sha_fn(sfn) {}

    std::tuple<void*, size_t, int> run(const std::string& gtf_path) {
        m.k = U(idx.k); m.s = U(idx.s); m.t = U(idx.t);
        m.bkt_mask = idx.bkt_mask;
        m.length = idx.genome.total_len;
        m.pos_bytes = (m.length > UINT32_MAX) ? 5U : 4U;
        m.dna_bytes = idx.genome.bits.size() * sizeof(O);
        if (m.k == 16) r16 = std::make_unique<CentreRanks>();
        else r17 = std::make_unique<CentreRanks17>(nt);
        m.n_orbits = r16 ? r16->size() : r17->size();

        // Move genome.bits into file-backed mmap when possible so MADV_DONTNEED bounds build RSS <= 1.25 GiB even at 5.83+ Gb!
        OptionalScratch bases_file;
        bool dna_file_backed = false;
        if (idx.packed_base != nullptr && idx.genome.bits.data() == static_cast<const O*>(idx.packed_base)) {
            // Already paged into a file by load_fasta_paged()!
            dna_file_backed = idx.private_image;
        } else if (bases_file.fd >= 0 && bases_file.write_all(0, idx.genome.bits.data(), size_t(m.dna_bytes))) {
            void* p = ::mmap(nullptr, size_t(m.dna_bytes), PROT_READ, MAP_PRIVATE, bases_file.fd, 0);
            if (p != MAP_FAILED) {
                std::vector<O>().swap(idx.genome.bits.owned);
                idx.packed_base = p;
                idx.packed_size = size_t(m.dna_bytes);
                idx.private_image = true;
                dna_file_backed = true;
                idx.genome.bits.bind_ext(static_cast<const O*>(p), size_t(m.dna_bytes / sizeof(O)));
                madvise(p, size_t(m.dna_bytes), MADV_DONTNEED);
            }
        }

        const auto spans = make_spans();
        const size_t words = size_t((m.n_orbits + 63ULL) / 64ULL);
        present_orbits.assign(words, 0ULL);
        med_orbits.assign(words, 0ULL);

        // Phase 1: Multi-slice orbit census (1 slice on k=16, 4 slices on k=17 -> <= 455 MiB Census RAM!)
        const U n_slices = (m.k == 16) ? 1U : 4U;
        const U slice_len = U((m.n_orbits + n_slices - 1ULL) / n_slices);
        std::vector<uint16_t> counts(slice_len, 0);
        std::vector<std::unordered_map<O, O>> high(static_cast<size_t>(nt));
        bool freq_on_disk = (disk.fd >= 0);
        if (!freq_on_disk) freq_mem.resize(size_t(m.n_orbits), 0);

        for (U sl = 0; sl < n_slices; ++sl) {
            const U s_lo = sl * slice_len;
            const U s_hi = U(std::min<O>(m.n_orbits, O(sl + 1U) * slice_len));
            const U s_n = s_hi - s_lo;
            std::fill(counts.begin(), counts.begin() + s_n, 0);

            scan_waves(spans, [&](size_t tid, U id, O km, O rc, O) {
                if (id >= s_lo && id < s_hi) {
                    if (Census16::record(&counts[id - s_lo], km > rc) >= Index::MAX_COPIES) {
                        ++high[tid][std::min(km, rc)];
                    }
                }
            }, [](size_t, size_t) {});

            std::vector<uint8_t> freq_slice(s_n, 0);
            O sl_keys = 0, sl_primary = 0;
            const size_t w_lo = s_lo >> 6, w_hi = (s_hi + 63U) >> 6;
            #pragma omp parallel for num_threads(nt) reduction(+:sl_keys, sl_primary) schedule(static)
            for (size_t w = w_lo; w < w_hi; ++w) {
                O pres_w = 0, med_w = 0;
                for (unsigned b = 0; b < 64U; ++b) {
                    const O id = w * 64ULL + b;
                    if (id < s_lo || id >= s_hi) continue;
                    const uint16_t x = counts[id - s_lo];
                    const U tot = Census16::total(x);
                    if (tot > 0 && tot <= Index::MAX_COPIES) {
                        pres_w |= (1ULL << b);
                        if (tot > Index::B_CACHE) med_w |= (1ULL << b);
                        freq_slice[id - s_lo] = uint8_t(Census16::fwd(x) | (Census16::rev(x) << 4));
                        sl_primary += tot;
                        sl_keys += O(Census16::fwd(x) > 0) + O(Census16::rev(x) > 0);
                    }
                }
                if (pres_w) {
                    #pragma omp atomic update
                    present_orbits[w] |= pres_w;
                }
                if (med_w) {
                    #pragma omp atomic update
                    med_orbits[w] |= med_w;
                }
            }
            m.n_keys += sl_keys;
            m.n_primary += sl_primary;
            if (freq_on_disk) {
                if (!disk.write_all(s_lo, freq_slice.data(), s_n)) {
                    freq_on_disk = false;
                    freq_mem.resize(size_t(m.n_orbits), 0);
                    if (s_lo > 0) need(disk.read_all(0, freq_mem.data(), s_lo), "Cannot recover frequency table");
                    std::memcpy(freq_mem.data() + s_lo, freq_slice.data(), s_n);
                }
            } else {
                std::memcpy(freq_mem.data() + s_lo, freq_slice.data(), s_n);
            }
        }
        std::vector<uint16_t>().swap(counts);

        auto& excess = high[0];
        for (size_t t_i = 1; t_i < high.size(); ++t_i) {
            for (auto [k_v, n_v] : high[t_i]) excess[k_v] += n_v;
            high[t_i].clear();
        }
        hv_keys.reserve(excess.size());
        for (auto [k_v, _] : excess) hv_keys.push_back(k_v);
        std::sort(hv_keys.begin(), hv_keys.end());
        hv_off.reserve(hv_keys.size() + 1);
        m.n_hv_pos = 0;
        for (O k_v : hv_keys) {
            hv_off.push_back(m.n_hv_pos);
            m.n_hv_pos += O(Index::MAX_COPIES) + excess.at(k_v);
        }
        hv_off.push_back(m.n_hv_pos);
        m.n_hv_keys = hv_keys.size();
        excess.clear();
        high.clear();
        init_hv_map();

        // Phase 2: Collect high-copy (>256) positions and medium-copy (17..256) candidate pairs in one streaming pass!
        std::vector<U> hv_lo(size_t(m.n_hv_pos), 0U);
        std::vector<uint8_t> hv_hi(m.pos_bytes == 5U ? size_t(m.n_hv_pos) : 0ULL, 0U);
        std::vector<U> hv_cur(hv_map.size(), 0U);
        std::vector<std::vector<std::pair<O, O>>> local_med(static_cast<size_t>(nt));
        std::array<size_t, PARTS + 1> link_bkts{};
        const O link_disk_off = (m.n_orbits + ALIGN64 - 1ULL) & ~(ALIGN64 - 1ULL);
        O n_links = 0, prev_med_pos = 0, prev_med_km = 0;
        bool seen_med = false;
        std::vector<Link> link_mem;
        bool links_on_disk = freq_on_disk;
        std::vector<Link> link_batch;

        const O rmask = (1ULL << (2 * m.k)) - 1ULL;
        auto rc_k = [&](O x) -> O { return Index::rc_kmer_bits(x, int(m.k)) & rmask; };

        scan_waves(spans, [&](size_t j, U id, O km, O rc, O pos) {
            if ((med_orbits[id >> 6] >> (id & 63U)) & 1ULL) {
                local_med[j].emplace_back(pos, km);
            } else if (!((present_orbits[id >> 6] >> (id & 63U)) & 1ULL)) {
                const O ck = std::min(km, rc);
                const HvSlot* sl = lookup_hv(ck);
                need(sl != nullptr, "Missing frequent k-mer during V4 collection");
                const U idx_c = __atomic_fetch_add(&hv_cur[size_t(sl - hv_map.data())], 1U, __ATOMIC_RELAXED);
                need(idx_c < sl->count, "Frequent k-mer count overflow");
                const size_t dst_i = size_t(sl->offset) + idx_c;
                hv_lo[dst_i] = U(pos);
                if (m.pos_bytes == 5U) hv_hi[dst_i] = uint8_t(pos >> 32);
            }
        }, [&](size_t j, size_t) {
            link_batch.clear();
            for (const auto& [pos, km] : local_med[j]) {
                if (seen_med && pos >= prev_med_pos + 8ULL && pos <= prev_med_pos + 48ULL) {
                    const O mid = prev_med_km ^ mix64(km);
                    const O key = std::min(mix64(mid), mix64(rc_k(km) ^ mix64(rc_k(prev_med_km))));
                    ++link_bkts[1 + size_t(key >> (64 - PART_BITS))];
                    link_batch.push_back({key, mid, prev_med_pos});
                }
                prev_med_pos = pos;
                prev_med_km = km;
                seen_med = true;
            }
            local_med[j].clear();
            if (!link_batch.empty()) {
                if (links_on_disk) {
                    if (!disk.write_all(link_disk_off + n_links * sizeof(Link), link_batch.data(), link_batch.size() * sizeof(Link))) {
                        links_on_disk = false;
                        link_mem.resize(size_t(n_links));
                        if (n_links) need(disk.read_all(link_disk_off, link_mem.data(), size_t(n_links) * sizeof(Link)), "Cannot recover pair links");
                        link_mem.insert(link_mem.end(), link_batch.begin(), link_batch.end());
                    }
                } else {
                    link_mem.insert(link_mem.end(), link_batch.begin(), link_batch.end());
                }
                n_links += link_batch.size();
            }
        });
        std::vector<O>().swap(med_orbits);
        std::vector<U>().swap(hv_cur);
        std::vector<HvSlot>().swap(hv_map);

        // Phase 3: Suffix-sort frequent seeds (> 256 copies) identically to VER6 and build RepeatTiles!
        std::vector<RepeatTileV4> hv_tiles;
        if (!hv_keys.empty()) {
            struct Prefix { O first, pos; bool rev; };
            std::vector<std::vector<Prefix>> tls_p(static_cast<size_t>(nt));
            constexpr size_t HV_WAVE = 8192ULL;
            for (size_t hw0 = 0; hw0 < hv_keys.size(); hw0 += HV_WAVE) {
                const size_t hw1 = std::min(hv_keys.size(), hw0 + HV_WAVE);
                parallel(hw1 - hw0, [&](size_t wi) {
                    const size_t i = hw0 + wi;
                const O key = hv_keys[i];
                const size_t st_i = size_t(hv_off[i]), cnt = size_t(hv_off[i + 1] - hv_off[i]);
                auto get_p = [&](size_t k_i) -> O {
                    O lo = hv_lo[st_i + k_i];
                    return (m.pos_bytes == 5U) ? (lo | (O(hv_hi[st_i + k_i]) << 32)) : lo;
                };
                auto read_pref = [&](O p) -> Prefix {
                    const bool rev = idx.genome.get_kmer(p, int(m.k)) != key;
                    return {idx.context(p, rev, 0), p, rev};
                };
                auto before = [&](const Prefix& a, const Prefix& b) {
                    if (a.first != b.first) return a.first < b.first;
                    for (U blk = 1; blk < Index::HV_BLOCKS; ++blk) {
                        const O x = idx.context(a.pos, a.rev, blk), y = idx.context(b.pos, b.rev, blk);
                        if (x != y) return x < y;
                    }
                    return a.pos < b.pos;
                };
                auto& v = tls_p[size_t(omp_get_thread_num())];
                v.resize(cnt);
                for (size_t q = 0; q < cnt; ++q) v[q] = read_pref(get_p(q));
                std::sort(v.begin(), v.end(), before);
                for (size_t q = 0; q < cnt; ++q) {
                    hv_lo[st_i + q] = U(v[q].pos);
                    if (m.pos_bytes == 5U) hv_hi[st_i + q] = uint8_t(v[q].pos >> 32);
                }
                if (cnt > 65536) std::vector<Prefix>().swap(v);
                });
                if (dna_file_backed) idx.release_resident();
            }
            hv_tiles = build_repeat_tiles_v4(idx, hv_keys, hv_off, size_t(m.n_hv_pos), nt, [&](size_t i) -> O {
                O lo = hv_lo[i];
                return (m.pos_bytes == 5U) ? (lo | (O(hv_hi[i]) << 32)) : lo;
            });
            if (dna_file_backed) idx.release_resident();
        }

        // Spill sorted hv_lo / hv_hi / hv_tiles / present_orbits during ReachablePairs + GTF so 5.83 Gb peak RSS <= 1.25 GiB!
        OptionalScratch hv_spill;
        bool hv_spilled = false, pres_spilled = false;
        const size_t lo_b_sp = hv_lo.size() * sizeof(U);
        const size_t hi_b_sp = hv_hi.size();
        const size_t tl_b_sp = hv_tiles.size() * sizeof(RepeatTileV4);
        const size_t pr_b_sp = present_orbits.size() * sizeof(O);
        if (hv_spill.fd >= 0) {
            O sp_cur = 0;
            if (m.n_hv_pos > 0 &&
                hv_spill.write_all(sp_cur, hv_lo.data(), lo_b_sp) &&
                (hi_b_sp == 0 || hv_spill.write_all(sp_cur + lo_b_sp, hv_hi.data(), hi_b_sp)) &&
                (tl_b_sp == 0 || hv_spill.write_all(sp_cur + lo_b_sp + hi_b_sp, hv_tiles.data(), tl_b_sp))) {
                std::vector<U>().swap(hv_lo);
                std::vector<uint8_t>().swap(hv_hi);
                std::vector<RepeatTileV4>().swap(hv_tiles);
                hv_spilled = true;
                sp_cur += lo_b_sp + hi_b_sp + tl_b_sp;
            }
            if (pr_b_sp > 0 && hv_spill.write_all(sp_cur, present_orbits.data(), pr_b_sp)) {
                std::vector<O>().swap(present_orbits);
                pres_spilled = true;
            }
#if defined(__linux__)
            if (hv_spilled || pres_spilled) posix_fadvise(hv_spill.fd, 0, 0, POSIX_FADV_DONTNEED);
#endif
#if defined(__GLIBC__)
            malloc_trim(0);
#endif
        }

        // Phase 4: Exact ReachablePairs pruning (generalized to k=16 & k=17 and 40-bit positions!)
        if (n_links > 0) {
            std::partial_sum(link_bkts.begin(), link_bkts.end(), link_bkts.begin());
            std::vector<Link> links(static_cast<size_t>(n_links));
            auto wr_off = link_bkts;
            if (links_on_disk) {
                std::vector<Link> buf(1ULL << 16);
                for (O a = 0; a < n_links; a += buf.size()) {
                    const size_t c = size_t(std::min<O>(n_links - a, buf.size()));
                    need(disk.read_all(link_disk_off + a * sizeof(Link), buf.data(), c * sizeof(Link)), "Cannot read pair links");
                    for (size_t i = 0; i < c; ++i) links[wr_off[size_t(buf[i].key >> (64 - PART_BITS))]++] = buf[i];
                }
            } else {
                for (const auto& lk : link_mem) links[wr_off[size_t(lk.key >> (64 - PART_BITS))]++] = lk;
                std::vector<Link>().swap(link_mem);
            }
            parallel(PARTS, [&](size_t pt) {
                std::sort(links.begin() + link_bkts[pt], links.begin() + link_bkts[pt + 1],
                          [](const Link& a, const Link& b) { return a.key < b.key; });
            });
            size_t kept_out = 0;
            for (size_t i = 0; i < links.size(); ) {
                size_t j = i + 1;
                while (j < links.size() && links[j].key == links[i].key) ++j;
                if (j - i <= 48) {
                    for (size_t q = i; q < j; ++q) links[kept_out++] = links[q];
                }
                i = j;
            }
            links.resize(kept_out);
            m.n_pair_vals = kept_out;
            std::sort(links.begin(), links.end(), [](const Link& a, const Link& b) {
                return a.middle != b.middle ? a.middle < b.middle : a.pos < b.pos;
            });
            m.n_pair_keys = 0;
            for (size_t i = 0; i < links.size(); ) {
                size_t j = i + 1;
                while (j < links.size() && links[j].middle == links[i].middle) ++j;
                ++m.n_pair_keys;
                i = j;
            }

            std::vector<std::pair<O, O>> matches;
            auto emit_lk = [&](const Link& x) { matches.emplace_back(mix64(x.middle), x.pos); };
            if (m.n_pair_keys == 0) {
                // empty
            } else if (12ULL * m.n_pair_keys + 5ULL * m.n_pair_vals < (m.n_orbits + 7ULL) / 8ULL) {
                for (const auto& x : links) emit_lk(x);
            } else {
                const unsigned max_pbits = 64U - 2U * m.k; // 32 for k=16, 30 for k=17!
                const unsigned bits = std::min<unsigned>(max_pbits, unsigned(std::bit_width(m.n_pair_keys - 1ULL)));
                std::vector<U> first((size_t(1) << bits) + 1ULL, 0U);
                auto group = [&](O term) -> size_t { return bits ? size_t(term >> (64U - bits)) : 0ULL; };
                size_t wr = 0;
                for (size_t i = 0; i < links.size(); ++i) {
                    const size_t g_i = group(links[i].middle);
                    while (wr <= g_i) first[wr++] = U(i);
                }
                while (wr < first.size()) first[wr++] = U(links.size());

                void* freq_map = MAP_FAILED;
                const uint8_t* freq_ptr = nullptr;
                if (freq_on_disk) {
                    freq_map = ::mmap(nullptr, size_t(m.n_orbits), PROT_READ, MAP_PRIVATE, disk.fd, 0);
                    if (freq_map != MAP_FAILED) freq_ptr = static_cast<const uint8_t*>(freq_map);
                    else {
                        freq_mem.resize(size_t(m.n_orbits));
                        need(disk.read_all(0, freq_mem.data(), size_t(m.n_orbits)), "Cannot read orbit frequencies");
                        freq_ptr = freq_mem.data();
                    }
                } else freq_ptr = freq_mem.data();

                auto copies = [&](O word, U id) -> U {
                    return (U(freq_ptr[id]) >> (4U * (word > rc_k(word)))) & 15U;
                };
                std::vector<std::vector<O>> by_thread(static_cast<size_t>(nt));
                auto visit_y = [&](int tid, U id_y, O y) {
                    const O v = mix64(y);
                    const size_t b = group(v);
                    for (size_t j = first[b]; j < first[b + 1]; ++j) {
                        const O mid = links[j].middle;
                        if (j > first[b] && mid == links[j - 1].middle) continue;
                        const O a = mid ^ v;
                        if (a > rmask) continue;
                        bool ok_x = false;
                        U id_x = 0;
                        if (r16) {
                            const U u = CentreRanks::reverse_pairs(U(a));
                            ok_x = r16->valid(u);
                            if (ok_x) id_x = r16->id(u);
                        } else {
                            const O u = CentreRanks17::msb_to_raw(a);
                            ok_x = r17->valid(u);
                            if (ok_x) id_x = r17->id(u);
                        }
                        if (!ok_x || copies(a, id_x) + copies(y, id_y) >= Census16::limit) continue;
                        auto& out_t = by_thread[size_t(tid)];
                        out_t.push_back(mid);
                        out_t.push_back(rc_k(y) ^ mix64(rc_k(a)));
                    }
                };
                if (r16) {
                    parallel(1U << 16, [&](size_t c) {
                        const int tid = omp_get_thread_num();
                        r16->orbits(U(c), [&](U id, U raw) {
                            visit_y(tid, id, CentreRanks::reverse_pairs(raw));
                            visit_y(tid, id, U(~raw));
                        });
                    });
                } else {
                    const size_t nc17 = CentreRanks17::num_centres();
                    constexpr size_t CWAVE = 16384ULL;
                    for (size_t c0 = 0; c0 < nc17; c0 += CWAVE) {
                        const size_t c1 = std::min(nc17, c0 + CWAVE);
                        parallel(c1 - c0, [&](size_t ci) {
                            const size_t c = c0 + ci;
                            const int tid = omp_get_thread_num();
                            r17->orbits(U(c), [&](U id, O raw) {
                                visit_y(tid, id, CentreRanks17::raw_to_msb(raw));
                                visit_y(tid, id, CentreRanks17::rc_msb(raw));
                            });
                        });
                        if (freq_map != MAP_FAILED) madvise(freq_map, size_t(m.n_orbits), MADV_DONTNEED);
                    }
                }
                if (freq_map != MAP_FAILED) ::munmap(freq_map, size_t(m.n_orbits));
                std::vector<uint8_t>().swap(freq_mem);

                std::vector<O> keep;
                size_t ktot = 0;
                for (const auto& v : by_thread) ktot += v.size();
                keep.reserve(ktot);
                for (auto& v : by_thread) { keep.insert(keep.end(), v.begin(), v.end()); std::vector<O>().swap(v); }
                std::sort(keep.begin(), keep.end());
                keep.erase(std::unique(keep.begin(), keep.end()), keep.end());
                size_t cur = 0;
                for (const auto& lk : links) {
                    while (cur < keep.size() && keep[cur] < lk.middle) ++cur;
                    if (cur == keep.size()) break;
                    if (keep[cur] == lk.middle) emit_lk(lk);
                }
            }
            std::vector<Link>().swap(links);
            std::sort(matches.begin(), matches.end());
            for (const auto& [lbl, pos] : matches) {
                if (reachable.keys.empty() || reachable.keys.back() != lbl) {
                    reachable.keys.push_back(lbl);
                    reachable.starts.push_back(O(reachable.pos_lo.size()));
                }
                reachable.pos_lo.push_back(U(pos));
                if (m.pos_bytes == 5U) reachable.pos_hi.push_back(uint8_t(pos >> 32));
            }
        }
        reachable.starts.push_back(O(reachable.pos_lo.size()));
        m.reachable_keys = reachable.keys.size();
        m.reachable_vals = reachable.pos_lo.size();
        if (disk.fd >= 0) { ::close(disk.fd); disk.fd = -1; }

        // Phase 5: Load GTF and build junction syncmers
        idx.gtf.load_gtf(gtf_path, idx.genome);
        if (dna_file_backed) idx.release_resident();
        idx.gtf.unique_exons.clear();
        idx.gtf.unique_exons.shrink_to_fit();
        idx.build_junction_syncmers();
        if (dna_file_backed) idx.release_resident();
        m.mean_annot_junc_bits = idx.gtf.mean_annot_junc_bits;
        m.mean_annot_pwm_bits = idx.gtf.mean_annot_pwm_bits;
        idx.build_sec = omp_get_wtime() - start_t;

        m.entries = {
            idx.genome.bits.size(), O(idx.bkt_mask) + 2ULL, m.n_keys, m.n_keys + 1ULL, m.n_primary,
            m.n_pair_keys, m.n_pair_keys + 1ULL, m.n_pair_vals,
            idx.junc_bkt.size(), idx.junc_keys.size(), idx.junc_off.size(), idx.junc_vals.size(),
            m.n_hv_keys, m.n_hv_keys + 1ULL, m.n_hv_pos
        };

        std::string sha = sha_fn(m, present_orbits, hv_keys);
        std::memset(m.index_sha256, 0, sizeof(m.index_sha256));
        std::memcpy(m.index_sha256, sha.data(), std::min<size_t>(64, sha.size()));

        std::ostringstream hdr_os(std::ios::binary);
        idx.write_header(hdr_os, &m.entries);
        need(hdr_os.good(), "Cannot serialize V4 embedded header");
        std::string hdr_str = std::move(hdr_os).str();
        m.header_bytes = hdr_str.size();

        // Phase 6: Stream out single-pass sealed V4 image!
        SealedImageBuilder out;
        out.begin_header(m);
        out.pack_bytes(hdr_str.data(), hdr_str.size(), true);
        std::string().swap(hdr_str);

        out.pack_vec(idx.junc_bkt, true);
        out.pack_vec(idx.junc_keys, true);
        out.pack_vec(idx.junc_off, true);
        out.pack_vec(idx.junc_vals, true);

        out.pack_vec(reachable.keys, true);
        out.pack_vec(reachable.starts, true);
        out.pack_vec(reachable.pos_lo, true);
        if (m.pos_bytes == 5U) out.pack_vec(reachable.pos_hi, true);
        reachable = ReachablePairsV4{};

        out.pack_vec(hv_keys, true);
        out.pack_vec(hv_off, true);
        std::vector<O>().swap(hv_keys);
        std::vector<O>().swap(hv_off);

        out.mark_meta_end();
        if (pres_spilled) {
            std::vector<uint8_t> blk(1ULL << 22);
            const O pr_off = hv_spilled ? O(lo_b_sp + hi_b_sp + tl_b_sp) : 0ULL;
            for (size_t a = 0; a < pr_b_sp; a += blk.size()) {
                size_t z = std::min(pr_b_sp - a, blk.size());
                need(hv_spill.read_all(pr_off + a, blk.data(), z), "Cannot read spilled orbit presence");
                out.append(blk.data(), z);
            }
        } else {
            out.append(present_orbits.data(), present_orbits.size() * sizeof(O));
            std::vector<O>().swap(present_orbits);
        }

        out.pad64();
        if (hv_spilled) {
            std::vector<uint8_t> blk(1ULL << 22);
            for (size_t a = 0; a < lo_b_sp; a += blk.size()) {
                size_t z = std::min(lo_b_sp - a, blk.size());
                need(hv_spill.read_all(a, blk.data(), z), "Cannot read spilled frequent positions");
                out.append(blk.data(), z);
            }
            if (m.pos_bytes == 5U) {
                out.pad64();
                for (size_t a = 0; a < hi_b_sp; a += blk.size()) {
                    size_t z = std::min(hi_b_sp - a, blk.size());
                    need(hv_spill.read_all(lo_b_sp + a, blk.data(), z), "Cannot read spilled high frequent positions");
                    out.append(blk.data(), z);
                }
            }
            out.pad64();
            for (size_t a = 0; a < tl_b_sp; a += blk.size()) {
                size_t z = std::min(tl_b_sp - a, blk.size());
                need(hv_spill.read_all(lo_b_sp + hi_b_sp + a, blk.data(), z), "Cannot read spilled repeat tiles");
                out.append(blk.data(), z);
            }
        } else {
            if (!hv_lo.empty()) out.append(hv_lo.data(), hv_lo.size() * sizeof(U));
            std::vector<U>().swap(hv_lo);
            if (m.pos_bytes == 5U) {
                out.pad64();
                if (!hv_hi.empty()) out.append(hv_hi.data(), hv_hi.size());
                std::vector<uint8_t>().swap(hv_hi);
            }
            out.pad64();
            if (!hv_tiles.empty()) out.append(hv_tiles.data(), hv_tiles.size() * sizeof(RepeatTileV4));
            std::vector<RepeatTileV4>().swap(hv_tiles);
        }

        out.pad64();
        if (dna_file_backed && idx.packed_base == idx.genome.bits.data()) {
            out.append_mapped_dna(idx.packed_base, size_t(m.dna_bytes), true);
        } else {
            out.append(idx.genome.bits.data(), size_t(m.dna_bytes));
        }

        return out.finish();
    }
};

// Upgrade an already-loaded dense VER6 index (k=16 or k=17) directly to a sealed V4 file!
template<class Index>
inline void encode_v4_from_dense(const Index& idx, const std::string& out_path, int nt) {
    nt = std::max(1, nt);
    HeaderV4 m{};
    m.k = U(idx.k); m.s = U(idx.s); m.t = U(idx.t);
    m.bkt_mask = idx.bkt_mask;
    m.length = idx.genome.total_len;
    m.pos_bytes = (m.length > UINT32_MAX) ? 5U : 4U;
    m.dna_bytes = idx.genome.bits.size() * sizeof(O);
    std::unique_ptr<CentreRanks> r16;
    std::unique_ptr<CentreRanks17> r17;
    if (m.k == 16) r16 = std::make_unique<CentreRanks>();
    else r17 = std::make_unique<CentreRanks17>(nt);
    m.n_orbits = r16 ? r16->size() : r17->size();
    m.n_keys = idx.fp_arr.size();
    m.n_primary = idx.num_postings();
    m.n_pair_keys = idx.l2_keys.size();
    m.n_pair_vals = idx.l2_vals.size();
    m.n_hv_keys = idx.hv_keys.size();
    m.n_hv_pos = idx.use_64bit_pos ? idx.hv_pos64.size() : idx.hv_pos32.size();
    m.mean_annot_junc_bits = idx.gtf.mean_annot_junc_bits;
    m.mean_annot_pwm_bits = idx.gtf.mean_annot_pwm_bits;

    const size_t words = size_t((m.n_orbits + 63ULL) / 64ULL);
    std::vector<O> present_orbits(words, 0ULL);
    #pragma omp parallel for num_threads(nt) schedule(static, 4096)
    for (size_t i = 0; i < idx.fp_arr.size(); ++i) {
        const O pos0 = idx.get_posting(idx.get_post_off(i));
        const O km = idx.genome.get_kmer(pos0, idx.k);
        const U id = r16 ? r16->id(CentreRanks::msb_to_raw(km)) : r17->id(CentreRanks17::msb_to_raw(km));
        O* wp = &present_orbits[id >> 6];
        const O bit = 1ULL << (id & 63U);
        if (!(__atomic_load_n(wp, __ATOMIC_RELAXED) & bit))
            __atomic_fetch_or(wp, bit, __ATOMIC_RELAXED);
    }

    // Prune ReachablePairs on k=16 (shrinking 23M raw L2 vals -> ~3M vals, saving 235 MiB disk & RAM!)
    std::vector<O> r_keys, r_starts;
    std::vector<U> r_lo;
    std::vector<uint8_t> r_hi;
    if (m.k == 16 && m.pos_bytes == 4U && !idx.use_64bit_off) {
        index_stream::ReachablePairs pruned;
        pruned.build(idx, *r16, nt);
        r_keys = std::move(pruned.keys);
        r_starts.resize(pruned.starts.size());
        for (size_t i = 0; i < pruned.starts.size(); ++i) r_starts[i] = pruned.starts[i];
        r_lo = std::move(pruned.positions);
    } else {
        r_keys.assign(idx.l2_keys.data(), idx.l2_keys.data() + idx.l2_keys.size());
        r_starts.resize(idx.l2_off.size());
        for (size_t i = 0; i < idx.l2_off.size(); ++i) r_starts[i] = idx.l2_off[i];
        r_lo.resize(idx.l2_vals.size());
        if (m.pos_bytes == 5U) r_hi.resize(idx.l2_vals.size());
        for (size_t i = 0; i < idx.l2_vals.size(); ++i) {
            const O v = idx.l2_vals[i];
            r_lo[i] = U(v);
            if (m.pos_bytes == 5U) r_hi[i] = uint8_t(v >> 32);
        }
    }
    m.reachable_keys = r_keys.size();
    m.reachable_vals = r_lo.size();

    std::vector<O> hk_vec(idx.hv_keys.data(), idx.hv_keys.data() + idx.hv_keys.size());
    std::vector<O> ho_vec(idx.hv_off.data(), idx.hv_off.data() + idx.hv_off.size());
    std::vector<RepeatTileV4> hv_tiles = build_repeat_tiles_v4(idx, hk_vec, ho_vec, size_t(m.n_hv_pos), nt, [&](size_t i) -> O {
        return idx.use_64bit_pos ? idx.hv_pos64[i] : O(idx.hv_pos32[i]);
    });

    m.entries = {
        idx.genome.bits.size(), O(idx.bkt_mask) + 2ULL, m.n_keys, m.n_keys + 1ULL, m.n_primary,
        m.n_pair_keys, m.n_pair_keys + 1ULL, m.n_pair_vals,
        idx.junc_bkt.size(), idx.junc_keys.size(), idx.junc_off.size(), idx.junc_vals.size(),
        m.n_hv_keys, m.n_hv_keys + 1ULL, m.n_hv_pos
    };
    std::ostringstream hdr_os(std::ios::binary);
    idx.write_header(hdr_os, &m.entries);
    need(hdr_os.good(), "Cannot serialize V4 embedded header");
    std::string hdr_str = std::move(hdr_os).str();
    m.header_bytes = hdr_str.size();

    SealedImageBuilder out;
    out.begin_header(m);
    out.pack_bytes(hdr_str.data(), hdr_str.size(), true);
    out.pack_vec(idx.junc_bkt, true);
    out.pack_vec(idx.junc_keys, true);
    out.pack_vec(idx.junc_off, true);
    out.pack_vec(idx.junc_vals, true);
    out.pack_vec(r_keys, true);
    out.pack_vec(r_starts, true);
    out.pack_vec(r_lo, true);
    if (m.pos_bytes == 5U) out.pack_vec(r_hi, true);
    out.pack_vec(idx.hv_keys, true);
    out.pack_vec(idx.hv_off, true);
    out.mark_meta_end();
    out.append(present_orbits.data(), present_orbits.size() * sizeof(O));
    out.pad64();
    if (m.pos_bytes == 5U) {
        std::vector<U> hlo(size_t(m.n_hv_pos));
        std::vector<uint8_t> hhi(size_t(m.n_hv_pos));
        for (size_t i = 0; i < m.n_hv_pos; ++i) {
            const O v = idx.hv_pos64[i];
            hlo[i] = U(v);
            hhi[i] = uint8_t(v >> 32);
        }
        if (!hlo.empty()) out.append(hlo.data(), hlo.size() * sizeof(U));
        out.pad64();
        if (!hhi.empty()) out.append(hhi.data(), hhi.size());
    } else {
        if (idx.hv_pos32.size()) out.append(idx.hv_pos32.data(), idx.hv_pos32.size() * sizeof(U));
    }
    out.pad64();
    if (!hv_tiles.empty()) out.append(hv_tiles.data(), hv_tiles.size() * sizeof(RepeatTileV4));
    out.pad64();
    out.append(idx.genome.bits.data(), size_t(m.dna_bytes));
    auto [img_base, img_sz, img_fd] = out.finish();
    std::ofstream os(out_path, std::ios::binary);
    need(bool(os), "Cannot open index for write");
    constexpr size_t BLK = 1ULL << 22;
    for (size_t a = 0; a < img_sz; a += BLK) {
        os.write(static_cast<const char*>(img_base) + a, static_cast<std::streamsize>(std::min(img_sz - a, BLK)));
    }
    ::munmap(img_base, img_sz);
    if (img_fd >= 0) ::close(img_fd);
    os.close();
    need(bool(os), "Cannot write V4 reference");
}

} // namespace vernier::direct_v4
