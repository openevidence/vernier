#pragma once
#include <cstdint>
#if defined(__GLIBC__)
#include <malloc.h>
#endif
#include <algorithm>
#include <array>
#include <cmath>
#include <exception>
#include <memory>
#include <random>
#include <thread>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include "vernier_source.hpp"
#include "vernier_linked.hpp"
#include <atomic>
#include <tuple>
#include <mutex>
#include <numeric>
#include <stdexcept>
#include <string>
#include <unistd.h>
#include <unordered_map>
#include <unordered_set>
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

#include "vernier_cells.hpp"
#include "vernier_sidecar.hpp"

namespace vernier {

struct SamUmiKey {
    std::string cb;
    uint32_t gene_idx = 0;
    std::string raw_umi;
    bool operator==(const SamUmiKey& o) const {
        return gene_idx == o.gene_idx && cb == o.cb && raw_umi == o.raw_umi;
    }
};

struct SamUmiKeyHash {
    size_t operator()(const SamUmiKey& k) const noexcept {
        uint64_t h = 0xcbf29ce484222325ULL;
        for (unsigned char c : k.cb) { h ^= c; h *= 0x100000001b3ULL; }
        h ^= 0x9e3779b97f4a7c15ULL ^ uint64_t(k.gene_idx);
        h *= 0x100000001b3ULL;
        for (unsigned char c : k.raw_umi) { h ^= c; h *= 0x100000001b3ULL; }
        return static_cast<size_t>(h);
    }
};

struct SamCorrectionMaps {
    std::unordered_map<std::string, std::string> cb_remap;
    std::unordered_map<SamUmiKey, std::string, SamUmiKeyHash> umi_remap;
    std::unordered_set<std::string> valid_cbs;                // barcodes of the matrix: the only ones a CB tag may name
    bool matrix_known = false;                                // an empty matrix has no barcodes, so no read gets a tag
    std::unordered_map<std::string, char> umi_tail;           // raw barcode -> first UMI base that was read as its last base
    bool has_umi = false;
    std::mutex mu;
};



// A barcode one base short hands the first UMI base to the barcode. Written twice behind the UMI, that base keeps two
// molecules that differ in it alone at distance 2, so edit-1 deduplication cannot join them.
static inline uint64_t append_shifted_base(uint64_t umi_pk, uint64_t base) {
    const uint64_t len = (umi_pk >> 58) & 31ULL;
    if ((umi_pk >> 63) != 0 || len == 0) return umi_pk;
    const uint64_t out = std::min<uint64_t>(28ULL, len + 2ULL), at = 2ULL * (out - 2ULL);
    return (out << 58) | (umi_pk & ((1ULL << at) - 1ULL)) | (((base & 3ULL) * 5ULL) << at);
}

static inline uint64_t q_mix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static inline uint64_t q_fnv1a(const std::string& s) {
    uint64_t h = 0xcbf29ce484222325ULL;
    for (unsigned char c : s) { h ^= c; h *= 0x100000001b3ULL; }
    return h;
}

// Pack ACGT strings up to 28 bp into a single uint64_t:
//   bit 63 == 0 -> inline 2-bit packed: bits [58..62] = length (0..28), bits [0..2L-1] = 2-bit bases
//   bit 63 == 1 -> fallback string-pool index in bits [0..62] (for >28 bp or strings containing 'N'/non-ACGT)
static inline bool pack_dna_inline_ptr(const char* s, size_t n, uint64_t& out) {
    if (n > 28) return false;
    static constexpr uint8_t LUT[256] = {
        4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
        4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
        4,0,4,1,4,4,4,2,4,4,4,4,4,4,4,4, 4,4,4,4,3,4,4,4,4,4,4,4,4,4,4,4,
        4,0,4,1,4,4,4,2,4,4,4,4,4,4,4,4, 4,4,4,4,3,4,4,4,4,4,4,4,4,4,4,4,
        4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
        4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
        4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
        4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
    };
    uint64_t v = uint64_t(n) << 58;
    for (size_t i = 0; i < n; ++i) {
        uint8_t b = LUT[static_cast<unsigned char>(s[i])];
        if (b >= 4) return false;
        v |= (uint64_t(b) << (2 * i));
    }
    out = v;
    return true;
}

static inline bool pack_dna_inline(const std::string& s, uint64_t& out) {
    if (s.size() > 28) return false;
    uint64_t v = uint64_t(s.size()) << 58;
    for (size_t i = 0; i < s.size(); ++i) {
        uint64_t b = 4;
        switch (s[i]) {
            case 'A': case 'a': b = 0; break;
            case 'C': case 'c': b = 1; break;
            case 'G': case 'g': b = 2; break;
            case 'T': case 't': case 'U': case 'u': b = 3; break;
            default: return false;
        }
        v |= (b << (2 * i));
    }
    out = v;
    return true;
}

static inline std::string unpack_dna_inline(uint64_t pk) {
    static constexpr char T[4] = {'A', 'C', 'G', 'T'};
    size_t L = static_cast<size_t>((pk >> 58) & 31ULL);
    std::string out(L, 'A');
    for (size_t i = 0; i < L; ++i) out[i] = T[(pk >> (2 * i)) & 3ULL];
    return out;
}

static inline size_t packed_dna_len(uint64_t pk, const std::vector<std::string>& fallback_pool) {
    if ((pk >> 63) == 0) return static_cast<size_t>((pk >> 58) & 31ULL);
    return fallback_pool[static_cast<size_t>(pk & 0x7FFFFFFFFFFFFFFFULL)].size();
}

static inline std::string packed_dna_str(uint64_t pk, const std::vector<std::string>& fallback_pool) {
    if ((pk >> 63) == 0) return unpack_dna_inline(pk);
    return fallback_pool[static_cast<size_t>(pk & 0x7FFFFFFFFFFFFFFFULL)];
}

// Fixed-size 32-byte disk-spillable molecule record (zero heap allocations per read!)
struct PackedRec {
    uint64_t cb_pk;   // inline 2-bit DNA or fallback pool key (bit 63 == 1)
    uint64_t umi_pk;  // inline 2-bit DNA or fallback pool key (bit 63 == 1)
    uint32_t g_eq_id;
    uint32_t t_eq_id; // UINT32_MAX if none
    uint32_t label;   // low byte: 0=spliced, 1=unspliced, 2=ambiguous; high half: evidence that the read is from this genome
    float pep;
    uint32_t status() const { return label & 0xFFU; }
    uint16_t evidence() const { return static_cast<uint16_t>(label >> 16); }
    static uint32_t with(uint32_t status, uint16_t evidence) { return status | (uint32_t(evidence) << 16); }
};
static_assert(sizeof(PackedRec) == 32, "PackedRec must be exactly 32 bytes");

struct VecU32Hash {
    size_t operator()(const std::vector<uint32_t>& v) const noexcept {
        uint64_t h = 0xcbf29ce484222325ULL;
        for (uint32_t x : v) { h ^= x; h *= 0x100000001b3ULL; }
        return static_cast<size_t>(h);
    }
};

// Open-addressing map from 64-bit keys to 64-bit values. Built by one thread, then read by many.
struct U64Map {
    struct Slot { uint64_t key, val; };
    std::vector<Slot> t;
    std::vector<uint8_t> used;
    size_t n = 0, mask = 0;
    size_t size() const { return n; }
    static inline uint64_t hash(uint64_t k) { return q_mix64(k ^ 0x9e3779b97f4a7c15ULL); }
    void grow() {
        std::vector<Slot> o; std::vector<uint8_t> ou;
        o.swap(t); ou.swap(used);
        const size_t cap = o.empty() ? 64 : o.size() * 2;
        t.resize(cap); used.assign(cap, 0); mask = cap - 1; n = 0;
        for (size_t i = 0; i < o.size(); ++i) if (ou[i]) put(o[i].key, o[i].val);
    }
    void put(uint64_t k, uint64_t v) {
        if (2 * (n + 1) > t.size()) grow();
        size_t i = hash(k) & mask;
        while (used[i]) { if (t[i].key == k) { t[i].val = v; return; } i = (i + 1) & mask; }
        used[i] = 1; t[i] = {k, v}; ++n;
    }
    inline const uint64_t* find(uint64_t k) const {
        if (t.empty()) return nullptr;
        size_t i = hash(k) & mask;
        while (used[i]) { if (t[i].key == k) return &t[i].val; i = (i + 1) & mask; }
        return nullptr;
    }
};

// 64-bit keys, each with any number of 32-bit ids: ids of one key form a chain.
struct U64Lists {
    U64Map last;                                             // key -> id added last
    std::vector<uint32_t> before;                            // id -> the one added before it under the same key
    void add(uint64_t k, uint32_t id) {
        if (before.size() <= id) before.resize(size_t(id) + 1);
        const uint64_t* p = last.find(k);
        before[id] = p ? static_cast<uint32_t>(*p) : UINT32_MAX;
        last.put(k, id);
    }
    void append(uint64_t k, std::vector<uint32_t>& out) const {
        const uint64_t* p = last.find(k);
        for (uint32_t id = p ? static_cast<uint32_t>(*p) : UINT32_MAX; id != UINT32_MAX; id = before[id]) out.push_back(id);
    }
};

struct FileCloser { void operator()(FILE* f) const { std::fclose(f); } };

// Bounded-RAM Barcode-Hash Sharded Accumulator:
//   - Keeps records in RAM for small runs (<= spill_threshold, default 4M mapped reads = 128 MB -> zero disk overhead!)
//   - Automatically spills to 32 RAII barcode-hash binary shard files in $TMPDIR for 50M-2B read datasets (bounded spill memory)
class MoleculeRun {
    static_assert(std::is_trivially_copyable_v<PackedRec>);
    size_t rows;
    uint8_t first[sizeof(PackedRec)]{}, column[sizeof(PackedRec)]{};
    unsigned width = 0;
    std::vector<uint8_t> bytes;
public:
    explicit MoleculeRun(const std::vector<PackedRec>& batch) : rows(batch.size()) {
        if (!rows) return;
        std::memcpy(first, &batch.front(), sizeof(first));
        uint8_t diff[sizeof(PackedRec)]{};
        for (const auto& row : batch) {
            const auto* p = reinterpret_cast<const uint8_t*>(&row);
            for (unsigned j = 0; j < sizeof(first); ++j) diff[j] |= p[j] ^ first[j];
        }
        for (unsigned j = 0; j < sizeof(first); ++j) if (diff[j]) column[width++] = j;
        bytes.resize(rows * width);
        size_t i = 0;
        for (const auto& row : batch) {
            const auto* p = reinterpret_cast<const uint8_t*>(&row);
            for (unsigned j = 0; j < width; ++j) bytes[i++] = p[column[j]];
        }
    }
    size_t size() const { return rows; }
    void append(std::vector<PackedRec>& dst) const {
        const size_t start = dst.size();
        dst.resize(start + rows);
        size_t i = 0;
        for (size_t r = start; r < dst.size(); ++r) {
            auto* p = reinterpret_cast<uint8_t*>(&dst[r]);
            std::memcpy(p, first, sizeof(first));
            for (unsigned j = 0; j < width; ++j) p[column[j]] = bytes[i++];
        }
    }
};


struct MolAccumulator {
    static constexpr uint32_t N_SHARDS = 128;

    std::vector<std::string> cb_fallback_pool;
    std::unordered_map<std::string, uint64_t> cb_fallback_map;
    std::vector<std::string> umi_fallback_pool;
    std::unordered_map<std::string, uint64_t> umi_fallback_map;

    // Compact global barcode counts (~24 B per distinct CB) + 64-byte exact UMI base composition for Rényi-2 M_eff
    std::unordered_map<uint64_t, uint64_t> cb_counts;
    std::unordered_map<uint64_t, uint64_t> cb_counts_sh[N_SHARDS];
    void merge_shard_cb_counts() {
        for (uint32_t sh = 0; sh < N_SHARDS; ++sh) {
            if (cb_counts_sh[sh].empty()) continue;
            for (const auto& [pk, cnt] : cb_counts_sh[sh]) cb_counts[pk] += cnt;
            cb_counts_sh[sh].clear();
        }
    }
    uint64_t umi_base_cnt[4] = {0, 0, 0, 0};
    uint64_t umi_len_sum = 0;
    uint64_t umi_n_obs = 0;
    size_t min_umi_len = SIZE_MAX;
    size_t max_umi_len = 0;

    struct GeneEqKey {
        std::vector<uint32_t> genes;
        std::vector<uint8_t> masks;
        std::vector<uint8_t> weights;
        uint8_t genic_q8 = 255;
        bool operator==(const GeneEqKey& o) const {
            return genic_q8 == o.genic_q8 && genes == o.genes && masks == o.masks && weights == o.weights;
        }
    };
    struct GeneEqKeyHash {
        size_t operator()(const GeneEqKey& k) const noexcept {
            uint64_t h = 0xcbf29ce484222325ULL;
            for (uint32_t x : k.genes) { h ^= x; h *= 0x100000001b3ULL; }
            h ^= 0x9e3779b97f4a7c15ULL;
            for (uint8_t x : k.masks) { h ^= x; h *= 0x100000001b3ULL; }
            for (uint8_t x : k.weights) { h ^= x; h *= 0x100000001b3ULL; }
            h ^= k.genic_q8; h *= 0x100000001b3ULL;
            return static_cast<size_t>(h);
        }
    };
    struct GeneEqMeta {
        std::vector<uint8_t> masks;   // empty when single-gene (use rec.status())
        std::vector<uint8_t> weights; // empty when single-gene or all-255
        uint8_t genic_q8 = 255;       // continuous posterior genic mass round(255 * z_gen / (z_gen + z_inter))
    };
    std::vector<std::vector<uint32_t>> gene_eq_pool;
    std::vector<GeneEqMeta> gene_eq_meta;
    // gene_eq_meta stores per-gene splice masks & alignment likelihood weights (parallel to gene_eq_pool)
    std::unordered_map<GeneEqKey, uint32_t, GeneEqKeyHash> gene_eq_map;
    std::vector<uint32_t> single_gene_eq_id;

    std::vector<std::vector<uint32_t>> tx_eq_pool;
    std::unordered_map<std::vector<uint32_t>, uint32_t, VecU32Hash> tx_eq_map;
    std::vector<uint32_t> single_tx_eq_id;

    std::vector<PackedRec> shard_bufs[N_SHARDS];
    std::string shard_paths[N_SHARDS];
    FILE* shard_fps[N_SHARDS] = {nullptr};
    uint64_t shard_disk_recs[N_SHARDS] = {0};
    bool spilled = false;
    uint64_t total_recs = 0;
    uint64_t spill_threshold = 4000000ULL; // 4M records (~128 MB); overridable via VERNIER_SPILL_RECORDS
    std::string spill_prefix;
    bool with_side = false;                                 // a sidecar is wanted: every record has its word, at the same place
    SideColumn<uint64_t> side[N_SHARDS];

    MolAccumulator() {
        if (const char* env = std::getenv("VERNIER_SPILL_RECORDS")) {
            long long v = std::atoll(env);
            if (v > 0) spill_threshold = static_cast<uint64_t>(v);
        }
        const char* tmpd = std::getenv("VERNIER_TMPDIR");
        if (!tmpd || !tmpd[0]) tmpd = std::getenv("TMPDIR");
        if (!tmpd || !tmpd[0]) tmpd = "/tmp";
        spill_prefix = std::string(tmpd) + "/vernier_qspill_" + std::to_string(getpid()) + "_" +
                       std::to_string(reinterpret_cast<uintptr_t>(this));
    }

    ~MolAccumulator() { cleanup_spill(); }
    MolAccumulator(const MolAccumulator&) = delete;
    MolAccumulator& operator=(const MolAccumulator&) = delete;

    void cleanup_spill() {
        for (uint32_t sh = 0; sh < N_SHARDS; ++sh) {
            if (shard_fps[sh]) { std::fclose(shard_fps[sh]); shard_fps[sh] = nullptr; }
            if (!shard_paths[sh].empty()) { std::remove(shard_paths[sh].c_str()); shard_paths[sh].clear(); }
        }
    }

    uint64_t encode_cb(const std::string& s) {
        uint64_t pk = 0;
        if (pack_dna_inline(s, pk)) return pk;
        auto [it, ins] = cb_fallback_map.emplace(s, (1ULL << 63) | static_cast<uint64_t>(cb_fallback_pool.size()));
        if (ins) cb_fallback_pool.push_back(s);
        return it->second;
    }

    uint64_t encode_umi(const std::string& s) {
        uint64_t pk = 0;
        if (pack_dna_inline(s, pk)) return pk;
        auto [it, ins] = umi_fallback_map.emplace(s, (1ULL << 63) | static_cast<uint64_t>(umi_fallback_pool.size()));
        if (ins) umi_fallback_pool.push_back(s);
        return it->second;
    }

    uint32_t intern_gene_eq_raw(
        const uint32_t* g_ptr, uint32_t g_len, uint8_t status,
        const uint8_t* gm_ptr, const uint8_t* gw_ptr, uint8_t genic_q8 = 255
    ) {
        if (__builtin_expect(g_len == 1 && genic_q8 == 255, 1)) {
            uint32_t g = g_ptr[0];
            if (__builtin_expect(g >= single_gene_eq_id.size(), 0)) single_gene_eq_id.resize(g + 1024, UINT32_MAX);
            uint32_t& id = single_gene_eq_id[g];
            if (__builtin_expect(id == UINT32_MAX, 0)) {
                id = static_cast<uint32_t>(gene_eq_pool.size());
                gene_eq_pool.push_back({g});
                gene_eq_meta.push_back({});
            }
            return id;
        }
        GeneEqKey key;
        key.genes.assign(g_ptr, g_ptr + g_len);
        key.genic_q8 = genic_q8;
        if (g_len > 1 || genic_q8 < 255) {
            if (gm_ptr) key.masks.assign(gm_ptr, gm_ptr + g_len);
            else key.masks.assign(g_len, static_cast<uint8_t>(1u << std::min<uint8_t>(2, status)));
        }
        if (g_len > 1) {
            bool all_255 = true;
            if (gw_ptr) {
                for (uint32_t i = 0; i < g_len; ++i) if (gw_ptr[i] != 255) { all_255 = false; break; }
                if (!all_255) key.weights.assign(gw_ptr, gw_ptr + g_len);
            }
        }
        auto [it, ins] = gene_eq_map.emplace(std::move(key), static_cast<uint32_t>(gene_eq_pool.size()));
        if (ins) {
            gene_eq_pool.push_back(it->first.genes);
            gene_eq_meta.push_back({it->first.masks, it->first.weights, it->first.genic_q8});
        }
        return it->second;
    }

    uint32_t intern_tx_eq_raw(const uint32_t* t_ptr, uint32_t t_len) {
        if (t_len == 0) return UINT32_MAX;
        if (t_len == 1) {
            uint32_t t = t_ptr[0];
            if (t >= single_tx_eq_id.size()) single_tx_eq_id.resize(t + 4096, UINT32_MAX);
            uint32_t& id = single_tx_eq_id[t];
            if (id == UINT32_MAX) { id = static_cast<uint32_t>(tx_eq_pool.size()); tx_eq_pool.push_back({t}); }
            return id;
        }
        std::vector<uint32_t> tv(t_ptr, t_ptr + t_len);
        auto [it, ins] = tx_eq_map.emplace(std::move(tv), static_cast<uint32_t>(tx_eq_pool.size()));
        if (ins) tx_eq_pool.push_back(it->first);
        return it->second;
    }

    uint32_t intern_gene_eq(
        const std::vector<uint32_t>& v,
        uint8_t status,
        const std::vector<uint8_t>* masks = nullptr,
        const std::vector<uint8_t>* weights = nullptr,
        uint8_t genic_q8 = 255
    ) {
        if (v.size() == 1 && genic_q8 == 255) {
            uint32_t g = v[0];
            if (g >= single_gene_eq_id.size()) single_gene_eq_id.resize(g + 1024, UINT32_MAX);
            uint32_t& id = single_gene_eq_id[g];
            if (id == UINT32_MAX) {
                id = static_cast<uint32_t>(gene_eq_pool.size());
                gene_eq_pool.push_back(v);
                gene_eq_meta.push_back({});
            }
            return id;
        }
        GeneEqKey key;
        key.genes = v;
        key.genic_q8 = genic_q8;
        if (v.size() > 1 || genic_q8 < 255) {
            if (masks && masks->size() == v.size()) key.masks = *masks;
            else key.masks.assign(v.size(), static_cast<uint8_t>(1u << std::min<uint8_t>(2, status)));
        }
        if (v.size() > 1) {
            bool all_255 = true;
            if (weights && weights->size() == v.size()) {
                for (uint8_t w : *weights) if (w != 255) { all_255 = false; break; }
                if (!all_255) key.weights = *weights;
            }
        }
        auto [it, ins] = gene_eq_map.emplace(std::move(key), static_cast<uint32_t>(gene_eq_pool.size()));
        if (ins) {
            gene_eq_pool.push_back(it->first.genes);
            gene_eq_meta.push_back({it->first.masks, it->first.weights, it->first.genic_q8});
        }
        return it->second;
    }

    uint32_t intern_tx_eq(const std::vector<uint32_t>& v) {
        if (v.empty()) return UINT32_MAX;
        if (v.size() == 1) {
            uint32_t t = v[0];
            if (t >= single_tx_eq_id.size()) single_tx_eq_id.resize(t + 4096, UINT32_MAX);
            uint32_t& id = single_tx_eq_id[t];
            if (id == UINT32_MAX) { id = static_cast<uint32_t>(tx_eq_pool.size()); tx_eq_pool.push_back(v); }
            return id;
        }
        auto [it, ins] = tx_eq_map.emplace(v, static_cast<uint32_t>(tx_eq_pool.size()));
        if (ins) tx_eq_pool.push_back(v);
        return it->second;
    }

    static inline uint32_t shard_for_inline(uint64_t cb_pk) {
        return static_cast<uint32_t>(q_mix64(cb_pk)) & (N_SHARDS - 1);
    }

    std::string decode_cb(uint64_t cb_pk) const {
        if ((cb_pk >> 63) == 0) return unpack_dna_inline(cb_pk);
        return cb_fallback_pool[static_cast<size_t>(cb_pk & 0x7FFFFFFFFFFFFFFFULL)];
    }
    std::string decode_umi(uint64_t umi_pk) const {
        if ((umi_pk >> 63) == 0) return unpack_dna_inline(umi_pk);
        return umi_fallback_pool[static_cast<size_t>(umi_pk & 0x7FFFFFFFFFFFFFFFULL)];
    }
    inline uint32_t shard_for(uint64_t cb_pk) const {
        uint64_t h = ((cb_pk >> 63) == 0) ? q_mix64(cb_pk) : q_fnv1a(cb_fallback_pool[static_cast<size_t>(cb_pk & 0x7FFFFFFFFFFFFFFFULL)]);
        return static_cast<uint32_t>(h) & (N_SHARDS - 1);
    }

    void flush_shard_to_disk(uint32_t sh) {
        if (with_side) side[sh].flush(spill_prefix + "_w" + std::to_string(sh) + ".bin");
        if (!shard_fps[sh]) {
            shard_paths[sh] = spill_prefix + "_s" + std::to_string(sh) + ".bin";
            shard_fps[sh] = std::fopen(shard_paths[sh].c_str(), "wb");
            if (!shard_fps[sh]) throw std::runtime_error("Cannot open quantification spill shard: " + shard_paths[sh]);
        }
        if (!shard_bufs[sh].empty()) {
            size_t n = shard_bufs[sh].size();
            if (std::fwrite(shard_bufs[sh].data(), sizeof(PackedRec), n, shard_fps[sh]) != n)
                throw std::runtime_error("Disk write error on quantification spill shard (check TMPDIR space)");
            shard_disk_recs[sh] += n;
            shard_bufs[sh].clear();
        }
    }

    void trigger_spill() {
        if (spilled) return;
        spilled = true;
        for (uint32_t sh = 0; sh < N_SHARDS; ++sh) {
            flush_shard_to_disk(sh);
            shard_bufs[sh].shrink_to_fit();
            shard_bufs[sh].reserve(4096);
            side[sh].release();
        }
    }

    void finalize_writes() {
        if (!spilled) return;
        for (uint32_t sh = 0; sh < N_SHARDS; ++sh) {
            flush_shard_to_disk(sh);
            if (shard_fps[sh]) {
                if (std::fclose(shard_fps[sh]) != 0) throw std::runtime_error("Failed closing quantification spill shard");
                shard_fps[sh] = nullptr;
            }
            shard_bufs[sh].clear();
            shard_bufs[sh].shrink_to_fit();
        }
    }

    void add(const std::string& cb, const std::string& umi,
             const std::vector<uint32_t>& genes, const std::vector<uint32_t>& txs,
             uint8_t status, float pep,
             const std::vector<uint8_t>* gene_masks = nullptr,
             const std::vector<uint8_t>* gene_weights = nullptr,
             uint16_t evidence = SourceTest::Evidence{}.bits(),
             uint8_t genic_q8 = 255,
             uint64_t side_word = SideWord::NONE) {
        if (genes.empty() || genic_q8 == 0) return;
        uint64_t cb_pk = encode_cb(cb);
        uint64_t umi_pk = encode_umi(umi);
        uint32_t gid = intern_gene_eq(genes, status, gene_masks, gene_weights, genic_q8);
        uint32_t tid = intern_tx_eq(txs);
        cb_counts[cb_pk]++;
        if (!umi.empty()) {
            umi_n_obs++;
            umi_len_sum += umi.size();
            if (umi.size() < min_umi_len) min_umi_len = umi.size();
            if (umi.size() > max_umi_len) max_umi_len = umi.size();
            for (char c : umi) {
                switch (c) {
                    case 'A': case 'a': umi_base_cnt[0]++; break;
                    case 'C': case 'c': umi_base_cnt[1]++; break;
                    case 'G': case 'g': umi_base_cnt[2]++; break;
                    case 'T': case 't': case 'U': case 'u': umi_base_cnt[3]++; break;
                    default: break;
                }
            }
        }
        uint32_t sh = shard_for(cb_pk);
        shard_bufs[sh].push_back({cb_pk, umi_pk, gid, tid, PackedRec::with(status, evidence), pep});
        if (with_side) side[sh].push(side_word);
        total_recs++;
        if (!spilled && total_recs >= spill_threshold) trigger_spill();
        else if (spilled && shard_bufs[sh].size() >= 8192) flush_shard_to_disk(sh);
    }

    // Run f(shard, records, n) over all raw records, several shards at a time, in pieces of a few MB.
    template <class F, class End>
    void for_each_raw_shard(int nt, F&& f, End&& on_end) const {
        (void)nt;
        std::exception_ptr err = nullptr;
        #pragma omp parallel num_threads(std::max(1, std::min<int>(nt, N_SHARDS)))
        {
            std::vector<PackedRec> buf;
            #pragma omp for schedule(dynamic, 1)
            for (uint32_t sh = 0; sh < N_SHARDS; ++sh) {
                try {
                    if (!spilled) {
                        f(sh, shard_bufs[sh].data(), shard_bufs[sh].size());
                        on_end(sh);
                        continue;
                    }
                    if (shard_paths[sh].empty() || shard_disk_recs[sh] == 0) {
                        on_end(sh);
                        continue;
                    }
                    const std::unique_ptr<FILE, FileCloser> file(std::fopen(shard_paths[sh].c_str(), "rb"));
                    if (!file) throw std::runtime_error("Cannot open VERNIER raw spill shard for read: " + shard_paths[sh]);
                    if (buf.empty()) buf.resize(65536);
                    uint64_t left = shard_disk_recs[sh];
                    while (left > 0) {
                        const size_t n = std::fread(buf.data(), sizeof(PackedRec), static_cast<size_t>(std::min<uint64_t>(left, buf.size())), file.get());
                        if (n == 0) throw std::runtime_error("Truncated quantification spill shard read");
                        f(sh, buf.data(), n);
                        left -= n;
                    }
                    on_end(sh);
                } catch (...) {
                    #pragma omp critical(vernier_shard_err)
                    { if (!err) err = std::current_exception(); }
                }
            }
        }
        if (err) std::rethrow_exception(err);
    }
    template <class F>
    void for_each_raw_shard(int nt, F&& f) const {
        for_each_raw_shard(nt, std::forward<F>(f), [](uint32_t) {});
    }
    // Load all records of raw shard `sh` into `out` (zero-copy move if in-memory, fread if spilled)
    void read_raw_shard(uint32_t sh, std::vector<PackedRec>& out) const {
        if (!spilled) {
            out = shard_bufs[sh];
            return;
        }
        out.clear();
        if (shard_paths[sh].empty()) return;
        if (shard_disk_recs[sh] == 0) return;
        FILE* f = std::fopen(shard_paths[sh].c_str(), "rb");
        if (!f) throw std::runtime_error("Cannot open VERNIER raw spill shard for read: " + shard_paths[sh]);
        std::fseek(f, 0, SEEK_END);
        long sz = std::ftell(f);
        std::fseek(f, 0, SEEK_SET);
        size_t n = (sz > 0) ? (static_cast<size_t>(sz) / sizeof(PackedRec)) : 0;
        out.resize(n);
        if (n && std::fread(out.data(), sizeof(PackedRec), n, f) != n) {
            std::fclose(f);
            throw std::runtime_error("Truncated quantification spill shard read");
        }
        std::fclose(f);
    }
};

struct CSRMatrix {
    uint32_t n_rows = 0;
    uint32_t n_cols = 0;
    std::vector<int64_t> indptr;
    std::vector<int32_t> indices;
    std::vector<float> data;
    void clear_and_free() {
        std::vector<int64_t>().swap(indptr);
        std::vector<int32_t>().swap(indices);
        std::vector<float>().swap(data);
        n_rows = n_cols = 0;
    }
};

struct QuantResult {
    std::vector<std::string> obs_names;
    std::vector<int64_t> obs_reads;
    std::vector<float> obs_umis;
    std::vector<int64_t> obs_genes;
    std::vector<float> obs_pep;
    std::vector<float> obs_p_cell;
    std::vector<uint8_t> obs_is_cell;

    CSRMatrix X_tot, X_spl, X_uns, X_amb, X_iso, X_internal;
    double quant_sec = 0.0;
    double umi_m_eff = 0.0;
    uint64_t unlike[3] = {0, 0, 0};                          // reads left out as another genome's, by splice status
    uint64_t unlike_reads() const { return unlike[0] + unlike[1] + unlike[2]; }
    uint64_t unlike_cells = 0;
    int64_t n_cells_called = 0;
    int64_t n_bc_merged = 0;
    int64_t n_oligo_barcodes_filtered = 0;                    // barcodes that were windows of a primer or adapter
    int64_t n_short_barcodes_merged = 0;                      // barcodes one base short, joined to their cell
    int64_t n_oversaturated_entries = 0;
    bool used_disk_spill = false;
    std::string merged_linked_spec;
};

struct EqItem {
    std::vector<uint32_t> genes;
    double count;
    std::vector<float> weights; // optional per-gene likelihood weights (empty => all 1.0)
};

// Monotone SQUAREM Pure Per-Cell EM Solver with optional alignment likelihood weights
static inline void solve_cell_em_squarem(
    const std::vector<EqItem>& items_in,
    std::vector<std::pair<uint32_t, double>>& out_counts,
    std::unordered_map<uint32_t, double>& out_theta,
    double tol = 1e-3,
    int max_iter = 200,
    const std::vector<uint64_t>* lib_uniq_cells = nullptr,
    const std::vector<uint32_t>* gene_form = nullptr,
    const std::vector<double>* usual_prior = nullptr,
    std::vector<uint8_t>* ident_same_locus_out = nullptr
) {
    out_counts.clear();
    out_theta.clear();
    if (items_in.empty()) return;

    bool all_unique = true;
    for (const auto& it : items_in) {
        if (it.genes.size() > 1) { all_unique = false; break; }
    }
    if (all_unique) {
        double tot = 0.0;
        for (const auto& it : items_in) tot += it.count;
        out_counts.reserve(items_in.size());
        for (const auto& it : items_in) {
            out_counts.push_back({it.genes[0], it.count});
            out_theta[it.genes[0]] = (tot > 0.0) ? (it.count / tot) : 0.0;
        }
        return;
    }

    std::vector<uint32_t> genes_set;
    genes_set.reserve(items_in.size() * 2);
    for (const auto& it : items_in) for (uint32_t g : it.genes) genes_set.push_back(g);
    std::sort(genes_set.begin(), genes_set.end());
    genes_set.erase(std::unique(genes_set.begin(), genes_set.end()), genes_set.end());
    const size_t G = genes_set.size();
    std::unordered_map<uint32_t, uint32_t> g2i;
    g2i.reserve(G * 2);
    for (size_t i = 0; i < G; ++i) g2i[genes_set[i]] = static_cast<uint32_t>(i);

    struct LocalEq { std::vector<uint32_t> idxs; std::vector<double> w; double c; };
    std::vector<LocalEq> items;
    items.reserve(items_in.size());
    double tot = 0.0;
    for (const auto& it : items_in) {
        std::vector<uint32_t> idxs; idxs.reserve(it.genes.size());
        for (uint32_t g : it.genes) idxs.push_back(g2i[g]);
        std::vector<double> wv;
        if (!it.weights.empty() && it.weights.size() == it.genes.size()) {
            wv.resize(it.weights.size());
            for (size_t j = 0; j < it.weights.size(); ++j) wv[j] = double(it.weights[j]);
        }
        items.push_back({std::move(idxs), std::move(wv), it.count});
        tot += it.count;
    }
    if (tot <= 0.0) return;

    std::vector<double> theta(G, 1.0 / double(G));
    // Zero-leakage unidentifiable-tie symmetry breaking:
    // Any equivalence component with cell-intrinsic unique evidence keeps uniform initialization (so pure EM
    // converges to exact 0.000% leakage onto unexpressed paralogs regardless of library prevalence).
    // Only unidentifiable pure-tie components (0 unique reads in this cell for any member) spanning distinct
    // genomic loci initialize proportionally to local whole-library unique-cell prevalence `1 + lib_uniq_cells[g]`.
    {
        std::vector<uint32_t> comp(G);
        for (size_t i = 0; i < G; ++i) comp[i] = static_cast<uint32_t>(i);
        auto find_c = [&](uint32_t x) {
            while (comp[x] != x) { comp[x] = comp[comp[x]]; x = comp[x]; }
            return x;
        };
        std::vector<uint8_t> has_uniq(G, 0);
        for (const auto& [idxs, wv, c] : items) {
            if (c <= 0.0 || idxs.empty()) continue;
            if (idxs.size() == 1) { has_uniq[idxs[0]] = 1; continue; }
            const uint32_t r0 = find_c(idxs[0]);
            for (size_t j = 1; j < idxs.size(); ++j) comp[find_c(idxs[j])] = r0;
        }
        std::vector<uint8_t> comp_has_uniq(G, 0), comp_multi_locus(G, 0);
        std::vector<uint32_t> comp_locus(G, UINT32_MAX);
        for (size_t i = 0; i < G; ++i) {
            const uint32_t r = find_c(static_cast<uint32_t>(i));
            if (has_uniq[i]) comp_has_uniq[r] = 1;
            if (gene_form && genes_set[i] < gene_form->size()) {
                const uint32_t loc = (*gene_form)[genes_set[i]] >> 1;
                if (comp_locus[r] == UINT32_MAX) comp_locus[r] = loc;
                else if (comp_locus[r] != loc) comp_multi_locus[r] = 1;
            } else {
                comp_multi_locus[r] = 1;
            }
        }
        // Flag codes in ident_same_locus_out (per item):
        //   1 = identifiable same-locus (strip unnormalized PositionModel weights -> uniform 1.0)
        //   2 = unidentifiable (0 unique reads in component -> apply library-learned usual[g] prior alongside mk.weights!)
        if (ident_same_locus_out) ident_same_locus_out->assign(items.size(), 0);
        for (size_t idx_it = 0; idx_it < items.size(); ++idx_it) {
            auto& [idxs, wv, c] = items[idx_it];
            if (idxs.size() <= 1) continue;
            const uint32_t r = find_c(idxs[0]);
            if (comp_has_uniq[r]) {
                if (gene_form != nullptr && !wv.empty()) {
                    bool same_loc = true;
                    uint32_t l0 = UINT32_MAX;
                    for (uint32_t k : idxs) {
                        const uint32_t g = genes_set[k];
                        if (g >= gene_form->size()) { same_loc = false; break; }
                        const uint32_t loc = (*gene_form)[g] >> 1;
                        if (l0 == UINT32_MAX) l0 = loc;
                        else if (loc != l0) { same_loc = false; break; }
                    }
                    if (same_loc) {
                        wv.clear();
                        if (ident_same_locus_out) (*ident_same_locus_out)[idx_it] = 1;
                    }
                }
            }
        }
        if ((lib_uniq_cells != nullptr && !lib_uniq_cells->empty()) || (usual_prior != nullptr && !usual_prior->empty())) {
            std::vector<double> comp_reads(G, 0.0), raw_w(G, 1.0), comp_wsum(G, 0.0);
            for (const auto& [idxs, wv, c] : items) {
                if (c <= 0.0 || idxs.empty()) continue;
                comp_reads[find_c(idxs[0])] += c;
            }
            for (size_t i = 0; i < G; ++i) {
                const uint32_t r = find_c(static_cast<uint32_t>(i));
                const uint32_t g = genes_set[i];
                if (!comp_has_uniq[r]) {
                    double w0 = 1.0;
                    if (comp_multi_locus[r] && lib_uniq_cells && g < lib_uniq_cells->size()) {
                        w0 *= (1.0 + double((*lib_uniq_cells)[g]));
                    }
                    if (usual_prior && g < usual_prior->size()) {
                        w0 *= std::max(1e-6, (*usual_prior)[g]);
                    }
                    raw_w[i] = w0;
                }
                comp_wsum[r] += raw_w[i];
            }
            double th_sum = 0.0;
            for (size_t i = 0; i < G; ++i) {
                const uint32_t r = find_c(static_cast<uint32_t>(i));
                theta[i] = (comp_wsum[r] > 0.0 && comp_reads[r] > 0.0)
                    ? (comp_reads[r] * (raw_w[i] / comp_wsum[r]))
                    : raw_w[i];
                th_sum += theta[i];
            }
            if (th_sum > 0.0) for (double& v : theta) v /= th_sum;
        }
    }
    const double inv_denom = 1.0 / tot;

    auto loglik = [&](const std::vector<double>& th) -> double {
        double ll = 0.0;
        for (const auto& [idxs, wv, c] : items) {
            double s = 0.0;
            if (wv.empty()) { for (uint32_t k : idxs) s += th[k]; }
            else { for (size_t j = 0; j < idxs.size(); ++j) s += wv[j] * th[idxs[j]]; }
            ll += c * std::log(std::max(1e-300, s));
        }
        return ll;
    };

    auto em_step = [&](const std::vector<double>& th, std::vector<double>& dst) {
        dst.assign(G, 0.0);
        for (const auto& [idxs, wv, c] : items) {
            if (idxs.size() == 1) { dst[idxs[0]] += c; continue; }
            double s = 0.0;
            if (wv.empty()) {
                for (uint32_t k : idxs) s += th[k];
                if (s > 1e-300) {
                    double inv = c / s;
                    for (uint32_t k : idxs) dst[k] += th[k] * inv;
                } else {
                    double w = c / double(idxs.size());
                    for (uint32_t k : idxs) dst[k] += w;
                }
            } else {
                for (size_t j = 0; j < idxs.size(); ++j) s += wv[j] * th[idxs[j]];
                if (s > 1e-300) {
                    double inv = c / s;
                    for (size_t j = 0; j < idxs.size(); ++j) dst[idxs[j]] += (wv[j] * th[idxs[j]]) * inv;
                } else {
                    double ws = 0.0;
                    for (double x : wv) ws += x;
                    double inv = (ws > 1e-300) ? (c / ws) : (c / double(idxs.size()));
                    for (size_t j = 0; j < idxs.size(); ++j) dst[idxs[j]] += (ws > 1e-300 ? wv[j] : 1.0) * inv;
                }
            }
        }
        for (size_t i = 0; i < G; ++i) dst[i] *= inv_denom;
    };

    auto max_diff_mol = [&](const std::vector<double>& a, const std::vector<double>& b) -> double {
        double m = 0.0;
        for (size_t i = 0; i < G; ++i) m = std::max(m, std::abs(a[i] - b[i]) * tot);
        return m;
    };

    std::vector<double> t1(G), t2(G), tq(G), tq_em(G);
    for (int it = 0; it < max_iter; ++it) {
        em_step(theta, t1);
        if (max_diff_mol(t1, theta) < tol) { theta = t1; break; }
        em_step(t1, t2);
        if (max_diff_mol(t2, t1) < tol) { theta = t2; break; }
        double r2 = 0.0, v2 = 0.0;
        for (size_t i = 0; i < G; ++i) {
            double r = t1[i] - theta[i];
            double v = (t2[i] - t1[i]) - r;
            r2 += r * r; v2 += v * v;
        }
        const std::vector<double>* next_p = &t2;
        if (v2 > 1e-30) {
            double alpha = -std::sqrt(r2 / v2);
            if (alpha < -1.0) {
                alpha = std::max(alpha, -50.0);
                double sum_q = 0.0;
                for (size_t i = 0; i < G; ++i) {
                    double r = t1[i] - theta[i];
                    double v = (t2[i] - t1[i]) - r;
                    double q = std::max(0.0, theta[i] - 2.0 * alpha * r + alpha * alpha * v);
                    tq[i] = q; sum_q += q;
                }
                if (sum_q > 1e-12) {
                    double inv_q = 1.0 / sum_q;
                    for (size_t i = 0; i < G; ++i) tq[i] *= inv_q;
                    em_step(tq, tq_em);
                    if (loglik(tq_em) >= loglik(t2) - 1e-9) next_p = &tq_em;
                }
            }
        }
        if (max_diff_mol(*next_p, theta) < tol) { theta = *next_p; break; }
        theta = *next_p;
    }

    out_counts.reserve(G);
    out_theta.reserve(G * 2);
    for (size_t i = 0; i < G; ++i) {
        out_theta[genes_set[i]] = theta[i];
        double val = theta[i] * tot;
        if (val > 1e-9) out_counts.push_back({genes_set[i], val});
    }
}

// Helper: probe all 1-edit substitution neighbours of an inline 2-bit packed DNA key (3*L probes, ZERO heap alloc!)
template <typename Callback>
static inline void for_each_sub1_u64(uint64_t pk, Callback&& fn) {
    if ((pk >> 63) != 0) return;
    size_t L = static_cast<size_t>((pk >> 58) & 31ULL);
    for (size_t i = 0; i < L; ++i) {
        uint64_t sh = 2ULL * i;
        fn(pk ^ (1ULL << sh));
        fn(pk ^ (2ULL << sh));
        fn(pk ^ (3ULL << sh));
    }
}

// Helper: delete 1 base at position `pos` of an inline 2-bit packed DNA key (for variable-length long-read indel matching!)
static inline uint64_t del1_u64(uint64_t pk, size_t pos, size_t L) {
    uint64_t low_mask = (pos == 0) ? 0ULL : ((1ULL << (2ULL * pos)) - 1ULL);
    uint64_t low = pk & low_mask;
    uint64_t high = (pk & ((1ULL << 58) - 1ULL)) >> (2ULL * (pos + 1));
    return (uint64_t(L - 1) << 58) | low | (high << (2ULL * pos));
}

// Top-down acyclic cavity inversion for directional edit-1 star-collapse UMI saturation.
// Since r(c) = max(2, 2c - 1) > c strictly for all c >= 1, the survival dependency graph on the
// Hamming-1 graph is a strict DAG ordered by descending read count c:
//   s(c) = (1 - S_surv(max(2, 2c - 1)) * (k_nb / (3L)))^(3L),   S_surv(r) = sum_{k >= r} P_lam(k) * s(k)
// where P_lam is the compound-Poisson slot-count PMF computed via Panjer recursion from the empirical
// single-molecule PCR count PMF P_C, and k_nb = sum_j (1 - p_{2,j}) / p_{2,j} is the exact anisotropic
// Hamming-1 collision factor (equals 3L identically for uniform bases).
struct CavityInverter {
    bool valid = false;
    double u_peak = 0.0;
    double n_peak = 0.0;
    std::vector<double> u_tab;
    std::vector<double> n_tab;

    void fit(double m_eff, double L_umi, double k_nb, const uint64_t* pcr_hist, size_t max_c_in) {
        valid = false;
        u_tab.clear(); n_tab.clear();
        if (m_eff <= 100.0 || L_umi < 1.0) return;

        uint64_t tot_h = 0;
        size_t K_max = 0;
        for (size_t c = 1; c <= max_c_in; ++c) {
            tot_h += pcr_hist[c];
            if (pcr_hist[c] > 0) K_max = c;
        }
        if (tot_h < 20 || K_max == 0) return;

        std::vector<double> pc(K_max + 1, 0.0);
        double inv_th = 1.0 / double(tot_h);
        for (size_t c = 1; c <= K_max; ++c) pc[c] = double(pcr_hist[c]) * inv_th;

        const size_t C_max = std::min<size_t>(512, std::max<size_t>(64, K_max * 8));
        const double deg_geom = std::max(1.0, 3.0 * L_umi);
        const double aniso_scale = k_nb / deg_geom;
        std::vector<double> p_lam(C_max + 1, 0.0);
        std::vector<double> s_surv(C_max + 2, 0.0);

        auto eval_eu = [&](double lam) -> double {
            if (lam <= 0.0) return 0.0;
            // Panjer recursion for compound-Poisson PMF P_lam(c)
            p_lam[0] = std::exp(-std::min(lam, 100.0));
            double csum = p_lam[0];
            for (size_t c = 1; c <= C_max; ++c) {
                double acc = 0.0;
                size_t jlim = std::min(c, K_max);
                for (size_t j = 1; j <= jlim; ++j) {
                    if (pc[j] > 0.0) acc += double(j) * pc[j] * p_lam[c - j];
                }
                double v = (lam / double(c)) * acc;
                p_lam[c] = v;
                csum += v;
            }
            // Place truncated high-count tail above C_max (survives with probability ~1)
            s_surv[C_max + 1] = std::max(0.0, 1.0 - csum);
            for (size_t c = C_max; c >= 1; --c) {
                size_t r = std::max<size_t>(2, 2 * c - 1);
                double tail = (r <= C_max) ? s_surv[r] : s_surv[C_max + 1];
                double q_hit = std::clamp(tail * aniso_scale, 0.0, 1.0);
                double surv = std::pow(1.0 - q_hit, deg_geom);
                s_surv[c] = s_surv[c + 1] + p_lam[c] * surv;
            }
            return m_eff * s_surv[1];
        };

        // Golden-section search for the unimodal peak log(lam_peak) in [-10, 2.5]
        double lo = -10.0, hi = 2.5;
        constexpr double PHI = 0.6180339887498949;
        double x1 = hi - PHI * (hi - lo);
        double x2 = lo + PHI * (hi - lo);
        double f1 = eval_eu(std::exp(x1));
        double f2 = eval_eu(std::exp(x2));
        for (int it = 0; it < 40; ++it) {
            if (f1 < f2) {
                lo = x1; x1 = x2; f1 = f2;
                x2 = lo + PHI * (hi - lo);
                f2 = eval_eu(std::exp(x2));
            } else {
                hi = x2; x2 = x1; f2 = f1;
                x1 = hi - PHI * (hi - lo);
                f1 = eval_eu(std::exp(x1));
            }
        }
        double lam_peak = std::exp(0.5 * (lo + hi));
        u_peak = eval_eu(lam_peak);
        n_peak = lam_peak * m_eff;
        if (u_peak <= 0.0) return;

        constexpr size_t N_PTS = 256;
        u_tab.reserve(N_PTS + 1);
        n_tab.reserve(N_PTS + 1);
        u_tab.push_back(0.0);
        n_tab.push_back(0.0);
        // Geometric grid starting at <= 0.5 / m_eff (below u = 1) so the correction vanishes
        // smoothly as u -> 0 without linear-interpolation inflation on sparse 10–12 bp UMIs.
        const double lam_min = std::min(lam_peak * 0.5, 0.5 / m_eff);
        const double log_min = std::log(std::max(1e-18, lam_min));
        const double log_max = std::log(std::max(lam_min * 1.0001, lam_peak));
        for (size_t i = 0; i < N_PTS; ++i) {
            double frac = double(i) / double(N_PTS - 1);
            double lam = std::exp(log_min + frac * (log_max - log_min));
            double eu = eval_eu(lam);
            if (eu > u_tab.back()) {
                u_tab.push_back(eu);
                n_tab.push_back(lam * m_eff);
            }
        }
        if (u_tab.back() < u_peak) {
            u_tab.push_back(u_peak);
            n_tab.push_back(n_peak);
        }
        valid = (u_tab.size() >= 2);
    }

    inline double invert(double u, bool& oversat) const {
        oversat = false;
        if (!valid || u <= 0.0) return u;
        if (u >= u_tab.back()) { oversat = true; return n_tab.back(); }
        auto it = std::upper_bound(u_tab.begin(), u_tab.end(), u);
        size_t hi = static_cast<size_t>(it - u_tab.begin());
        if (hi == 0) return u;
        size_t lo = hi - 1;
        double du = u_tab[hi] - u_tab[lo];
        if (du <= 1e-18) return n_tab[lo];
        double alpha = (u - u_tab[lo]) / du;
        return n_tab[lo] + alpha * (n_tab[hi] - n_tab[lo]);
    }
};


struct WeightProduct {
    static constexpr uint64_t twice = 2 * UINT8_MAX;
    uint64_t low = 1, high = 1;
    size_t shift = 0;

    void multiply(uint8_t w) {
        low *= w;
        high *= w;
        // 2 * 255 times a bound plus the denominator must fit below 2^64.
        if (high > UINT64_MAX / (twice + 1)) {
            low >>= 8;
            high = (high + UINT8_MAX) >> 8;
            shift += 8;
        }
    }

    // Is 510 P[a] >= d P[b]? Cancel prime factors first, including those
    // of d, so that even very deep exact ties leave two empty products.
    template<class Weight>
    static bool at_least(size_t a, size_t b, unsigned d, size_t n, const Weight& weight) {
        int64_t count[twice + 1] = {};
        ++count[twice]; --count[d];
        for (size_t i = 0; i < n; ++i) {
            ++count[weight(i, a)]; --count[weight(i, b)];
        }
        std::vector<uint32_t> lhs{1}, rhs{1};
        for (uint32_t f = twice; f > 1; --f) {
            if (!count[f]) continue;
            uint32_t p = 2;
            while (p * p <= f && f % p) ++p;
            if (p * p <= f) {
                count[p] += count[f];
                count[f / p] += count[f];
                continue;
            }
            auto& digits = count[f] > 0 ? lhs : rhs;
            for (int64_t k = 0; k < std::abs(count[f]); ++k) {
                uint64_t carry = 0;
                for (auto& word : digits) {
                    carry += uint64_t(word) * f;
                    word = uint32_t(carry);
                    carry >>= 32;
                }
                if (carry) digits.push_back(uint32_t(carry));
            }
        }
        if (lhs.size() != rhs.size()) return lhs.size() > rhs.size();
        return !std::lexicographical_compare(lhs.rbegin(), lhs.rend(), rhs.rbegin(), rhs.rend());
    }

    template<class Weight>
    static std::vector<uint8_t> relative(std::vector<WeightProduct>& products, size_t n, const Weight& weight) {
        size_t scale = 0;
        for (auto& p : products) scale = std::max(scale, p.shift);
        uint64_t best_low = 0, best_high = 0;
        for (auto& p : products) {
            size_t distance = scale - p.shift;
            p.low = distance < 64 ? p.low >> distance : 0;
            p.high = distance < 64 ? 1 + ((p.high - 1) >> distance) : 1;
            best_low = std::max(best_low, p.low);
            best_high = std::max(best_high, p.high);
        }
        std::vector<uint8_t> result;
        result.reserve(products.size());
        for (size_t a = 0; a < products.size(); ++a) {
            const auto& p = products[a];
            // Q[a] = max(1, round(255 P[a] / max P)), rounding halves up.
            uint64_t lo = std::max<uint64_t>(1, (twice * p.low + best_high) / (2 * best_high));
            uint64_t hi = best_low ? std::min<uint64_t>(UINT8_MAX, (twice * p.high + best_low) / (2 * best_low)) : 255;
            while (lo < hi) {
                const uint64_t q = (lo + hi + 1) / 2;
                bool ok = true;
                for (size_t b = 0; ok && b < products.size(); ++b)
                    if (a != b && products[b].high >= best_low)
                        ok = at_least(a, b, unsigned(2 * q - 1), n, weight);
                if (ok) lo = q;
                else hi = q - 1;
            }
            result.push_back(uint8_t(lo));
        }
        if (std::all_of(result.begin(), result.end(), [](uint8_t q) { return q == 255; })) result.clear();
        return result;
    }
};

#include "vernier_incidence.hpp"

struct GenicPriorContext {
    std::vector<uint64_t> exon_len;
    uint64_t intergenic_bases = 0;
    uint64_t intergenic_reads = 0;
};

static inline QuantResult run_native_quantification(
    MolAccumulator& acc,
    uint32_t n_genes,
    uint32_t n_txs,
    bool apply_renyi2,
    const std::unordered_set<std::string>* whitelist,
    bool allow_indel_umi,
    int nt,
    bool compute_isoforms = false,
    const std::vector<uint32_t>& form = {},                  // by gene: 2 x its place (genes that share exons share it) + has an intron
    LinkedLayout* linked = nullptr,
    bool which_are_cells = true,
    const GenicPriorContext* genic_ctx = nullptr,
    SamCorrectionMaps* sam_maps = nullptr,
    SideSink* sidecar = nullptr                              // filled from the words beside the records; the matrix does not depend on it
) {
    (void)nt;
    double t0 = omp_get_wtime();
    QuantResult qr;
    CSRMatrix X_sure;
    X_sure.n_cols = which_are_cells ? static_cast<uint32_t>(cells::sure_columns(n_genes)) : 0;
    X_sure.indptr.push_back(0);
    acc.finalize_writes();
    qr.used_disk_spill = acc.spilled;
    qr.X_tot.n_cols = qr.X_spl.n_cols = qr.X_uns.n_cols = qr.X_amb.n_cols = n_genes;
    if (compute_isoforms) qr.X_iso.n_cols = n_txs;
    if (sidecar) sidecar->has_umi = acc.umi_n_obs > 0;
    if (acc.total_recs == 0) return qr;

    // 1. Inspect barcode & UMI length heterogeneity (only build indel deletion maps if variable-length exists!)
    size_t min_cb_len = SIZE_MAX, max_cb_len = 0;
    for (const auto& [pk, cnt] : acc.cb_counts) {
        (void)cnt;
        size_t l = packed_dna_len(pk, acc.cb_fallback_pool);
        if (l < min_cb_len) min_cb_len = l;
        if (l > max_cb_len) max_cb_len = l;
    }
    const bool has_varlen_cb = allow_indel_umi && (min_cb_len != max_cb_len);
    const bool has_umi = (acc.umi_n_obs > 0);
    const bool has_varlen_umi = allow_indel_umi && has_umi && (acc.min_umi_len != acc.max_umi_len);

    // Exact nucleotide-composition Rényi-2 effective UMI diversity M_eff = (1 / sum_b p_b^2)^L_umi
    double m_eff = 0.0;
    if (has_umi) {
        double tot_b = double(acc.umi_base_cnt[0] + acc.umi_base_cnt[1] + acc.umi_base_cnt[2] + acc.umi_base_cnt[3]);
        double avg_l = double(acc.umi_len_sum) / double(acc.umi_n_obs);
        if (tot_b > 0.0 && avg_l >= 1.0) {
            double p2 = 0.0;
            for (int b = 0; b < 4; ++b) {
                double pb = double(acc.umi_base_cnt[b]) / tot_b;
                p2 += pb * pb;
            }
            if (p2 > 0.0) m_eff = std::pow(1.0 / p2, std::min(avg_l, 20.0));
        }
    }
    qr.umi_m_eff = m_eff;

    // 2. Compact Global Barcode Error Correction (2-bit packed uint64_t neighbour probing -> ~24 B/parent CB!)
    std::unordered_map<uint64_t, uint64_t> cb_remap;
    U64Map partner_map; // raw cb_pk -> corrected cb_pk (only entries that changed!)
    int64_t n_bc_merged = 0;

    if (linked != nullptr && linked->parts.size() >= 2 && !acc.cb_counts.empty()) {
        // Full-library partner merge on exact whole-library barcode counts (100% read-order, thread, and shard invariant).
        const size_t P = linked->parts.size();
        // Only the first part may have wells of several lengths: what the others leave of a barcode is its.
        std::vector<size_t> part_lens(P, 0);
        size_t others = 0;
        bool listed = true;
        for (size_t x = 0; x < P; ++x) {
            if (linked->parts[x].wells.empty()) { listed = false; break; }
            part_lens[x] = linked->parts[x].wells[0].seq.size();
            if (x) others += part_lens[x];
        }
        if (listed) {
            struct DecEntry { uint64_t pk; std::vector<int> wt; double cnt; };
            std::vector<DecEntry> dec;
            dec.reserve(acc.cb_counts.size());
            std::vector<int> wt(P);
            for (const auto& [pk, cnt] : acc.cb_counts) {
                const std::string s = packed_dna_str(pk, acc.cb_fallback_pool);
                if (s.size() <= others) continue;
                part_lens[0] = s.size() - others;
                size_t off = 0;
                bool ok = true;
                for (size_t x = 0; x < P; ++x) {
                    uint64_t wkey = 0;
                    if (!LinkedLayout::pack(s.data() + off, int(part_lens[x]), wkey)) { ok = false; break; }
                    auto it = linked->parts[x].exact.find(wkey);
                    if (it == linked->parts[x].exact.end()) { ok = false; break; }
                    wt[x] = it->second;
                    off += part_lens[x];
                }
                if (ok) dec.push_back({pk, wt, double(cnt)});
            }
            std::sort(dec.begin(), dec.end(), [](const DecEntry& a, const DecEntry& b) { return a.wt < b.wt; });
            std::vector<std::pair<std::vector<int>, double>> tc;
            tc.reserve(dec.size());
            for (const auto& d : dec) tc.emplace_back(d.wt, d.cnt);
            bool any_partner = linked->merge_partners_from_counts(tc);
            if (!any_partner) {
                for (const auto& pt : linked->parts)
                    for (const auto& w : pt.wells)
                        if (w.same_as >= 0) { any_partner = true; break; }
            }
            if (any_partner) {
                std::vector<std::pair<uint64_t, uint64_t>> partner_moves;
                for (const auto& d : dec) {
                    bool moved_any = false;
                    std::string canon;
                    for (size_t x = 0; x < P; ++x) {
                        int g = linked->parts[x].wells[size_t(d.wt[x])].same_as;
                        if (g >= 0 && g != d.wt[x]) moved_any = true;
                        canon += linked->parts[x].wells[size_t(g >= 0 ? g : d.wt[x])].seq;
                    }
                    if (!moved_any) continue;
                    uint64_t canon_pk = acc.encode_cb(canon);
                    if (canon_pk != d.pk) partner_moves.push_back({d.pk, canon_pk});
                }
                for (const auto& [src_pk, dst_pk] : partner_moves) {
                    auto it_s = acc.cb_counts.find(src_pk);
                    if (it_s != acc.cb_counts.end()) {
                        acc.cb_counts[dst_pk] += it_s->second;
                        acc.cb_counts.erase(it_s);
                    }
                    cb_remap[src_pk] = dst_pk;
                    partner_map.put(src_pk, dst_pk);
                }
                qr.merged_linked_spec = linked->dump();
            }
        }
    }
    if (whitelist && !whitelist->empty()) {
        std::unordered_set<uint64_t> wl_u64;
        wl_u64.reserve(whitelist->size() * 2);
        std::unordered_set<std::string> wl_str;
        for (const auto& w : *whitelist) {
            uint64_t pk = 0;
            if (pack_dna_inline(w, pk)) wl_u64.insert(pk);
            else wl_str.insert(w);
        }
        for (const auto& [pk, cnt] : acc.cb_counts) {
            (void)cnt;
            if ((pk >> 63) == 0) {
                if (wl_u64.count(pk)) continue;
                uint64_t hit = 0; unsigned matches = 0;
                size_t L = static_cast<size_t>((pk >> 58) & 31ULL);
                for (size_t i = 0; i < L && matches < 2; ++i) {
                    uint64_t sh = 2ULL * i;
                    for (uint64_t d = 1; d <= 3; ++d) {
                        uint64_t nb = pk ^ (d << sh);
                        if (wl_u64.count(nb)) { hit = nb; if (++matches > 1) break; }
                    }
                }
                if (matches == 1) { cb_remap[pk] = hit; n_bc_merged++; }
            } else {
                const std::string s = acc.cb_fallback_pool[static_cast<size_t>(pk & 0x7FFFFFFFFFFFFFFFULL)];
                if (whitelist->count(s)) continue;
                static constexpr char ACGT[4] = {'A', 'C', 'G', 'T'};
                std::string tmp = s, hit; unsigned matches = 0;
                for (size_t i = 0; i < s.size() && matches < 2; ++i) {
                    char orig = s[i];
                    for (char b : ACGT) {
                        if (b == orig) continue;
                        tmp[i] = b;
                        if (whitelist->count(tmp)) {
                            hit = tmp;
                            if (++matches > 1) break;
                        }
                    }
                    tmp[i] = orig;
                }
                if (matches == 1) { cb_remap[pk] = acc.encode_cb(hit); n_bc_merged++; }
            }
        }
    } else if (acc.cb_counts.size() >= 2) {
        // Whitelist-free shared-(gene, UMI) edit-1 deconvolution using 2-bit packed uint64_t probing!
        std::vector<std::pair<uint64_t, uint64_t>> cb_list(acc.cb_counts.begin(), acc.cb_counts.end());

        // Build compact parent set (cb_counts >= 10 reads)
        U64Map parent_u64;                                 // parent cb_pk -> read count
        std::unordered_map<std::string, uint64_t> parent_str;
        // Optional indel deletion map ONLY when variable-length barcodes exist!
        std::unordered_map<uint64_t, std::vector<uint64_t>> parent_del1;
        for (const auto& [pk, cnt] : cb_list) {
            if (cnt < 10) continue;
            if ((pk >> 63) == 0) {
                parent_u64.put(pk, cnt);
                if (has_varlen_cb) {
                    size_t L = static_cast<size_t>((pk >> 58) & 31ULL);
                    if (L > 2) {
                        for (size_t i = 0; i < L; ++i) parent_del1[del1_u64(pk, i, L)].push_back(pk);
                    }
                }
            } else {
                parent_str[acc.cb_fallback_pool[static_cast<size_t>(pk & 0x7FFFFFFFFFFFFFFFULL)]] = pk;
            }
        }

        if (parent_u64.size() > 0 || !parent_str.empty()) {
            // Find which children actually have >= 1 candidate parent (usually a small subset!)
            // and which parents actually need their (g_eq, umi) set collected for LBF scoring!
            struct Child { uint64_t pk, n; std::vector<uint64_t> cands; std::vector<std::pair<uint64_t, uint32_t>> mols; };
            std::vector<Child> children;
            {
                const int n_thr = std::max(1, nt);
                std::vector<std::vector<Child>> found(static_cast<size_t>(n_thr));
                #pragma omp parallel for num_threads(n_thr) schedule(static)
                for (size_t ci = 0; ci < cb_list.size(); ++ci) {
                    const auto [pk, n_c] = cb_list[ci];
                    std::vector<uint64_t> cands;
                    auto consider = [&, n_c = n_c](uint64_t nb) { const uint64_t* np = parent_u64.find(nb); if (np && *np > n_c) cands.push_back(nb); };
                    if ((pk >> 63) == 0) {
                        size_t L = static_cast<size_t>((pk >> 58) & 31ULL);
                        for_each_sub1_u64(pk, consider);
                        if (has_varlen_cb) {
                            // Child is 1 base shorter than parent (deletion in child)
                            auto itd = parent_del1.find(pk);
                            if (itd != parent_del1.end()) for (uint64_t ppk : itd->second) consider(ppk);
                            // Child is 1 base longer than parent (insertion in child)
                            if (L > 2) for (size_t i = 0; i < L; ++i) consider(del1_u64(pk, i, L));
                        }
                    } else {
                        const std::string& s = acc.cb_fallback_pool[static_cast<size_t>(pk & 0x7FFFFFFFFFFFFFFFULL)];
                        static constexpr char ACGT[4] = {'A', 'C', 'G', 'T'};
                        std::string tmp = s;
                        for (size_t i = 0; i < s.size(); ++i) {
                            char orig = s[i];
                            for (char b : ACGT) {
                                if (b == orig) continue;
                                tmp[i] = b;
                                uint64_t npk = 0;
                                if (pack_dna_inline(tmp, npk)) consider(npk);
                                else {
                                    auto it = parent_str.find(tmp);
                                    if (it != parent_str.end() && acc.cb_counts.at(it->second) > n_c) cands.push_back(it->second);
                                }
                            }
                            tmp[i] = orig;
                        }
                    }
                    if (!cands.empty()) {
                        std::sort(cands.begin(), cands.end());
                        cands.erase(std::unique(cands.begin(), cands.end()), cands.end());
                        found[static_cast<size_t>(omp_get_thread_num())].push_back({pk, n_c, std::move(cands), {}});
                    }
                }
                for (auto& f : found) for (auto& c : f) children.push_back(std::move(c));
            }

            // Collect exact content-hashed (gene_eq_hash, umi_hash) molecules for error-child barcodes first
            // (tiny set), then retain only matching hashes for candidate parents in one streaming pass:
            // 100% exact shared-molecule recall, 100% order- and thread-invariant, and strictly bounded RAM!
            // A barcode lives in one shard, so the shards are read side by side without sharing anything.
            std::vector<std::vector<uint64_t>> parent_mols;
            std::vector<std::unordered_map<uint32_t, uint32_t>> parent_gcnt;
            std::vector<uint64_t> parent_tot_mols;
            U64Map parent_id;                              // candidate parent cb_pk -> index into parent_mols
            uint64_t n_genes_obs = 1;
            if (has_umi && !children.empty()) {
                std::vector<uint64_t> gene_eq_hash(acc.gene_eq_pool.size(), 0);
                #pragma omp parallel for num_threads(std::max(1, nt)) schedule(static)
                for (size_t gi = 0; gi < acc.gene_eq_pool.size(); ++gi) {
                    gene_eq_hash[gi] = static_cast<uint64_t>(VecU32Hash{}(acc.gene_eq_pool[gi]));
                }
                auto mol_hash = [&](const PackedRec& rec) -> uint64_t {
                    const uint64_t u_h = ((rec.umi_pk >> 63) == 0)
                        ? q_mix64(rec.umi_pk)
                        : q_fnv1a(acc.umi_fallback_pool[static_cast<size_t>(rec.umi_pk & 0x7FFFFFFFFFFFFFFFULL)]);
                    return q_mix64(gene_eq_hash[rec.g_eq_id] ^ u_h);
                };
                U64Map child_id;                           // child cb_pk -> index into children
                for (size_t i = 0; i < children.size(); ++i) {
                    child_id.put(children[i].pk, i);
                    for (uint64_t ppk : children[i].cands) if (!parent_id.find(ppk)) parent_id.put(ppk, parent_id.size());
                }
                parent_mols.resize(parent_id.size());
                parent_gcnt.resize(parent_id.size());
                parent_tot_mols.assign(parent_id.size(), 0);
                std::vector<std::vector<std::pair<uint32_t, uint64_t>>> parent_gumis(parent_id.size());
                std::vector<std::vector<uint64_t>> parent_all_mh(parent_id.size());

                std::vector<uint8_t> gene_eq_seen(acc.gene_eq_pool.size(), 0);
                std::array<std::mutex, 64> mol_mtx;
                const bool use_partner_lock = (partner_map.size() > 0);
                acc.for_each_raw_shard(nt, [&](uint32_t, const PackedRec* p, size_t n) {
                    for (const PackedRec* e = p + n; p != e; ++p) {
                        const PackedRec& rec = *p;
                        __atomic_store_n(&gene_eq_seen[rec.g_eq_id], uint8_t(1), __ATOMIC_RELAXED);
                        const uint64_t* pto = use_partner_lock ? partner_map.find(rec.cb_pk) : nullptr;
                        const uint64_t eff_pk = pto ? *pto : rec.cb_pk;
                        if (const uint64_t* ci = child_id.find(eff_pk)) {
                            const size_t cidx = static_cast<size_t>(*ci);
                            const uint64_t mh = mol_hash(rec);
                            const uint32_t lg = acc.gene_eq_pool[rec.g_eq_id].empty() ? 0U : acc.gene_eq_pool[rec.g_eq_id][0];
                            if (use_partner_lock) {
                                std::lock_guard<std::mutex> lk(mol_mtx[cidx & 63]);
                                children[cidx].mols.push_back({mh, lg});
                            } else {
                                children[cidx].mols.push_back({mh, lg});
                            }
                        }
                    }
                });
                // Gene sets, not gene sets per splice label: the labels must not move the primary counts.
                std::vector<uint32_t> seen_ids;
                for (size_t gi = 0; gi < gene_eq_seen.size(); ++gi) if (gene_eq_seen[gi]) seen_ids.push_back(static_cast<uint32_t>(gi));
                std::sort(seen_ids.begin(), seen_ids.end(), [&](uint32_t a, uint32_t b) { return acc.gene_eq_pool[a] < acc.gene_eq_pool[b]; });
                const uint64_t n_seen = static_cast<uint64_t>(std::unique(seen_ids.begin(), seen_ids.end(), [&](uint32_t a, uint32_t b) { return acc.gene_eq_pool[a] == acc.gene_eq_pool[b]; }) - seen_ids.begin());
                n_genes_obs = std::max<uint64_t>(100ULL, std::min<uint64_t>(200000ULL, n_seen));
                U64Map child_mol_set;
                U64Map child_gene_set;
                for (auto& ch : children) {
                    std::sort(ch.mols.begin(), ch.mols.end());
                    ch.mols.erase(std::unique(ch.mols.begin(), ch.mols.end()), ch.mols.end());
                    for (const auto& [mh, lg] : ch.mols) {
                        child_mol_set.put(mh, 1);
                        child_gene_set.put(uint64_t(lg), 1);
                    }
                }

                if (child_mol_set.size() > 0) {
                    auto finalize_parent = [&](size_t i) {
                        auto& mv = parent_mols[i];
                        std::sort(mv.begin(), mv.end());
                        mv.erase(std::unique(mv.begin(), mv.end()), mv.end());
                        mv.shrink_to_fit();
                        auto& gu = parent_gumis[i];
                        std::sort(gu.begin(), gu.end());
                        gu.erase(std::unique(gu.begin(), gu.end()), gu.end());
                        auto& gc = parent_gcnt[i];
                        for (size_t j = 0; j < gu.size(); ) {
                            size_t k = j + 1;
                            while (k < gu.size() && gu[k].first == gu[j].first) ++k;
                            gc[gu[j].first] = static_cast<uint32_t>(k - j);
                            j = k;
                        }
                        std::vector<std::pair<uint32_t, uint64_t>>().swap(gu);
                        auto& am = parent_all_mh[i];
                        std::sort(am.begin(), am.end());
                        parent_tot_mols[i] = static_cast<uint64_t>(std::unique(am.begin(), am.end()) - am.begin());
                        std::vector<uint64_t>().swap(am);
                    };

                    std::array<std::vector<size_t>, MolAccumulator::N_SHARDS> parents_by_sh;
                    if (!use_partner_lock) {
                        for (size_t ci = 0; ci < children.size(); ++ci) {
                            for (uint64_t ppk : children[ci].cands) {
                                if (const uint64_t* pi = parent_id.find(ppk)) {
                                    parents_by_sh[acc.shard_for(ppk)].push_back(static_cast<size_t>(*pi));
                                }
                            }
                        }
                        for (auto& vec : parents_by_sh) {
                            std::sort(vec.begin(), vec.end());
                            vec.erase(std::unique(vec.begin(), vec.end()), vec.end());
                        }
                    }

                    const int sh_nt = use_partner_lock ? std::max(1, nt) : std::max(1, std::min(nt, 4));
                    acc.for_each_raw_shard(sh_nt, [&](uint32_t, const PackedRec* p, size_t n) {
                        for (const PackedRec* e = p + n; p != e; ++p) {
                            const PackedRec& rec = *p;
                            const uint64_t* pto = use_partner_lock ? partner_map.find(rec.cb_pk) : nullptr;
                            const uint64_t eff_pk = pto ? *pto : rec.cb_pk;
                            const uint64_t* pi = parent_id.find(eff_pk);
                            if (!pi) continue;
                            const size_t pidx = static_cast<size_t>(*pi);
                            const uint64_t mh = mol_hash(rec);
                            const uint32_t lg = acc.gene_eq_pool[rec.g_eq_id].empty() ? 0U : acc.gene_eq_pool[rec.g_eq_id][0];
                            const bool in_m = (child_mol_set.find(mh) != nullptr);
                            const bool in_g = (child_gene_set.find(uint64_t(lg)) != nullptr);
                            if (use_partner_lock) {
                                std::lock_guard<std::mutex> lk(mol_mtx[pidx & 63]);
                                parent_all_mh[pidx].push_back(mh);
                                if (in_m) parent_mols[pidx].push_back(mh);
                                if (in_g) parent_gumis[pidx].push_back({lg, rec.umi_pk});
                            } else {
                                parent_all_mh[pidx].push_back(mh);
                                if (in_m) parent_mols[pidx].push_back(mh);
                                if (in_g) parent_gumis[pidx].push_back({lg, rec.umi_pk});
                            }
                        }
                    }, [&](uint32_t sh) {
                        if (!use_partner_lock) {
                            for (size_t pidx : parents_by_sh[sh]) finalize_parent(pidx);
                        }
                    });
                    if (use_partner_lock) {
                        #pragma omp parallel for num_threads(std::max(1, nt)) schedule(dynamic, 64)
                        for (size_t i = 0; i < parent_mols.size(); ++i) finalize_parent(i);
                    }
                    std::vector<std::vector<std::pair<uint32_t, uint64_t>>>().swap(parent_gumis);
                    std::vector<std::vector<uint64_t>>().swap(parent_all_mh);
#if defined(__GLIBC__)
                    malloc_trim(0);
#endif
                }
            }
            const double m_space = std::max(16.0, m_eff);
            const double p_rand_fallback = 1.0 / (double(n_genes_obs) * std::max(1000.0, m_eff));

            std::unordered_map<uint64_t, uint64_t> direct_parent;
            direct_parent.reserve(children.size() * 2);
            for (const Child& child : children) {
                const uint64_t pk = child.pk, n_c = child.n;
                const auto& cands = child.cands;
                if (!has_umi) {
                    if (n_c == 1) {
                        uint64_t best_n = 0, best_p = pk;
                        for (uint64_t ppk : cands) {
                            uint64_t np = acc.cb_counts[ppk];
                            if (np >= 500 && (np > best_n || (np == best_n && packed_dna_str(ppk, acc.cb_fallback_pool) < packed_dna_str(best_p, acc.cb_fallback_pool)))) {
                                best_n = np; best_p = ppk;
                            }
                        }
                        if (best_p != pk) direct_parent[pk] = best_p;
                    }
                    continue;
                }
                const auto& cm = child.mols;
                if (cm.empty()) continue;
                uint64_t best_p = pk;
                double best_lbf = 0.0;
                for (uint64_t ppk : cands) {
                    size_t ov = 0;
                    double lbf_mol_sum = 0.0;
                    if (const uint64_t* pi = parent_id.find(ppk)) {
                        const size_t pidx = static_cast<size_t>(*pi);
                        const auto& pm = parent_mols[pidx];
                        const auto& gc = parent_gcnt[pidx];
                        const double rp = double(std::max<uint64_t>(1, acc.cb_counts[ppk]));
                        const double mp = double(std::max<uint64_t>(1, parent_tot_mols[pidx]));
                        // Exact empirical probability a molecule from parent p has >= 1 PCR copy on parent p:
                        const double q_dup = std::clamp(1.0 - mp / rp, 0.05, 0.95);
                        auto p_rand_of = [&](uint32_t g) -> double {
                            auto itg = gc.find(g);
                            const double n_pg = (itg != gc.end()) ? double(itg->second) : 0.0;
                            return (n_pg > 0.0)
                                ? std::clamp(-std::expm1(-n_pg / m_space), 1e-12, 0.999)
                                : std::min(0.5, std::max(1e-12, rp * p_rand_fallback));
                        };
                        size_t ia = 0, ib = 0;
                        while (ia < cm.size()) {
                            while (ib < pm.size() && pm[ib] < cm[ia].first) ++ib;
                            const double pr = p_rand_of(cm[ia].second);
                            const double q1 = q_dup + (1.0 - q_dup) * pr;
                            if (ib < pm.size() && cm[ia].first == pm[ib]) {
                                ov++;
                                lbf_mol_sum += std::log(q1 / pr);
                                ++ib;
                            } else {
                                lbf_mol_sum += std::log(1.0 - q_dup);
                            }
                            ++ia;
                        }
                    }
                    double lbf_mol = (ov > 0)
                        ? lbf_mol_sum
                        : -std::min(15.0, 4.0 * double(cm.size()));
                    double lbf_prior = std::log(std::max(1e-6, double(acc.cb_counts[ppk]) / std::max(1.0, 20.0 * double(n_c))));
                    double lbf = lbf_prior + lbf_mol;
                    if (lbf > best_lbf || (std::abs(lbf - best_lbf) <= 1e-12 && best_p != pk &&
                        packed_dna_str(ppk, acc.cb_fallback_pool) < packed_dna_str(best_p, acc.cb_fallback_pool))) {
                        best_lbf = lbf; best_p = ppk;
                    }
                }
                if (best_p != pk) direct_parent[pk] = best_p;
            }
            // Path compression to root parent
            for (const auto& [pk, p0] : direct_parent) {
                uint64_t cur = p0;
                for (int hop = 0; hop < 8; ++hop) {
                    auto it = direct_parent.find(cur);
                    if (it == direct_parent.end()) break;
                    cur = it->second;
                }
                if (cur != pk) { cb_remap[pk] = cur; n_bc_merged++; }
            }
        }
    }
    // A barcode synthesised one base short reads P + (first UMI base): one bead or spot appears as up to four barcodes that
    // share their first L - 1 bases and split its reads by the composition of that UMI base. Sequencing errors cannot do this:
    // they leave one parent and small satellites. Such a family is one cell again, under the full-length barcode it was made
    // from if exactly one is present with at least as many reads, else under its largest member.
    U64Map shifted_base;                                       // raw cb_pk -> UMI base read as its last base
    int64_t n_short_merged = 0;
    if (has_umi && linked == nullptr && (!whitelist || whitelist->empty()) && acc.cb_counts.size() >= 3) {
        struct Member { uint64_t family, pk, n; };
        const auto family_of = [](uint64_t pk) {
            const uint64_t len = (pk >> 58) & 31ULL;
            return (len << 58) | (pk & ((1ULL << (2ULL * (len - 1ULL))) - 1ULL));
        };
        const auto standing = [&](uint64_t pk) -> uint64_t {   // reads of a barcode that is not itself an error of another
            const auto it = acc.cb_counts.find(pk);
            return (it == acc.cb_counts.end() || cb_remap.count(pk)) ? 0ULL : it->second;
        };
        std::vector<Member> members;
        for (const auto& [pk, n] : acc.cb_counts) {
            if ((pk >> 63) != 0 || n < 10 || ((pk >> 58) & 31ULL) < 12 || cb_remap.count(pk)) continue;
            members.push_back({family_of(pk), pk, n});
        }
        std::sort(members.begin(), members.end(), [](const Member& a, const Member& b) { return std::tie(a.family, a.pk) < std::tie(b.family, b.pk); });
        for (size_t i = 0, j; i < members.size(); i = j) {
            uint64_t top = 0;
            for (j = i; j < members.size() && members[j].family == members[i].family; ++j) top = std::max(top, members[j].n);
            if (j - i < 3) continue;
            int balanced = 0;
            for (size_t k = i; k < j; ++k) balanced += (20ULL * members[k].n >= 3ULL * top);
            if (balanced < 3) continue;
            const uint64_t family = members[i].family, len = (family >> 58) & 31ULL, last = 2ULL * (len - 1ULL);
            const uint64_t prefix = family & ((1ULL << last) - 1ULL);
            std::vector<uint64_t> full;
            for (uint64_t d = 0; d + 1 < len; ++d) {
                const uint64_t low = prefix & ((1ULL << (2ULL * d)) - 1ULL), high = prefix >> (2ULL * d);
                for (uint64_t b = 0; b < 4; ++b) {
                    const uint64_t pk = (len << 58) | low | (b << (2ULL * d)) | (high << (2ULL * (d + 1ULL)));
                    if (family_of(pk) != family && standing(pk) >= top) full.push_back(pk);
                }
            }
            std::sort(full.begin(), full.end());
            full.erase(std::unique(full.begin(), full.end()), full.end());
            uint64_t canon = 0;
            if (full.size() == 1) canon = full[0];
            else for (size_t k = i; k < j; ++k) if (members[k].n == top) { canon = members[k].pk; break; }
            for (uint64_t b = 0; b < 4; ++b) {
                const uint64_t pk = family | (b << last);
                if (standing(pk) == 0) continue;
                shifted_base.put(pk, b);
                if (pk != canon) { cb_remap[pk] = canon; ++n_bc_merged; ++n_short_merged; }
            }
        }
        if (shifted_base.size() > 0) {
            // Barcodes already corrected to a member carry a shifted base too: their own if they share its prefix.
            std::vector<std::pair<uint64_t, uint64_t>> more;
            for (const auto& [src, dst] : cb_remap) {
                if ((src >> 63) != 0 || shifted_base.find(src)) continue;
                const uint64_t* b = shifted_base.find(dst);
                if (!b) continue;
                const uint64_t len = (src >> 58) & 31ULL;
                more.push_back({src, (len > 1 && family_of(src) == family_of(dst)) ? ((src >> (2ULL * (len - 1ULL))) & 3ULL) : *b});
            }
            for (const auto& [src, b] : more) shifted_base.put(src, b);
        }
    }
    qr.n_bc_merged = n_bc_merged;
    qr.n_short_barcodes_merged = n_short_merged;

    constexpr size_t CAV_MAX_C = 128;
    const size_t umi_mode_len = has_umi
        ? std::min<size_t>(20, std::max<size_t>(1, static_cast<size_t>(std::llround(double(acc.umi_len_sum) / double(acc.umi_n_obs)))))
        : 0;
    const double unsat_cut = std::max(2.0, 0.002 * m_eff);
    struct ThreadUmiStats {
        uint64_t pos_cnt[20][4]{};
        uint64_t pos_tot[20]{};
        uint64_t pcr_unsat[CAV_MAX_C + 1]{};
        uint64_t pcr_all[CAV_MAX_C + 1]{};
    };
    const int n_th_slots = std::max(1, (nt > 0) ? nt : omp_get_max_threads());
    std::vector<ThreadUmiStats> tls_ustats(static_cast<size_t>(n_th_slots));

    {
        // 3. A corrected barcode may belong to another shard. Pick up those records first (few), so that every shard can be
        //    completed on its own below: its records then arrive in the order (source shard, position in it).
        constexpr uint32_t NS = MolAccumulator::N_SHARDS;
        if (sam_maps) { sam_maps->has_umi = has_umi; sam_maps->matrix_known = true; }
        U64Map remap;
        for (const auto& [pk, to] : cb_remap) {
            uint64_t cur = to;
            for (int hop = 0; hop < 16; ++hop) {
                auto it = cb_remap.find(cur);
                if (it == cb_remap.end() || it->second == cur || it->second == pk) break;
                cur = it->second;
            }
            if (cur != pk) {
                remap.put(pk, cur);
                if (sam_maps) sam_maps->cb_remap[acc.decode_cb(pk)] = acc.decode_cb(cur);
            }
        }
        std::unordered_map<uint64_t, uint64_t>().swap(cb_remap);
        if (sam_maps) for (const auto& [pk, n] : acc.cb_counts) {
            (void)n;
            if (shifted_base.size() == 0) break;
            if (const uint64_t* b = shifted_base.find(pk)) sam_maps->umi_tail[acc.decode_cb(pk)] = "ACGT"[*b & 3ULL];
        }
        const auto correct = [&](PackedRec& rec) {
            if (shifted_base.size() > 0) if (const uint64_t* b = shifted_base.find(rec.cb_pk)) rec.umi_pk = append_shifted_base(rec.umi_pk, *b);
            if (const uint64_t* to = remap.find(rec.cb_pk)) rec.cb_pk = *to;
        };
        std::vector<std::vector<PackedRec>> moved(size_t(NS) * NS);   // [destination * NS + source]
        std::vector<std::vector<uint64_t>> moved_side(sidecar ? size_t(NS) * NS : 0);   // their places in the source; later their words
        std::vector<uint64_t> scanned(sidecar ? NS : 0, 0);
        // Fuse barcode migration and allele-evidence histogram into one raw-shard scan.
        std::vector<uint32_t> lead(acc.gene_eq_pool.size());
        std::vector<uint8_t> single(lead.size());
        for (size_t id = 0; id < lead.size(); ++id) {
            const auto& w = acc.gene_eq_meta[id].weights;
            if (std::find(w.begin(), w.end(), 0) != w.end()) throw std::runtime_error("Zero read weight");
            lead[id] = acc.gene_eq_pool[id][w.empty() ? 0 : size_t(std::max_element(w.begin(), w.end()) - w.begin())];
            single[id] = uint8_t(acc.gene_eq_pool[id].size() == 1);
        }
        std::vector<float> allele;
        {
            std::vector<std::unordered_map<uint64_t, uint64_t>> part(2 * NS);
            std::vector<std::mutex> hold(part.size());
            acc.for_each_raw_shard(nt, [&](uint32_t sh, const PackedRec* r, size_t n) {
                std::unordered_map<uint64_t, uint64_t> mine;
                for (size_t i = 0; i < n; ++i) {
                    const auto& rec = r[i];
                    const uint16_t v = rec.evidence();
                    if (SourceTest::Evidence::from(v).asked()) mine[(uint64_t(lead[rec.g_eq_id]) << 16) | v]++;
                    if (remap.size() == 0) continue;
                    const uint64_t* to = remap.find(rec.cb_pk);
                    if (!to) continue;
                    const uint32_t dst = acc.shard_for(*to);
                    if (dst == sh) continue;
                    auto& target = moved[size_t(dst) * NS + sh];
                    target.push_back(rec);
                    correct(target.back());
                    if (sidecar) moved_side[size_t(dst) * NS + sh].push_back(scanned[sh] + i);
                }
                if (sidecar) scanned[sh] += n;
                for (const auto& [k, c] : mine) {
                    const size_t stripe = (k >> 16) % part.size();
                    std::lock_guard<std::mutex> lock(hold[stripe]);
                    part[stripe][k] += c;
                }
            });
            std::vector<SourceTest::Seen> seen;
            for (const auto& p : part)
                for (const auto& [key, c] : p)
                    seen.push_back({uint32_t(key >> 16), uint16_t(key & 0xFFFFU), double(c)});
            std::sort(seen.begin(), seen.end(), [](const auto& a, const auto& b) { return std::tie(a.gene, a.evidence) < std::tie(b.gene, b.evidence); });
            allele = SourceTest::learn_alleles(seen, n_genes);
        }
        if (sidecar && remap.size() > 0) {
            std::exception_ptr err = nullptr;
            #pragma omp parallel for num_threads(std::max(1, nt)) schedule(dynamic, 1)
            for (uint32_t s = 0; s < NS; ++s) try {
                bool any = false;
                for (uint32_t d = 0; d < NS && !any; ++d) any = !moved_side[size_t(d) * NS + s].empty();
                if (!any) continue;
                const std::vector<uint64_t> words = acc.side[s].take(false);
                for (uint32_t d = 0; d < NS; ++d) for (uint64_t& at : moved_side[size_t(d) * NS + s]) at = words.at(size_t(at));
            } catch (...) {
                #pragma omp critical(vernier_side_err)
                { if (!err) err = std::current_exception(); }
            }
            if (err) std::rethrow_exception(err);
        }
        // Free global maps before bucket-by-bucket quantification to keep RAM minimal!
        std::unordered_map<uint64_t, uint64_t>().swap(acc.cb_counts);

        // One shard, ready to be quantified: its records, and for every barcode (sorted by name) the records it owns.
        struct ShardCells {
            std::vector<PackedRec> recs;
            std::vector<uint64_t> side;                                // with a sidecar: the word of each record
            std::vector<std::pair<std::string, uint32_t>> names;       // barcode, group
            std::vector<size_t> start, idx;                            // group g owns idx[start[g] .. start[g + 1])
            std::exception_ptr err = nullptr;
        };
        std::atomic<uint64_t> unlike[3] = {};
        std::atomic<uint64_t> unlike_cells{0};

        auto load_shard = [&](uint32_t d, ShardCells& sc) {
            sc.recs.clear(); sc.side.clear(); sc.names.clear(); sc.start.clear(); sc.idx.clear(); sc.err = nullptr;
            try {
                std::vector<PackedRec> own;
                if (acc.spilled) {
                    acc.read_raw_shard(d, own);
                    if (!acc.shard_paths[d].empty()) { std::remove(acc.shard_paths[d].c_str()); acc.shard_paths[d].clear(); }
                } else own.swap(acc.shard_bufs[d]);
                std::vector<uint64_t> own_side;
                if (sidecar) {
                    own_side = acc.side[d].take(true);
                    if (own_side.size() != own.size()) throw std::runtime_error("Internal error: sidecar words and records differ in number");
                }
                size_t w = 0;
                if (remap.size() > 0 || shifted_base.size() > 0) {
                    for (size_t i = 0; i < own.size(); ++i) {
                        PackedRec rec = own[i];
                        correct(rec);
                        if (acc.shard_for(rec.cb_pk) != d) continue;
                        if (sidecar) own_side[w] = own_side[i];
                        own[w++] = rec;
                    }
                    own.resize(w);
                    if (sidecar) own_side.resize(w);
                }
                size_t n_in = 0;
                for (uint32_t s = 0; s < NS; ++s) n_in += moved[size_t(d) * NS + s].size();
                if (n_in == 0) { sc.recs.swap(own); sc.side.swap(own_side); }
                else {
                    if (sidecar) for (uint32_t s = 0; s < NS; ++s) {
                        auto& part = (s == d) ? own_side : moved_side[size_t(d) * NS + s];
                        sc.side.insert(sc.side.end(), part.begin(), part.end());
                        std::vector<uint64_t>().swap(part);
                    }
                    sc.recs.reserve(own.size() + n_in);
                    for (uint32_t s = 0; s < NS; ++s) {
                        auto& part = (s == d) ? own : moved[size_t(d) * NS + s];
                        sc.recs.insert(sc.recs.end(), part.begin(), part.end());
                        std::vector<PackedRec>().swap(part);
                    }
                }
                U64Map group;
                std::vector<uint32_t> of(sc.recs.size());
                std::vector<uint64_t> key;
                for (size_t i = 0; i < sc.recs.size(); ++i) {
                    const uint64_t cb = sc.recs[i].cb_pk;
                    uint32_t g;
                    if (const uint64_t* p = group.find(cb)) g = static_cast<uint32_t>(*p);
                    else { g = static_cast<uint32_t>(key.size()); key.push_back(cb); group.put(cb, g); sc.start.push_back(0); }
                    of[i] = g; ++sc.start[g];
                }
                size_t at = 0;
                for (size_t& v : sc.start) { const size_t c = v; v = at; at += c; }
                sc.start.push_back(at);
                sc.idx.resize(at);
                std::vector<size_t> fill(sc.start.begin(), sc.start.end());
                for (size_t i = 0; i < of.size(); ++i) sc.idx[fill[of[i]]++] = i;

                sc.names.reserve(key.size());
                for (uint32_t g = 0; g < key.size(); ++g) if (sc.start[g + 1] > sc.start[g]) sc.names.push_back({packed_dna_str(key[g], acc.cb_fallback_pool), g});
                std::sort(sc.names.begin(), sc.names.end(), [&](const auto& a, const auto& b) {
                    const int c = a.first.compare(b.first);
                    return (c != 0) ? (c < 0) : (key[a.second] < key[b.second]);
                });
            } catch (...) { sc.err = std::current_exception(); }
        };

        // Reads that suit two genes equally still come from one of them, and most often from one of the kind that is
        // expressed: unspliced copies of genes rarely are. The library says how rarely, by the share of its single-exon genes,
        // and of its spliced ones, that have any read of their own.
        std::vector<double> usual(n_genes, 1.0);
        std::vector<uint64_t> lib_uniq_cells(n_genes, 0);
        std::vector<double> eq_genic_w(acc.gene_eq_pool.size(), 1.0);
        {
            const size_t n_eq = acc.gene_eq_pool.size();
            auto decode_inter_ratio = [](uint8_t gq) -> double {
                if (gq == 255) return 0.0;
                if (gq == 0) return 1e18;
                return std::exp2(double(255 - gq) / 24.0) - 1.0;
            };
            std::vector<uint8_t> own(n_genes, 0);
            std::vector<uint64_t> gene_own_ex(n_genes, 0);
            std::vector<uint64_t> reads(n_eq, 0);           // that suit each set of genes
            std::vector<std::vector<std::pair<uint64_t, uint32_t>>> shard_uniq(MolAccumulator::N_SHARDS);
            std::vector<size_t> shard_compact_at(MolAccumulator::N_SHARDS, 131072U);
            struct MolKey {
                uint64_t cb;
                uint64_t umi;
                uint32_t g;
                bool operator<(const MolKey& o) const {
                    if (cb != o.cb) return cb < o.cb;
                    if (umi != o.umi) return umi < o.umi;
                    return g < o.g;
                }
                bool operator==(const MolKey& o) const { return cb == o.cb && umi == o.umi && g == o.g; }
            };
            std::vector<std::vector<MolKey>> shard_own_mols(has_umi ? MolAccumulator::N_SHARDS : 0);
            std::vector<size_t> shard_mol_compact(has_umi ? MolAccumulator::N_SHARDS : 0, 1048576U);
            uint64_t total_own_ex_reads = 0;
            uint64_t total_own_ex_mols = 0;
            acc.for_each_raw_shard(nt, [&](uint32_t sh, const PackedRec* r, size_t n) {
                auto& uniq_pairs = shard_uniq[sh];
                size_t& compact_at = shard_compact_at[sh];
                uint64_t loc_own_reads = 0;
                for (size_t i = 0; i < n; ++i) {
                    const auto& g = acc.gene_eq_pool[r[i].g_eq_id];
                    if (g.size() > 1) __atomic_fetch_add(&reads[r[i].g_eq_id], uint64_t(1), __ATOMIC_RELAXED);
                    else if (g.size() == 1 && SourceTest::kept(r[i].evidence(), allele[g[0]], 0.5)) {
                        __atomic_store_n(&own[g[0]], uint8_t(1), __ATOMIC_RELAXED);
                        if (acc.gene_eq_meta[r[i].g_eq_id].genic_q8 == 255 && r[i].status() != 1) {
                            ++loc_own_reads;
                            if (has_umi) {
                                auto& sm = shard_own_mols[sh];
                                size_t& mc = shard_mol_compact[sh];
                                sm.push_back({r[i].cb_pk, r[i].umi_pk, g[0]});
                                if (sm.size() >= mc) {
                                    std::sort(sm.begin(), sm.end());
                                    sm.erase(std::unique(sm.begin(), sm.end()), sm.end());
                                    mc = std::max<size_t>(1048576U, sm.size() * 2U);
                                }
                            } else {
                                __atomic_fetch_add(&gene_own_ex[g[0]], uint64_t(1), __ATOMIC_RELAXED);
                            }
                        }
                        uniq_pairs.push_back({r[i].cb_pk, g[0]});
                        if (uniq_pairs.size() >= compact_at) {
                            std::sort(uniq_pairs.begin(), uniq_pairs.end());
                            uniq_pairs.erase(std::unique(uniq_pairs.begin(), uniq_pairs.end()), uniq_pairs.end());
                            compact_at = std::max<size_t>(131072U, uniq_pairs.size() * 2U);
                        }
                    }
                }
                if (loc_own_reads) __atomic_fetch_add(&total_own_ex_reads, loc_own_reads, __ATOMIC_RELAXED);
            }, [&](uint32_t sh) {
                auto& uniq_pairs = shard_uniq[sh];
                if (!uniq_pairs.empty()) {
                    std::sort(uniq_pairs.begin(), uniq_pairs.end());
                    uniq_pairs.erase(std::unique(uniq_pairs.begin(), uniq_pairs.end()), uniq_pairs.end());
                    for (const auto& [cb, gi] : uniq_pairs) __atomic_fetch_add(&lib_uniq_cells[gi], uint64_t(1), __ATOMIC_RELAXED);
                    std::vector<std::pair<uint64_t, uint32_t>>().swap(uniq_pairs);
                }
                if (has_umi) {
                    auto& sm = shard_own_mols[sh];
                    if (!sm.empty()) {
                        std::sort(sm.begin(), sm.end());
                        sm.erase(std::unique(sm.begin(), sm.end()), sm.end());
                        __atomic_fetch_add(&total_own_ex_mols, uint64_t(sm.size()), __ATOMIC_RELAXED);
                        for (const auto& mk : sm) __atomic_fetch_add(&gene_own_ex[mk.g], uint64_t(1), __ATOMIC_RELAXED);
                        std::vector<MolKey>().swap(sm);
                    }
                }
            });
            // Scale-matched empirical-Bayes genic-vs-intergenic posterior:
            // Both gene_own_ex and intergenic counts live on the exact same molecule scale
            // (distinct (cb, umi, gene) molecules for UMI assays; raw reads for non-UMI assays).
            const bool have_ctx = (genic_ctx && genic_ctx->exon_len.size() == n_genes);
            const double dup_factor = (has_umi && total_own_ex_mols > 0)
                ? std::max(1.0, double(total_own_ex_reads) / double(total_own_ex_mols))
                : 1.0;
            const double intergenic_mols = have_ctx ? (double(genic_ctx->intergenic_reads) / dup_factor) : 0.0;
            const double lam_out = (have_ctx && genic_ctx->intergenic_bases > 0)
                ? ((intergenic_mols + 1.0) / double(genic_ctx->intergenic_bases)) : 0.0;
            for (size_t id = 0; id < n_eq; ++id) {
                const auto& meta = acc.gene_eq_meta[id];
                if (meta.genic_q8 == 255) { eq_genic_w[id] = 1.0; continue; }
                if (meta.genic_q8 == 0) { eq_genic_w[id] = 0.0; continue; }
                const double r_ig = decode_inter_ratio(meta.genic_q8);
                if (!have_ctx || lam_out <= 0.0) {
                    eq_genic_w[id] = 1.0 / (1.0 + r_ig);
                    continue;
                }
                const auto& gv = acc.gene_eq_pool[id];
                double lam_sum = 0.0;
                size_t n_valid = 0;
                for (size_t j = 0; j < gv.size(); ++j) {
                    const uint32_t gg = gv[j];
                    if (gg >= n_genes) continue;
                    const bool is_in = (!meta.masks.empty() && j < meta.masks.size())
                        ? (((meta.masks[j] & 2U) != 0) && ((meta.masks[j] & 1U) == 0)) : false;
                    const double lam_g = is_in
                        ? lam_out
                        : (lam_out + double(gene_own_ex[gg]) / double(std::max<uint64_t>(1, genic_ctx->exon_len[gg])));
                    lam_sum += lam_g;
                    ++n_valid;
                }
                const double lam_mean = (n_valid > 0) ? (lam_sum / double(n_valid)) : lam_out;
                eq_genic_w[id] = lam_mean / (lam_mean + lam_out * r_ig);
            }
            if (form.size() == n_genes) {
            // A copy lies elsewhere than its parent. A gene annotated as one exon whose reads suit a spliced gene in the same
            // place (the constant segments of immunoglobulins), more often than one elsewhere, is no copy.
            std::vector<uint64_t> here(n_genes, 0), elsewhere(n_genes, 0);
            for (size_t id = 0; id < reads.size(); ++id) if (reads[id]) for (uint32_t g : acc.gene_eq_pool[id]) if (!(form[g] & 1U)) {
                bool h = false, e = false;
                for (uint32_t o : acc.gene_eq_pool[id]) if (form[o] & 1U) ((form[o] >> 1) == (form[g] >> 1) ? h : e) = true;
                if (e) elsewhere[g] += reads[id]; else if (h) here[g] += reads[id];
            }
            const auto spliced = [&](size_t g) { return size_t((form[g] & 1U) != 0 || here[g] > elsewhere[g]); };
            double genes[2] = {2.0, 2.0}, seen[2] = {1.0, 1.0};
            for (size_t g = 0; g < n_genes; ++g) { genes[spliced(g)] += 1.0; seen[spliced(g)] += own[g]; }
            const double share[2] = {seen[0] / genes[0], seen[1] / genes[1]};
            for (size_t g = 0; g < n_genes; ++g) usual[g] = share[spliced(g)] / std::max(share[0], share[1]);
            }
        }

        // 4. Bucket-by-Bucket Parallel Per-Cell Source Filter + Exact Incidence-Graph UMI Dedup + SQUAREM EM!
        //    Each worker compacts its cell's disjoint [sc.start[g], sc.start[g+1]) slice in place.
        auto retain = [&](ShardCells& sc, uint32_t g) {
            const size_t from = sc.start[g], to = sc.start[g + 1];
            std::vector<std::pair<uint16_t, float>> creads;
            creads.reserve(to - from);
            std::vector<uint32_t> rg;
            rg.reserve(to - from);
            size_t n_asked = 0;
            for (size_t i = from; i < to; ++i) {
                const PackedRec& rec = sc.recs[sc.idx[i]];
                creads.push_back({rec.evidence(), allele[lead[rec.g_eq_id]]});
                const auto& gv = acc.gene_eq_pool[rec.g_eq_id];
                rg.push_back(gv.size() == 1 ? gv[0] : UINT32_MAX);
                if (SourceTest::Evidence::from(rec.evidence()).asked()) ++n_asked;
            }
            const auto apart = SourceTest::cell_private_loci(creads, rg);
            const double share = SourceTest::foreign_share(creads, apart);
            size_t kept = 0, dropped = 0, at = from;
            for (size_t i = from; i < to; ++i) {
                const auto [evidence, p] = creads[i - from];
                if (SourceTest::kept(evidence, p, share, apart.empty() ? 0.0 : apart[i - from])) {
                    sc.idx[at++] = sc.idx[i];
                    if (SourceTest::Evidence::from(evidence).asked()) ++kept;
                } else {
                    ++unlike[std::min<uint32_t>(2, sc.recs[sc.idx[i]].status())];
                    ++dropped;
                }
            }
            if (n_asked >= 10 && dropped > kept) ++unlike_cells;
            return at;
        };
        qr.X_tot.n_cols = n_genes; qr.X_tot.indptr.push_back(0);
        qr.X_spl.n_cols = n_genes; qr.X_spl.indptr.push_back(0);
        qr.X_uns.n_cols = n_genes; qr.X_uns.indptr.push_back(0);
        qr.X_amb.n_cols = n_genes; qr.X_amb.indptr.push_back(0);
        if (compute_isoforms) { qr.X_iso.n_cols = n_txs; qr.X_iso.indptr.push_back(0); }

        // Primers and adapters that reach the sequencer without a barcode are read as one, and the bases after them as its
        // UMI. Molecules of a cell have random UMIs; those of a primer window all continue with the next bases of the primer.
        // The composition of every UMI position is kept for barcodes whose first one hardly varies.
        struct FixedUmi { uint64_t cb_pk = 0; float umis = 0.0f; uint32_t n[20][4]{}; };
        const bool find_oligos = has_umi && umi_mode_len >= 6 && linked == nullptr && (!whitelist || whitelist->empty());
        constexpr uint32_t OLIGO_MIN_MOLS = 8;
        const auto fixed_base = [](const uint32_t (&n)[4]) -> int {   // the base that 4 of 5 molecules share, or -1
            const uint64_t all = uint64_t(n[0]) + n[1] + n[2] + n[3];
            for (int b = 0; b < 4; ++b) if (all >= OLIGO_MIN_MOLS && 5ULL * n[b] >= 4ULL * all) return b;
            return -1;
        };
        struct UmiComposition { uint64_t n[20][4]{}; };
        std::vector<UmiComposition> tls_umi(static_cast<size_t>(n_th_slots));
        std::vector<FixedUmi> fixed_umis;

        struct CellOut {
            std::string name;
            int64_t n_reads = 0;
            float tot_umis = 0.0f, spl_frac = 0.0f, uns_frac = 0.0f, mean_pep = 0.0f;
            std::vector<std::pair<uint32_t, float>> tot, spl, uns, amb, iso, sure;
            std::unique_ptr<FixedUmi> fixed;
        };

        // The next shard is loaded while the cells of the current one are being quantified.
        std::vector<IncidenceGraph> graphs(static_cast<size_t>(n_th_slots));
        ShardCells cur_sh, next_sh;
        load_shard(0, cur_sh);
        for (uint32_t sh = 0; sh < NS; ++sh) {
            struct Joiner { std::thread th; ~Joiner() { if (th.joinable()) th.join(); } } loader;
            if (sh + 1 < NS) {
                if (nt >= 2) loader.th = std::thread([&load_shard, &next_sh, sh]() { load_shard(sh + 1, next_sh); });
                else load_shard(sh + 1, next_sh);
            }
            if (cur_sh.err) std::rethrow_exception(cur_sh.err);
            const std::vector<PackedRec>& b_recs = cur_sh.recs;
            const auto& shard_cbs = cur_sh.names;
            std::vector<CellOut> sh_outs(shard_cbs.size());
            std::vector<SideCell> sh_side(sidecar ? shard_cbs.size() : 0);
            std::vector<size_t> cell_order(shard_cbs.size());
            std::iota(cell_order.begin(), cell_order.end(), size_t(0));
            auto cell_count = [&](size_t i) {
                const size_t g = shard_cbs[i].second;
                return cur_sh.start[g + 1] - cur_sh.start[g];
            };
            std::sort(cell_order.begin(), cell_order.end(), [&](size_t a, size_t b) { return cell_count(a) > cell_count(b); });

            #pragma omp parallel for num_threads(nt) schedule(dynamic)
            for (size_t job = 0; job < cell_order.size(); ++job) {
                const size_t ci = cell_order[job];
                const uint32_t grp = shard_cbs[ci].second;
                const size_t stop = retain(cur_sh, grp);
                if (cur_sh.start[grp] == stop) continue;
                CellOut& co = sh_outs[ci];
                co.name = shard_cbs[ci].first;
                struct Rows { const size_t *b, *e; const size_t* begin() const { return b; } const size_t* end() const { return e; } size_t size() const { return size_t(e - b); } };
                const Rows ridxs{cur_sh.idx.data() + cur_sh.start[grp], cur_sh.idx.data() + stop};
                co.n_reads = static_cast<int64_t>(ridxs.size());
                double pep_sum = 0.0;
                for (size_t ri : ridxs) pep_sum += b_recs[ri].pep;
                co.mean_pep = static_cast<float>(pep_sum / std::max<size_t>(1, ridxs.size()));

                struct MolEqKey {
                    std::vector<uint32_t> genes;
                    std::vector<uint8_t> layers;  // per-gene layer: 0=spliced, 1=unspliced, 2=ambiguous
                    std::vector<uint8_t> weights; // quantized 1..255 relative weight (empty => all 1.0)
                    bool operator==(const MolEqKey& o) const { return genes == o.genes && layers == o.layers && weights == o.weights; }
                };
                struct MolEqHash {
                    size_t operator()(const MolEqKey& k) const noexcept {
                        uint64_t h = 0xcbf29ce484222325ULL;
                        for (uint32_t x : k.genes) { h ^= x; h *= 0x100000001b3ULL; }
                        h ^= 0x9e3779b97f4a7c15ULL;
                        for (uint8_t x : k.layers) { h ^= x; h *= 0x100000001b3ULL; }
                        for (uint8_t x : k.weights) { h ^= x; h *= 0x100000001b3ULL; }
                        return static_cast<size_t>(h);
                    }
                };
                std::unordered_map<MolEqKey, double, MolEqHash> eq_tot;
                std::unordered_map<std::vector<uint32_t>, double, VecU32Hash> eq_tx;

                auto mask_to_layer = [](uint8_t mk) -> uint8_t {
                    // One molecule: a read inside an intron means the intron is still there, whatever its other reads show.
                    if (mk & 2u) return 1;
                    return (mk == 1u) ? 0 : 2;
                };

                if (!has_umi) {
                    for (size_t ri : ridxs) {
                        const auto& rec = b_recs[ri];
                        const auto& gv = acc.gene_eq_pool[rec.g_eq_id];
                        const auto& meta = acc.gene_eq_meta[rec.g_eq_id];
                        MolEqKey mk;
                        mk.genes = gv;
                        if (gv.size() == 1 || meta.masks.empty()) {
                            mk.layers.assign(gv.size(), static_cast<uint8_t>(std::min<uint32_t>(2, rec.status())));
                        } else {
                            mk.layers.resize(gv.size());
                            for (size_t j = 0; j < gv.size(); ++j) mk.layers[j] = mask_to_layer(meta.masks[j]);
                        }
                        if (gv.size() > 1 && !meta.weights.empty()) mk.weights = meta.weights;
                        const double gw = eq_genic_w[rec.g_eq_id];
                        if (gw > 0.0) {
                            if (sidecar) sidecar->molecule(sh_side[ci], std::array<size_t, 1>{ri}, cur_sh.side.data(), gv.size() == 1 ? gv[0] : UINT32_MAX, [&](size_t) { return mk.layers[0] == 1; });
                            eq_tot[std::move(mk)] += gw;
                            if (compute_isoforms && rec.t_eq_id != UINT32_MAX) eq_tx[acc.tx_eq_pool[rec.t_eq_id]] += gw;
                        }
                    }
                } else {
                    auto& graph = graphs[static_cast<size_t>(omp_get_thread_num())];
                    graph.make(ridxs, b_recs, acc, n_genes);
                    auto& mols = graph.mols;
                    const auto& pre_mols = graph.pre_mols;
                    U64Lists umi_u64_idx;
                    std::unordered_map<uint64_t, std::vector<uint32_t>> umi_del1_idx;
                    if (has_varlen_umi) umi_del1_idx.reserve(pre_mols.size() * 4 + 16);

                    const bool has_fallback_umi = graph.fallback;
                    std::unordered_map<std::string, std::vector<uint32_t>> umi_str_idx;
                    std::unordered_map<std::string, std::vector<uint32_t>> umi_str_del1_idx;
                    if (has_fallback_umi) {
                        umi_str_idx.reserve(pre_mols.size() * 2 + 16);
                        if (has_varlen_umi) umi_str_del1_idx.reserve(pre_mols.size() * 4 + 16);
                    }

                    std::vector<uint32_t> cand_mids;
                    for (size_t row : graph.order) {
                        const auto& pm = pre_mols[row];
                        cand_mids.clear();
                        if ((pm.umi_pk >> 63) == 0) {
                            size_t L = static_cast<size_t>((pm.umi_pk >> 58) & 31ULL);
                            if (L > 0) {
                                if (has_varlen_umi) {
                                    auto itd = umi_del1_idx.find(pm.umi_pk);
                                    if (itd != umi_del1_idx.end()) cand_mids.insert(cand_mids.end(), itd->second.begin(), itd->second.end());
                                    if (L > 1) {
                                        for (size_t i = 0; i < L; ++i) {
                                            umi_u64_idx.append(del1_u64(pm.umi_pk, i, L), cand_mids);
                                        }
                                    }
                                }
                                if (has_fallback_umi) {
                                    std::string us = unpack_dna_inline(pm.umi_pk);
                                    std::string tmp = us;
                                    for (size_t i = 0; i < L; ++i) {
                                        char orig = us[i];
                                        tmp[i] = 'N';
                                        auto it = umi_str_idx.find(tmp);
                                        if (it != umi_str_idx.end()) cand_mids.insert(cand_mids.end(), it->second.begin(), it->second.end());
                                        tmp[i] = orig;
                                    }
                                    if (has_varlen_umi) {
                                        auto itd = umi_str_del1_idx.find(us);
                                        if (itd != umi_str_del1_idx.end()) cand_mids.insert(cand_mids.end(), itd->second.begin(), itd->second.end());
                                    }
                                }
                            }
                        } else {
                            const std::string& us = acc.umi_fallback_pool[static_cast<size_t>(pm.umi_pk & 0x7FFFFFFFFFFFFFFFULL)];
                            size_t L = us.size();
                            if (L > 0) {
                                static constexpr char BASES[5] = {'A', 'C', 'G', 'T', 'N'};
                                std::string tmp = us;
                                for (size_t i = 0; i < L; ++i) {
                                    char orig = us[i];
                                    for (char alt : BASES) {
                                        if (alt == orig) continue;
                                        tmp[i] = alt;
                                        auto it = umi_str_idx.find(tmp);
                                        if (it != umi_str_idx.end()) cand_mids.insert(cand_mids.end(), it->second.begin(), it->second.end());
                                        uint64_t pk_nb = 0;
                                        if (L <= 28 && pack_dna_inline(tmp, pk_nb)) umi_u64_idx.append(pk_nb, cand_mids);
                                    }
                                    tmp[i] = orig;
                                }
                                if (has_varlen_umi) {
                                    auto itd = umi_str_del1_idx.find(us);
                                    if (itd != umi_str_del1_idx.end()) cand_mids.insert(cand_mids.end(), itd->second.begin(), itd->second.end());
                                    if (L > 1) {
                                        std::string del_s;
                                        del_s.reserve(L - 1);
                                        for (size_t i = 0; i < L; ++i) {
                                            del_s.assign(us, 0, i);
                                            del_s.append(us, i + 1, L - i - 1);
                                            auto it = umi_str_idx.find(del_s);
                                            if (it != umi_str_idx.end()) cand_mids.insert(cand_mids.end(), it->second.begin(), it->second.end());
                                            uint64_t d_pk = 0;
                                            if (del_s.size() <= 28 && pack_dna_inline(del_s, d_pk)) umi_u64_idx.append(d_pk, cand_mids);
                                        }
                                    }
                                }
                            }
                        }

                        const uint32_t req_parent = std::max<uint32_t>(2, 2 * pm.orig_cnt - 1);
                        uint32_t best_m = graph.index.find(pm.umi_pk, pm.g_union, mols, req_parent);
                        for (uint32_t mid : cand_mids) {
                            if (mid >= best_m) continue;
                            const auto& mc = mols[mid];
                            if (mc.orig_cnt < req_parent) continue;
                            size_t ia = 0, ib = 0;
                            while (ia < pm.g_union.size() && ib < mc.g_union.size()) {
                                if (pm.g_union[ia] == mc.g_union[ib]) { best_m = mid; break; }
                                if (pm.g_union[ia] < mc.g_union[ib]) ++ia; else ++ib;
                            }
                        }

                        if (best_m != UINT32_MAX) {
                            if (sam_maps && pm.umi_pk != mols[best_m].umi_pk) {
                                std::string raw_u = acc.decode_umi(pm.umi_pk);
                                std::string par_u = acc.decode_umi(mols[best_m].umi_pk);
                                std::lock_guard<std::mutex> lk(sam_maps->mu);
                                for (uint32_t g_u : pm.g_union) {
                                    sam_maps->umi_remap[{co.name, g_u, raw_u}] = par_u;
                                }
                            }
                            graph.absorb(best_m, pm);
                        } else {
                            uint32_t mid = static_cast<uint32_t>(mols.size());
                            uint64_t upk = pm.umi_pk;
                            graph.put(pm);
                            if (pm.orig_cnt < 2) continue;
                            if ((upk >> 63) == 0) {
                                size_t L = static_cast<size_t>((upk >> 58) & 31ULL);
                                if (L > 0) {
                                    if (has_varlen_umi || has_fallback_umi) umi_u64_idx.add(upk, mid);
                                    if (has_varlen_umi && L > 1) {
                                        for (size_t i = 0; i < L; ++i) umi_del1_idx[del1_u64(upk, i, L)].push_back(mid);
                                    }
                                }
                            } else {
                                const std::string& us = acc.umi_fallback_pool[static_cast<size_t>(upk & 0x7FFFFFFFFFFFFFFFULL)];
                                size_t L = us.size();
                                if (L > 0) {
                                    umi_str_idx[us].push_back(mid);
                                    if (has_varlen_umi && L > 1) {
                                        std::string del_s;
                                        del_s.reserve(L - 1);
                                        for (size_t i = 0; i < L; ++i) {
                                            del_s.assign(us, 0, i);
                                            del_s.append(us, i + 1, L - i - 1);
                                            umi_str_del1_idx[del_s].push_back(mid);
                                        }
                                    }
                                }
                            }
                        }
                    }

                    std::unordered_map<uint32_t, uint32_t> single_g_mol_cnt;
                    if (apply_renyi2 && m_eff > 100.0) {
                        for (const auto& m : mols) {
                            if (m.g_union.size() == 1) single_g_mol_cnt[m.g_union[0]]++;
                        }
                        auto& ts = tls_ustats[static_cast<size_t>(omp_get_thread_num())];
                        for (const auto& m : mols) {
                            if ((m.umi_pk >> 63) == 0) {
                                size_t lu = static_cast<size_t>((m.umi_pk >> 58) & 31ULL);
                                if (lu == umi_mode_len) {
                                    for (size_t j = 0; j < lu && j < 20; ++j) {
                                        uint64_t b = (m.umi_pk >> (2ULL * j)) & 3ULL;
                                        ts.pos_cnt[j][b]++;
                                        ts.pos_tot[j]++;
                                    }
                                }
                            }
                            size_t cb = std::min<size_t>(CAV_MAX_C, std::max<size_t>(1, m.orig_cnt));
                            ts.pcr_all[cb]++;
                            if (m.g_union.size() == 1) {
                                auto it = single_g_mol_cnt.find(m.g_union[0]);
                                if (it != single_g_mol_cnt.end() && double(it->second) < unsat_cut) {
                                    ts.pcr_unsat[cb]++;
                                }
                            }
                        }
                    }

                    auto& simple = graph.simple;
                    auto& used = graph.used;
                    used.clear(); simple.resize(n_genes);
                    if (find_oligos) {
                        FixedUmi f;
                        for (const auto& m : mols) if ((m.umi_pk >> 63) == 0) {
                            const size_t len = std::min<size_t>(umi_mode_len, static_cast<size_t>((m.umi_pk >> 58) & 31ULL));
                            for (size_t p = 0; p < len; ++p) ++f.n[p][(m.umi_pk >> (2 * p)) & 3ULL];
                        }
                        auto& all = tls_umi[static_cast<size_t>(omp_get_thread_num())];
                        for (size_t p = 0; p < umi_mode_len; ++p) for (int b = 0; b < 4; ++b) all.n[p][b] += f.n[p][b];
                        if (fixed_base(f.n[0]) >= 0 && co.name.size() >= 12 && pack_dna_inline(co.name, f.cb_pk)) co.fixed = std::make_unique<FixedUmi>(f);
                    }
                    for (const auto& m : mols) {
                        bool all_full_genic = true;
                        double gw_sum = 0.0;
                        for (size_t ri : m.rec_ids) {
                            const uint32_t id = b_recs[ri].g_eq_id;
                            if (acc.gene_eq_meta[id].genic_q8 != 255) all_full_genic = false;
                            gw_sum += eq_genic_w[id];
                        }
                        const double mol_w = all_full_genic ? 1.0 : (gw_sum / double(std::max<size_t>(1, m.rec_ids.size())));
                        if (mol_w <= 0.0) continue;
                        if (sidecar) sidecar->molecule(sh_side[ci], m.rec_ids, cur_sh.side.data(), m.g_union.size() == 1 ? m.g_union[0] : UINT32_MAX, [&](size_t ri) {
                            const auto& mv = acc.gene_eq_meta[b_recs[ri].g_eq_id].masks;
                            return mv.empty() ? b_recs[ri].status() == 1U : (mv.front() & 2U) != 0;
                        });
                        if (!compute_isoforms && m.g_union.size() == 1) {
                            const auto gene = m.g_union[0];
                            uint8_t mask = 0;
                            for (size_t ri : m.rec_ids) {
                                const auto id = b_recs[ri].g_eq_id;
                                const auto& mv = acc.gene_eq_meta[id].masks;
                                if (single[id] || mv.empty()) mask |= uint8_t(1U << std::min<uint32_t>(2, b_recs[ri].status()));
                                else mask |= mv.front();
                            }
                            if (all_full_genic) {
                                auto& tally = simple[gene];
                                if (!(tally[0] | tally[1] | tally[2])) used.push_back(gene);
                                ++tally[mask_to_layer(mask)];
                            } else {
                                eq_tot[MolEqKey{{gene}, {mask_to_layer(mask)}, {}}] += mol_w;
                            }
                            continue;
                        }
                        std::vector<uint32_t> g_inter;
                        bool first_g = true;
                        for (size_t ri : m.rec_ids) {
                            const auto& gv = acc.gene_eq_pool[b_recs[ri].g_eq_id];
                            if (first_g) { g_inter = gv; first_g = false; }
                            else if (!g_inter.empty()) {
                                std::vector<uint32_t> tmp;
                                std::set_intersection(g_inter.begin(), g_inter.end(), gv.begin(), gv.end(), std::back_inserter(tmp));
                                g_inter.swap(tmp);
                            }
                        }
                        std::vector<uint32_t> g_final = g_inter.empty() ? std::vector<uint32_t>(m.g_union.begin(), m.g_union.end()) : std::move(g_inter);
                        MolEqKey mk;
                        if (g_final.size() == 1) {
                            uint32_t g0 = g_final[0];
                            uint8_t comb_mask = 0;
                            for (size_t ri : m.rec_ids) {
                                const auto& rec = b_recs[ri];
                                const auto& gv = acc.gene_eq_pool[rec.g_eq_id];
                                const auto& meta = acc.gene_eq_meta[rec.g_eq_id];
                                if (gv.size() == 1 || meta.masks.empty()) {
                                    comb_mask |= static_cast<uint8_t>(1u << std::min<uint32_t>(2, rec.status()));
                                } else {
                                    auto it = std::lower_bound(gv.begin(), gv.end(), g0);
                                    if (it != gv.end() && *it == g0) comb_mask |= meta.masks[size_t(it - gv.begin())];
                                }
                            }
                            mk.genes = std::move(g_final);
                            mk.layers = {comb_mask ? mask_to_layer(comb_mask) : uint8_t(2)};
                        } else if (m.rec_ids.size() == 1) {
                            const auto& rec = b_recs[m.rec_ids[0]];
                            const auto& meta = acc.gene_eq_meta[rec.g_eq_id];
                            mk.genes = std::move(g_final);
                            if (meta.masks.size() == mk.genes.size()) {
                                mk.layers.resize(mk.genes.size());
                                for (size_t j = 0; j < mk.genes.size(); ++j) mk.layers[j] = mask_to_layer(meta.masks[j]);
                            } else {
                                mk.layers.assign(mk.genes.size(), static_cast<uint8_t>(std::min<uint32_t>(2, rec.status())));
                            }
                            if (meta.weights.size() == mk.genes.size()) mk.weights = meta.weights;
                        } else {
                            const size_t ng = g_final.size();
                            const bool has_f = (form.size() == n_genes);
                            std::vector<uint8_t> cmask(ng, 0);
                            std::vector<WeightProduct> products(ng);
                            std::vector<uint8_t> r_cond;
                            bool weighted = false;
                            for (size_t ri_idx = 0; ri_idx < m.rec_ids.size(); ++ri_idx) {
                                const size_t ri = m.rec_ids[ri_idx];
                                const auto& rec = b_recs[ri];
                                const auto& gv = acc.gene_eq_pool[rec.g_eq_id];
                                const auto& meta = acc.gene_eq_meta[rec.g_eq_id];
                                const bool use = meta.weights.size() == gv.size();
                                if (use && r_cond.empty()) r_cond.assign(m.rec_ids.size() * ng, 255);
                                weighted |= use;
                                // Conditional per-locus renormalization: when multi-read molecule intersection rules out
                                // an overlapping nested gene (e.g. a short snoRNA), restore each locus's alignment weight
                                // `loc_top` onto the surviving `g_final` gene(s) of that locus (`w * loc_top / surv_top`).
                                const bool subset_loci = (use && has_f && gv.size() > ng);
                                size_t ig = 0;
                                for (size_t j = 0; j < ng; ++j) {
                                    while (ig < gv.size() && gv[ig] < g_final[j]) ++ig;
                                    const bool present = ig < gv.size() && gv[ig] == g_final[j];
                                    if (present) cmask[j] |= (meta.masks.size() == gv.size()) ? meta.masks[ig] : static_cast<uint8_t>(1u << std::min<uint32_t>(2, rec.status()));
                                    if (use) {
                                        uint8_t w_eff = present ? meta.weights[ig] : 255;
                                        if (present && subset_loci) {
                                            const uint32_t loc_j = form[g_final[j]] >> 1;
                                            uint8_t loc_top = w_eff, surv_top = w_eff;
                                            for (size_t x = 0; x < gv.size(); ++x) {
                                                if ((form[gv[x]] >> 1) == loc_j && meta.weights[x] > loc_top) loc_top = meta.weights[x];
                                            }
                                            if (loc_top > surv_top) {
                                                for (size_t j2 = 0; j2 < ng; ++j2) {
                                                    if ((form[g_final[j2]] >> 1) != loc_j) continue;
                                                    const auto it2 = std::lower_bound(gv.begin(), gv.begin() + static_cast<ptrdiff_t>(gv.size()), g_final[j2]);
                                                    if (it2 != gv.end() && *it2 == g_final[j2]) {
                                                        surv_top = std::max(surv_top, meta.weights[size_t(it2 - gv.begin())]);
                                                    }
                                                }
                                                if (loc_top > surv_top && surv_top > 0) {
                                                    w_eff = static_cast<uint8_t>(std::clamp<uint32_t>((uint32_t(w_eff) * uint32_t(loc_top) + (surv_top >> 1)) / uint32_t(surv_top), 1U, 255U));
                                                }
                                            }
                                        }
                                        r_cond[ri_idx * ng + j] = w_eff;
                                        products[j].multiply(w_eff);
                                    }
                                }
                            }
                            mk.genes = std::move(g_final);
                            mk.layers.resize(ng);
                            for (size_t j = 0; j < ng; ++j) mk.layers[j] = cmask[j] ? mask_to_layer(cmask[j]) : uint8_t(2);
                            if (weighted) {
                                mk.weights = WeightProduct::relative(products, m.rec_ids.size(), [&](size_t i, size_t j) -> uint8_t {
                                    return r_cond[i * ng + j];
                                });
                            }
                        }
                        eq_tot[std::move(mk)] += mol_w;

                        if (compute_isoforms) {
                            std::vector<uint32_t> t_inter, t_union;
                            bool first_t = true;
                            for (size_t ri : m.rec_ids) {
                                uint32_t tid = b_recs[ri].t_eq_id;
                                if (tid == UINT32_MAX) continue;
                                const auto& tv = acc.tx_eq_pool[tid];
                                t_union.insert(t_union.end(), tv.begin(), tv.end());
                                if (first_t) { t_inter = tv; first_t = false; }
                                else if (!t_inter.empty()) {
                                    std::vector<uint32_t> tmp;
                                    std::set_intersection(t_inter.begin(), t_inter.end(), tv.begin(), tv.end(), std::back_inserter(tmp));
                                    t_inter.swap(tmp);
                                }
                            }
                            if (!t_inter.empty()) eq_tx[t_inter] += mol_w;
                            else if (!t_union.empty()) {
                                std::sort(t_union.begin(), t_union.end());
                                t_union.erase(std::unique(t_union.begin(), t_union.end()), t_union.end());
                                eq_tx[t_union] += mol_w;
                            }
                        }
                    }
                    for (uint32_t g : used) for (uint8_t j = 0; j < 3; ++j) {
                        auto& cnt_g = simple[g][j];
                        if (cnt_g) { MolEqKey mk; mk.genes = {g}; mk.layers = {j}; eq_tot[std::move(mk)] += double(cnt_g); cnt_g = 0; }
                    }
                }

                auto fit_raw = [&](const MolEqKey& mk, size_t j) { return (mk.weights.size() == mk.genes.size()) ? (double(mk.weights[j]) / 255.0) : 1.0; };
                std::vector<EqItem> g_items;
                g_items.reserve(eq_tot.size());
                for (const auto& [mk, c] : eq_tot) {
                    std::vector<float> fw;
                    if (mk.genes.size() > 1 && mk.weights.size() == mk.genes.size()) {
                        fw.reserve(mk.genes.size());
                        for (size_t j = 0; j < mk.genes.size(); ++j) fw.push_back(float(fit_raw(mk, j)));
                    }
                    g_items.push_back({mk.genes, c, std::move(fw)});
                }
                std::sort(g_items.begin(), g_items.end(), [](const EqItem& a, const EqItem& b) {
                    if (a.genes != b.genes) return a.genes < b.genes;
                    return a.weights < b.weights;
                });
                std::vector<EqItem> g_em_items;
                g_em_items.reserve(g_items.size());
                for (auto& it : g_items) {
                    if (!g_em_items.empty() && g_em_items.back().genes == it.genes && g_em_items.back().weights == it.weights) {
                        g_em_items.back().count += it.count;
                    } else {
                        g_em_items.push_back(std::move(it));
                    }
                }

                std::vector<std::pair<uint32_t, double>> g_tot, t_tot;
                std::unordered_map<uint32_t, double> theta_g, theta_t;
                std::vector<uint8_t> ident_same_loc;
                solve_cell_em_squarem(g_em_items, g_tot, theta_g, 1e-3, 200, &lib_uniq_cells, form.size() == n_genes ? &form : nullptr, &usual, &ident_same_loc);
                std::unordered_set<uint32_t> ident_same_loc_genes;
                for (size_t ii = 0; ii < g_em_items.size(); ++ii) {
                    if (ii < ident_same_loc.size() && ident_same_loc[ii] == 1) {
                        for (uint32_t g : g_em_items[ii].genes) ident_same_loc_genes.insert(g);
                    }
                }
                auto fit = [&](const MolEqKey& mk, size_t j) -> double {
                    double base_w = (mk.weights.size() == mk.genes.size()) ? (double(mk.weights[j]) / 255.0) : 1.0;
                    if (!ident_same_loc_genes.empty() && form.size() == n_genes && mk.weights.size() == mk.genes.size()) {
                        bool same_loc = true;
                        const uint32_t l0 = form[mk.genes[0]] >> 1;
                        for (size_t k = 1; k < mk.genes.size(); ++k) if ((form[mk.genes[k]] >> 1) != l0) { same_loc = false; break; }
                        if (same_loc && ident_same_loc_genes.count(mk.genes[0])) base_w = 1.0;
                    }
                    return base_w;
                };
                if (compute_isoforms && !eq_tx.empty()) {
                    std::vector<EqItem> tx_items; tx_items.reserve(eq_tx.size());
                    for (const auto& [gv, c] : eq_tx) tx_items.push_back({gv, c, {}});
                    std::sort(tx_items.begin(), tx_items.end(), [](const EqItem& a, const EqItem& b) { return a.genes < b.genes; });
                    solve_cell_em_squarem(tx_items, t_tot, theta_t);
                }

                // Single-pass per-gene splice-typed projection: exact algebraic S + U + A == X,
                // sorted deterministically by key so floating-point summation is 100% order-invariant!
                std::vector<const std::pair<const MolEqKey, double>*> eq_sorted;
                eq_sorted.reserve(eq_tot.size());
                for (const auto& kv : eq_tot) eq_sorted.push_back(&kv);
                std::sort(eq_sorted.begin(), eq_sorted.end(), [](const auto* a, const auto* b) {
                    if (a->first.genes != b->first.genes) return a->first.genes < b->first.genes;
                    if (a->first.weights != b->first.weights) return a->first.weights < b->first.weights;
                    return a->first.layers < b->first.layers;
                });
                std::unordered_map<uint32_t, double> g_spl, g_uns, g_amb, g_tot_map;
                for (const auto* kvp : eq_sorted) {
                    const auto& mk = kvp->first;
                    const double c = kvp->second;
                    if (mk.genes.size() == 1) {
                        uint32_t g = mk.genes[0];
                        g_tot_map[g] += c;
                        uint8_t ly = mk.layers.empty() ? 2 : mk.layers[0];
                        if (ly == 0) g_spl[g] += c; else if (ly == 1) g_uns[g] += c; else g_amb[g] += c;
                        if (which_are_cells) co.sure.push_back({3 * g + ly, static_cast<float>(c)});
                        if (sidecar) {                         // classes come sorted: those of one gene follow each other
                            auto& u = sh_side[ci].unique;
                            if (u.empty() || u.back().first != g) u.push_back({g, 0.0f});
                            u.back().second += static_cast<float>(c);
                        }
                        continue;
                    }
                    double s = 0.0;
                    for (size_t j = 0; j < mk.genes.size(); ++j) {
                        auto it = theta_g.find(mk.genes[j]);
                        double th = (it != theta_g.end()) ? it->second : 0.0;
                        double w = fit(mk, j);
                        s += w * th;
                    }
                    if (s > 1e-300) {
                        double inv = c / s;
                        for (size_t j = 0; j < mk.genes.size(); ++j) {
                            auto it = theta_g.find(mk.genes[j]);
                            double th = (it != theta_g.end()) ? it->second : 0.0;
                            double w = fit(mk, j);
                            double v = w * th * inv;
                            if (v > 0.0) {
                                uint32_t g = mk.genes[j];
                                g_tot_map[g] += v;
                                uint8_t ly = mk.layers[j];
                                if (ly == 0) g_spl[g] += v; else if (ly == 1) g_uns[g] += v; else g_amb[g] += v;
                            }
                        }
                    } else {
                        double ws = 0.0;
                        for (size_t j = 0; j < mk.genes.size(); ++j) ws += fit(mk, j);
                        for (size_t j = 0; j < mk.genes.size(); ++j) {
                            double w = ws > 1e-300 ? fit(mk, j) / ws : 1.0 / double(mk.genes.size());
                            double v = c * w;
                            uint32_t g = mk.genes[j];
                            g_tot_map[g] += v;
                            uint8_t ly = mk.layers[j];
                            if (ly == 0) g_spl[g] += v; else if (ly == 1) g_uns[g] += v; else g_amb[g] += v;
                        }
                    }
                }
                if (sidecar) sh_side[ci].seal();
                g_tot.clear(); g_tot.reserve(g_tot_map.size());
                for (const auto& [g, v] : g_tot_map) if (v > 1e-12) g_tot.push_back({g, v});

                // Saturation correction is applied smoothly post-shard via top-down acyclic cavity inversion.

                std::sort(g_tot.begin(), g_tot.end());
                double tot_u = 0.0, spl_u = 0.0, uns_u = 0.0;
                co.tot.reserve(g_tot.size());
                for (const auto& [g, v] : g_tot) { tot_u += v; co.tot.push_back({g, static_cast<float>(v)}); }
                for (const auto& [g, v] : g_spl) spl_u += v;
                for (const auto& [g, v] : g_uns) uns_u += v;
                auto sort_map = [](const std::unordered_map<uint32_t, double>& mp, std::vector<std::pair<uint32_t, float>>& dst) {
                    dst.reserve(mp.size());
                    for (const auto& [g, v] : mp) if (v > 1e-9) dst.push_back({g, static_cast<float>(v)});
                    std::sort(dst.begin(), dst.end());
                };
                sort_map(g_spl, co.spl);
                sort_map(g_uns, co.uns);
                sort_map(g_amb, co.amb);
                if (compute_isoforms) {
                    std::sort(t_tot.begin(), t_tot.end());
                    co.iso.reserve(t_tot.size());
                    for (const auto& [t, v] : t_tot) co.iso.push_back({t, static_cast<float>(v)});
                }
                co.tot_umis = static_cast<float>(tot_u);
                if (co.fixed) co.fixed->umis = co.tot_umis;
                co.spl_frac = static_cast<float>(spl_u / std::max(1.0, tot_u));
                co.uns_frac = static_cast<float>(uns_u / std::max(1.0, tot_u));
            }

            if (sidecar) for (size_t ci = 0; ci < sh_outs.size(); ++ci) if (sh_outs[ci].n_reads != 0) sidecar->add_cell(sh_side[ci]);
            sh_outs.erase(std::remove_if(sh_outs.begin(), sh_outs.end(),
                [](const CellOut& cell) { return cell.n_reads == 0; }), sh_outs.end());
            const size_t n_sh_cells = sh_outs.size();
            for (int k = 0; k < 3; ++k) qr.unlike[k] = unlike[k].load();
            qr.unlike_cells = unlike_cells.load();
            // Append this shard's cells directly to final CSRs and immediately free shard memory!
            for (size_t ci = 0; ci < n_sh_cells; ++ci) {
                auto& co = sh_outs[ci];
                if (sam_maps && (!whitelist || whitelist->empty() || whitelist->count(co.name))) sam_maps->valid_cbs.insert(co.name);
                qr.obs_names.push_back(std::move(co.name));
                qr.obs_reads.push_back(co.n_reads);
                qr.obs_umis.push_back(co.tot_umis);
                qr.obs_genes.push_back(static_cast<int64_t>(co.tot.size()));
                qr.obs_pep.push_back(co.mean_pep);
                if (co.fixed) fixed_umis.push_back(*co.fixed);
            }
            auto append = [&](CSRMatrix& X, std::vector<std::pair<uint32_t, float>> CellOut::* part) {
                const size_t row0 = X.indptr.size() - 1;
                X.indptr.resize(row0 + 1 + n_sh_cells);
                int64_t at = static_cast<int64_t>(X.indices.size());
                for (size_t ci = 0; ci < n_sh_cells; ++ci) { at += static_cast<int64_t>((sh_outs[ci].*part).size()); X.indptr[row0 + 1 + ci] = at; }
                X.indices.resize(static_cast<size_t>(at)); X.data.resize(static_cast<size_t>(at));
                #pragma omp parallel for num_threads(nt) schedule(static)
                for (size_t ci = 0; ci < n_sh_cells; ++ci) {
                    size_t o = static_cast<size_t>(X.indptr[row0 + ci]);
                    for (const auto& [g, v] : sh_outs[ci].*part) { X.indices[o] = int32_t(g); X.data[o] = v; ++o; }
                }
            };
            append(qr.X_tot, &CellOut::tot);
            append(qr.X_spl, &CellOut::spl);
            append(qr.X_uns, &CellOut::uns);
            append(qr.X_amb, &CellOut::amb);
            if (which_are_cells) append(X_sure, &CellOut::sure);
            if (compute_isoforms) append(qr.X_iso, &CellOut::iso);
            if (loader.th.joinable()) loader.th.join();
            std::swap(cur_sh, next_sh);
        }
        // A barcode is a primer window when two or more leading UMI bases are fixed and their G statistic against the
        // library's own composition at the same positions, less 3 ln(molecules) for each composition fitted, exceeds 60
        // (p < 1e-12 for a cell, however many positions). What every barcode of the library shares there counts for nothing.
        // Barcode and fixed bases together spell the primer, and its further windows are found from there. The last one ends
        // where the primer does, so random bases follow it as they follow a cell. But a cell's own barcode ends such a sequence
        // too, when a read of it starts a few bases early: the window is then the source of those reads and outnumbers them,
        // where the end of a primer does not outnumber the primer.
        if (!fixed_umis.empty()) {
            double lib[20][4];
            for (size_t p = 0; p < umi_mode_len; ++p) {
                double all = 0.0;
                for (int b = 0; b < 4; ++b) { lib[p][b] = 1.0; for (const auto& t : tls_umi) lib[p][b] += double(t.n[p][b]); all += lib[p][b]; }
                for (int b = 0; b < 4; ++b) lib[p][b] /= all;
            }
            U64Map with_fixed, oligo;                          // cb_pk -> position in fixed_umis; -> most molecules it may have
            std::vector<uint64_t> todo;
            for (size_t i = 0; i < fixed_umis.size(); ++i) {
                const auto& f = fixed_umis[i];
                with_fixed.put(f.cb_pk, i);
                double g = 0.0;
                size_t k = 0;
                for (; k < umi_mode_len && fixed_base(f.n[k]) >= 0; ++k) {
                    const double all = double(uint64_t(f.n[k][0]) + f.n[k][1] + f.n[k][2] + f.n[k][3]);
                    g -= 3.0 * std::log(all);
                    for (int b = 0; b < 4; ++b) if (f.n[k][b]) g += 2.0 * double(f.n[k][b]) * std::log(double(f.n[k][b]) / (all * lib[k][b]));
                }
                if (k >= 2 && g > 60.0) { oligo.put(f.cb_pk, UINT64_MAX); todo.push_back(f.cb_pk); }
            }
            while (!todo.empty()) {
                uint64_t pk = todo.back(); todo.pop_back();
                const auto& f = fixed_umis[static_cast<size_t>(*with_fixed.find(pk))];
                const uint64_t len = (pk >> 58) & 31ULL, bases = (1ULL << (2ULL * len)) - 1ULL;
                for (size_t k = 0; k < umi_mode_len; ++k) {
                    const int b = fixed_base(f.n[k]);
                    if (b < 0) break;
                    pk = (len << 58) | ((pk & bases) >> 2) | (uint64_t(b) << (2ULL * (len - 1ULL)));
                    const uint64_t* known = oligo.find(pk);
                    if (with_fixed.find(pk)) { if (!known) { oligo.put(pk, UINT64_MAX); todo.push_back(pk); } }
                    else oligo.put(pk, std::max<uint64_t>(known ? *known : 0ULL, static_cast<uint64_t>(std::llround(double(f.umis)))));
                }
            }
            const size_t n_all = qr.obs_names.size();
            std::vector<uint8_t> out(n_all, 0);
            for (size_t ci = 0; ci < n_all; ++ci) {
                uint64_t pk = 0;
                if (oligo.size() == 0 || !pack_dna_inline(qr.obs_names[ci], pk)) continue;
                const uint64_t* most = oligo.find(pk);
                if (most && (*most == UINT64_MAX || double(qr.obs_umis[ci]) <= double(*most))) { out[ci] = 1; ++qr.n_oligo_barcodes_filtered; }
            }
            if (qr.n_oligo_barcodes_filtered > 0) {
                const auto drop_rows = [&](CSRMatrix& X) {
                    size_t row = 0; int64_t at = 0;
                    for (size_t ci = 0; ci < n_all; ++ci) {
                        const int64_t from = X.indptr[ci], to = X.indptr[ci + 1];
                        if (out[ci]) continue;
                        for (int64_t i = from; i < to; ++i, ++at) { X.indices[size_t(at)] = X.indices[size_t(i)]; X.data[size_t(at)] = X.data[size_t(i)]; }
                        X.indptr[row++] = at - (to - from);
                    }
                    X.indptr[row] = at; X.indptr.resize(row + 1);
                    X.indices.resize(size_t(at)); X.data.resize(size_t(at));
                };
                for (CSRMatrix* X : {&qr.X_tot, &qr.X_spl, &qr.X_uns, &qr.X_amb}) drop_rows(*X);
                if (which_are_cells) drop_rows(X_sure);
                if (compute_isoforms) drop_rows(qr.X_iso);
                if (sidecar) sidecar->drop_cells(out);
                if (sam_maps) for (size_t ci = 0; ci < n_all; ++ci) if (out[ci]) sam_maps->valid_cbs.erase(qr.obs_names[ci]);
                const auto drop = [&](auto& v) { size_t w = 0; for (size_t ci = 0; ci < n_all; ++ci) if (!out[ci]) { if (w != ci) v[w] = std::move(v[ci]); ++w; } v.resize(w); };
                drop(qr.obs_names); drop(qr.obs_reads); drop(qr.obs_umis); drop(qr.obs_genes); drop(qr.obs_pep);
            }
        }
        if (sidecar) {                                       // reads outside of genes are corrected the same way
            for (size_t i = 0; i < remap.used.size(); ++i) if (remap.used[i]) sidecar->moved.push_back({remap.t[i].key, remap.t[i].val});
            for (size_t i = 0; i < shifted_base.used.size(); ++i) if (shifted_base.used[i]) sidecar->shifted.push_back({shifted_base.t[i].key, shifted_base.t[i].val});
        }
    }

    const size_t n_cells = qr.obs_names.size();
    qr.X_tot.n_rows = qr.X_spl.n_rows = qr.X_uns.n_rows = qr.X_amb.n_rows = static_cast<uint32_t>(n_cells);
    if (compute_isoforms) qr.X_iso.n_rows = static_cast<uint32_t>(n_cells);

    // 4b. Top-down acyclic cavity inversion for directional edit-1 UMI saturation
    //     using per-position deduplicated M_eff and empirical single-molecule PCR PMF.
    if (apply_renyi2 && has_umi && n_cells > 0) {
        ThreadUmiStats gstat;
        for (const auto& ts : tls_ustats) {
            for (size_t j = 0; j < 20; ++j) {
                gstat.pos_tot[j] += ts.pos_tot[j];
                for (int b = 0; b < 4; ++b) gstat.pos_cnt[j][b] += ts.pos_cnt[j][b];
            }
            for (size_t c = 0; c <= CAV_MAX_C; ++c) {
                gstat.pcr_unsat[c] += ts.pcr_unsat[c];
                gstat.pcr_all[c] += ts.pcr_all[c];
            }
        }
        double eff_m = m_eff;
        double k_nb = 3.0 * double(std::max<size_t>(1, umi_mode_len));
        if (umi_mode_len >= 1 && gstat.pos_tot[0] >= 20) {
            double pm = 1.0, pknb = 0.0;
            bool ok_pos = true;
            for (size_t j = 0; j < umi_mode_len; ++j) {
                if (gstat.pos_tot[j] < 20) { ok_pos = false; break; }
                double inv_t = 1.0 / double(gstat.pos_tot[j]);
                double p2 = 0.0;
                for (int b = 0; b < 4; ++b) { double pb = double(gstat.pos_cnt[j][b]) * inv_t; p2 += pb * pb; }
                if (p2 <= 0.0) { ok_pos = false; break; }
                pm *= (1.0 / p2);
                pknb += (1.0 - p2) / p2;
            }
            if (ok_pos && std::isfinite(pm) && pm > 1.0) { eff_m = pm; k_nb = pknb; }
        }
        qr.umi_m_eff = eff_m;

        if (eff_m > 100.0) {
            double max_u = 0.0;
            for (float v : qr.X_tot.data) if (double(v) > max_u) max_u = double(v);
            if (max_u * k_nb / eff_m > 1e-6) {
                uint64_t n_unsat = 0;
                for (size_t c = 1; c <= CAV_MAX_C; ++c) n_unsat += gstat.pcr_unsat[c];
                const uint64_t* hist = (n_unsat >= 50) ? gstat.pcr_unsat : gstat.pcr_all;
                CavityInverter inv;
                inv.fit(eff_m, double(std::max<size_t>(1, umi_mode_len)), k_nb, hist, CAV_MAX_C);
                if (inv.valid) {
                    int64_t n_over = 0;
                    for (size_t ci = 0; ci < n_cells; ++ci) {
                        int64_t t0i = qr.X_tot.indptr[ci], t1i = qr.X_tot.indptr[ci + 1];
                        int64_t sp = qr.X_spl.indptr[ci], se = qr.X_spl.indptr[ci + 1];
                        int64_t up = qr.X_uns.indptr[ci], ue = qr.X_uns.indptr[ci + 1];
                        int64_t ap = qr.X_amb.indptr[ci], ae = qr.X_amb.indptr[ci + 1];
                        double row_sum = 0.0;
                        bool row_changed = false;
                        for (int64_t ti = t0i; ti < t1i; ++ti) {
                            double u = double(qr.X_tot.data[ti]);
                            bool ov = false;
                            double u_c = inv.invert(u, ov);
                            if (ov) n_over++;
                            double sc = (u > 1e-12) ? (u_c / u) : 1.0;
                            if (std::abs(sc - 1.0) > 1e-7) {
                                int32_t g = qr.X_tot.indices[ti];
                                float sf = 0.0f, uf = 0.0f, af = 0.0f;
                                while (sp < se && qr.X_spl.indices[sp] < g) ++sp;
                                if (sp < se && qr.X_spl.indices[sp] == g) { sf = static_cast<float>(double(qr.X_spl.data[sp]) * sc); qr.X_spl.data[sp] = sf; }
                                while (up < ue && qr.X_uns.indices[up] < g) ++up;
                                if (up < ue && qr.X_uns.indices[up] == g) { uf = static_cast<float>(double(qr.X_uns.data[up]) * sc); qr.X_uns.data[up] = uf; }
                                while (ap < ae && qr.X_amb.indices[ap] < g) ++ap;
                                if (ap < ae && qr.X_amb.indices[ap] == g) { af = static_cast<float>(double(qr.X_amb.data[ap]) * sc); qr.X_amb.data[ap] = af; }
                                float sum_f = sf + uf + af;
                                qr.X_tot.data[ti] = (sum_f > 0.0f) ? sum_f : static_cast<float>(u_c);
                                row_changed = true;
                            }
                            row_sum += double(qr.X_tot.data[ti]);
                        }
                        if (row_changed) qr.obs_umis[ci] = static_cast<float>(row_sum);
                    }
                    qr.n_oversaturated_entries = n_over;
                }
            }
        }
    }

    // 5. Output row order is deterministic (content-hashed shard order, sorted lexicographically within each shard).

    // 6. Joint cell-vs-ambient mixture cell caller
    qr.obs_p_cell.assign(n_cells, 0.0f);
    if (which_are_cells && n_cells > 0) {
        cells::Calls calls = cells::call_cells({X_sure.indptr.data(), X_sure.indices.data(), X_sure.data.data(), static_cast<int64_t>(n_cells), static_cast<int32_t>(X_sure.n_cols)}, &qr.obs_names, 0.01, nt);
        qr.obs_p_cell = std::move(calls.p_cell);
        qr.n_cells_called = calls.called;
    }
    X_sure.clear_and_free();
    qr.obs_is_cell.resize(n_cells);
    for (size_t i = 0; i < n_cells; ++i) qr.obs_is_cell[i] = (qr.obs_p_cell[i] >= 0.5f) ? 1 : 0;
    if (sam_maps && !sam_maps->umi_remap.empty()) {
        for (auto& kv : sam_maps->umi_remap) {
            std::string cur = kv.second;
            for (int hop = 0; hop < 16; ++hop) {
                SamUmiKey nxt{kv.first.cb, kv.first.gene_idx, cur};
                auto it = sam_maps->umi_remap.find(nxt);
                if (it == sam_maps->umi_remap.end() || it->second == cur || it->second == kv.first.raw_umi) break;
                cur = it->second;
            }
            kv.second = std::move(cur);
        }
    }
    qr.quant_sec = omp_get_wtime() - t0;
    return qr;
}

} // namespace vernier
