#pragma once
// Evidence that a count matrix drops, kept beside it on request (`--save-sidecar`): which splice junctions the molecules of a
// cell cross, where their 3' ends lie, how many molecules name one gene alone, and what lies outside of genes.
//
// Every record of a molecule accumulator gets one 64-bit word, at the same place of a second array. Whatever happens to the
// record - barcode correction, UMI deduplication, the removal of reads of another genome - happens to its word, so that
// a junction or an end is counted once for each molecule of the matrix, across lanes too. Nothing here is read by the matrix.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <tuple>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>
#include <zlib.h>

namespace vernier {

// What one aligned read adds: the junctions it crosses, the place of its 3' end, whether an untemplated poly(A) tail follows.
struct SideWord {
    static constexpr uint64_t BIN = 24;                        // span of the cut sites of one poly(A) signal, as in GTFModel::CLEAVAGE
    static constexpr uint64_t NO_BIN = (1ULL << 31) - 1ULL;
    static constexpr uint32_t MAX_CHAIN = (1U << 29) - 1U;
    static constexpr uint64_t NONE = NO_BIN << 33;
    static uint64_t make(uint32_t chain, bool tail, bool shared, unsigned strand, uint64_t bin) {
        return uint64_t(chain) | (uint64_t(tail) << 29) | (uint64_t(shared) << 30) | (uint64_t(strand & 3U) << 31) | (bin << 33);
    }
    static uint32_t chain(uint64_t w) { return uint32_t(w) & MAX_CHAIN; }          // 0: none
    static bool tail(uint64_t w) { return (w >> 29) & 1U; }
    static bool shared(uint64_t w) { return (w >> 30) & 1U; }                      // another place fits the read as well (NH > 1)
    static unsigned strand(uint64_t w) { return unsigned(w >> 31) & 3U; }          // of the transcript; 0: not known, 1: +, 2: -
    static uint64_t bin(uint64_t w) { return w >> 33; }
    static uint64_t with_chain(uint64_t w, uint32_t chain) { return (w & ~uint64_t(MAX_CHAIN)) | chain; }
};

struct SideJunction {
    uint32_t chrom = 0, strand = 0;
    uint64_t start = 0, end = 0;                               // the intron, 0-based and half-open
    bool operator<(const SideJunction& o) const { return std::tie(chrom, start, end, strand) < std::tie(o.chrom, o.start, o.end, o.strand); }
    bool operator==(const SideJunction& o) const { return chrom == o.chrom && strand == o.strand && start == o.start && end == o.end; }
};

// Every distinct list of junctions crossed by one read, numbered from 1. Many threads add to it.
class JunctionChains {
public:
    static constexpr uint32_t STRIPES = 64;
    using Key = std::vector<uint64_t>;                         // chromosome and strand, then start and end of each junction
private:
    struct Hash {
        size_t operator()(const Key& v) const noexcept {
            uint64_t h = 0xcbf29ce484222325ULL;
            for (uint64_t x : v) { h ^= x; h *= 0x100000001b3ULL; h ^= h >> 29; }
            return size_t(h);
        }
    };
    struct Stripe { std::mutex mu; std::unordered_map<Key, uint32_t, Hash> at; std::vector<const Key*> keys; };
    std::unique_ptr<Stripe[]> stripes{new Stripe[STRIPES]};
public:
    uint32_t put(const Key& k) {
        const size_t s = (Hash{}(k) >> 40) % STRIPES;
        Stripe& t = stripes[s];
        const std::lock_guard<std::mutex> lock(t.mu);
        const auto hit = t.at.find(k);
        if (hit != t.at.end()) return hit->second;
        const uint64_t id = uint64_t(t.keys.size()) * STRIPES + s + 1U;
        if (id > SideWord::MAX_CHAIN) throw std::runtime_error("Too many distinct splice junction chains for a sidecar");
        const auto made = t.at.emplace(k, uint32_t(id)).first;
        t.keys.push_back(&made->first);
        return uint32_t(id);
    }
    template <class F> void each(F&& f) const {                // id, key
        for (uint32_t s = 0; s < STRIPES; ++s) for (size_t i = 0; i < stripes[s].keys.size(); ++i) f(uint32_t(i * STRIPES + s + 1U), *stripes[s].keys[i]);
    }
    size_t size() const { size_t n = 0; for (uint32_t s = 0; s < STRIPES; ++s) n += stripes[s].keys.size(); return n; }
};

// A read outside of every gene of its strand. The word's chain number is 1 where a gene lies on the other strand, else 0.
struct OutsideRec { uint64_t cb_pk, umi_pk, word; };

struct SideFile {                                              // closed on every way out
    FILE* fp = nullptr;
    SideFile(const std::string& path, const char* mode) : fp(std::fopen(path.c_str(), mode)) { if (!fp) throw std::runtime_error("Cannot open sidecar file: " + path); }
    ~SideFile() { if (fp) std::fclose(fp); }
    SideFile(const SideFile&) = delete;
    SideFile& operator=(const SideFile&) = delete;
};

// An append-only array in RAM that moves to a file of its own once told to.
template <class T> class SideColumn {
    static_assert(std::is_trivially_copyable_v<T>);
    std::vector<T> buf;
    std::string path;
    FILE* fp = nullptr;
    uint64_t on_disk = 0;
public:
    SideColumn() = default;
    SideColumn(const SideColumn&) = delete;
    SideColumn& operator=(const SideColumn&) = delete;
    ~SideColumn() { discard(); }
    void push(const T& v) { buf.push_back(v); }
    void push(const std::vector<T>& v) { buf.insert(buf.end(), v.begin(), v.end()); }
    size_t buffered() const { return buf.size(); }
    uint64_t size() const { return on_disk + buf.size(); }
    void flush(const std::string& to) {
        if (buf.empty()) return;
        if (!fp) {
            fp = std::fopen(to.c_str(), path.empty() ? "wb" : "ab");
            if (!fp) throw std::runtime_error("Cannot open sidecar spill file: " + to);
            path = to;
        }
        if (std::fwrite(buf.data(), sizeof(T), buf.size(), fp) != buf.size()) throw std::runtime_error("Disk write error on a sidecar spill file (check TMPDIR space)");
        on_disk += buf.size();
        buf.clear();
    }
    void release() { std::vector<T>().swap(buf); }              // after a flush
    void close() {
        if (!fp) return;
        FILE* f = fp; fp = nullptr;
        if (std::fclose(f) != 0) throw std::runtime_error("Failed closing a sidecar spill file");
    }
    // All of it, in the order it came. `last`: nobody asks again.
    std::vector<T> take(bool last) {
        close();
        std::vector<T> out;
        if (on_disk == 0) { if (last) out.swap(buf); else out = buf; return out; }
        out.resize(size_t(on_disk));
        {
            const SideFile f(path, "rb");
            if (std::fread(out.data(), sizeof(T), out.size(), f.fp) != out.size()) throw std::runtime_error("Truncated sidecar spill file");
        }
        out.insert(out.end(), buf.begin(), buf.end());
        if (last) discard();
        return out;
    }
    void discard() {
        if (fp) { std::fclose(fp); fp = nullptr; }
        if (!path.empty()) { std::remove(path.c_str()); path.clear(); }
        on_disk = 0;
        std::vector<T>().swap(buf);
    }
};

// Everything the mapping of one library leaves for its sidecar, except the words that lie beside the records.
struct SideStore {
    static constexpr uint32_t SHARDS = 128;
    std::vector<uint64_t> first_bin;                           // by chromosome: the number of its first bin; one more for the end
    JunctionChains chains;
    SideColumn<OutsideRec> outside[SHARDS];
    std::vector<std::string> cb_pool, umi_pool;                 // barcodes and UMIs that do not fit 64 bits; bit 63 marks a place here
    std::unordered_map<std::string, uint64_t> cb_at, umi_at;
    std::string prefix;
    uint64_t n_outside = 0, limit = 4000000ULL;                 // records kept in RAM, as in MolAccumulator
    bool on_disk = false;

    template <class Chroms> void lay_out(const Chroms& chroms) {
        first_bin.assign(1, 0);
        for (const auto& c : chroms) first_bin.push_back(first_bin.back() + c.length / SideWord::BIN + 1U);
        if (first_bin.back() >= SideWord::NO_BIN) throw std::runtime_error("This genome is too long for a sidecar (more than 51 Gb)");
    }
    uint32_t chrom_of(uint64_t bin) const { return uint32_t(std::upper_bound(first_bin.begin(), first_bin.end(), bin) - first_bin.begin() - 1); }
    static uint64_t pooled(const std::string& s, std::vector<std::string>& pool, std::unordered_map<std::string, uint64_t>& at) {
        const auto [it, fresh] = at.emplace(s, (1ULL << 63) | uint64_t(pool.size()));
        if (fresh) pool.push_back(s);
        return it->second;
    }
    void add_outside(uint32_t shard, const OutsideRec& r) {
        outside[shard].push(r);
        ++n_outside;
        if (!on_disk && n_outside >= limit) {
            on_disk = true;
            for (uint32_t s = 0; s < SHARDS; ++s) { outside[s].flush(spill_path(s)); outside[s].release(); }
        } else if (on_disk && outside[shard].buffered() >= 8192) outside[shard].flush(spill_path(shard));
    }
    std::string spill_path(uint32_t s) const { return prefix + "_o" + std::to_string(s) + ".bin"; }
};

// The junctions of all chains, sorted, and which of them each chain holds. Genes are laid out along the bins too.
struct SideAtlas {
    std::vector<SideJunction> junctions;
    std::vector<uint32_t> chain_at, items;                      // chain id c crosses items[chain_at[c] .. chain_at[c + 1])
    struct Span { uint64_t from = 0, len = 0; int8_t strand = 1; };
    std::vector<Span> genes;                                   // in bases along the bins

    void index_chains(const JunctionChains& chains) {
        uint32_t top = 0;
        chains.each([&](uint32_t id, const JunctionChains::Key& k) {
            top = std::max(top, id);
            for (size_t i = 1; i + 1 < k.size(); i += 2) junctions.push_back({uint32_t(k[0] >> 2), uint32_t(k[0] & 3U), k[i], k[i + 1]});
        });
        std::sort(junctions.begin(), junctions.end());
        junctions.erase(std::unique(junctions.begin(), junctions.end()), junctions.end());
        std::vector<const JunctionChains::Key*> by(size_t(top) + 1, nullptr);
        chains.each([&](uint32_t id, const JunctionChains::Key& k) { by[id] = &k; });
        chain_at.assign(size_t(top) + 2, 0);
        for (size_t c = 0; c < by.size(); ++c) {
            if (by[c]) for (size_t i = 1; i + 1 < by[c]->size(); i += 2) {
                const auto& k = *by[c];
                const SideJunction j{uint32_t(k[0] >> 2), uint32_t(k[0] & 3U), k[i], k[i + 1]};
                items.push_back(uint32_t(std::lower_bound(junctions.begin(), junctions.end(), j) - junctions.begin()));
            }
            chain_at[c + 1] = uint32_t(items.size());
        }
    }
};

// Rows of cells: for each a sorted list of keys with their counts.
struct SideTable {
    static constexpr unsigned COUNT_BITS = 28;
    static constexpr uint64_t MOST = (1ULL << COUNT_BITS) - 1ULL;
    std::vector<int64_t> indptr{0};
    std::vector<uint64_t> rows;                                // key << COUNT_BITS | count
    // Sorts and counts `keys`.
    static void tally(std::vector<uint64_t>& keys, std::vector<uint64_t>& out) {
        std::sort(keys.begin(), keys.end());
        for (size_t i = 0, j; i < keys.size(); i = j) {
            for (j = i + 1; j < keys.size() && keys[j] == keys[i];) ++j;
            out.push_back((keys[i] << COUNT_BITS) | std::min<uint64_t>(MOST, j - i));
        }
        keys.clear();
    }
    void add_row(const std::vector<uint64_t>& r) { rows.insert(rows.end(), r.begin(), r.end()); indptr.push_back(int64_t(rows.size())); }
    size_t n() const { return indptr.size() - 1; }
};
struct SideUnique {
    std::vector<int64_t> indptr{0};
    std::vector<int32_t> genes;
    std::vector<float> counts;
    void add_row(const std::vector<std::pair<uint32_t, float>>& r) {
        for (const auto& [g, v] : r) { genes.push_back(int32_t(g)); counts.push_back(v); }
        indptr.push_back(int64_t(genes.size()));
    }
};

struct SideCell {
    std::vector<uint64_t> ends, links;                          // keys while molecules arrive, rows once sealed
    std::vector<std::pair<uint32_t, float>> unique;
    void seal() { std::vector<uint64_t> r; SideTable::tally(ends, r); ends.swap(r); r.clear(); SideTable::tally(links, r); links.swap(r); }
};

// Filled by one run of the quantification. Counts are of molecules, or of reads where a library has no UMIs.
struct SideSink {
    const SideAtlas& atlas;
    bool has_umi = false;
    SideTable ends, links;
    SideUnique unique;
    std::vector<uint32_t> intron;                              // gene x 10: unspliced molecules by tenth of the gene, from its 5' end
    std::vector<std::pair<uint64_t, uint64_t>> moved;           // corrected barcodes (from, to) ...
    std::vector<std::pair<uint64_t, uint64_t>> shifted;         // ... and those whose last base is the UMI's first
    uint64_t placed = 0, unplaced = 0;                          // molecules with an end, and without: only reads that fit elsewhere too

    SideSink(const SideAtlas& a, uint32_t n_genes) : atlas(a), intron(size_t(n_genes) * 10U, 0U) {}

    static uint64_t end_key(uint64_t w) { return (SideWord::bin(w) << 3) | (uint64_t(SideWord::strand(w)) << 1) | uint64_t(SideWord::tail(w)); }
    // Is the end `a` a better account of its molecule's 3' end than `b`? One with a tail is, else the one further along.
    static bool further(uint64_t a, uint64_t b) {
        if (b == SideWord::NONE) return true;
        if (SideWord::tail(a) != SideWord::tail(b)) return SideWord::tail(a);
        if (SideWord::strand(a) != SideWord::strand(b)) return SideWord::strand(a) > SideWord::strand(b);
        return SideWord::strand(a) == 2U ? SideWord::bin(a) < SideWord::bin(b) : SideWord::bin(a) > SideWord::bin(b);
    }
    // One molecule: the records `ids`, their words, the one gene that all of them name (UINT32_MAX: several), and which of them
    // lie in an intron.
    template <class Ids, class InIntron>
    void molecule(SideCell& cell, const Ids& ids, const uint64_t* word, uint32_t gene, InIntron&& in_intron) {
        uint64_t end = SideWord::NONE, inside = SideWord::NONE;
        uint32_t chain = 0;
        thread_local std::vector<uint32_t> more;
        more.clear();
        for (size_t id : ids) {
            const uint64_t w = word[id];
            if (w == SideWord::NONE || SideWord::shared(w)) continue;
            if (further(w, end)) end = w;
            if (gene != UINT32_MAX && in_intron(id) && further(w, inside)) inside = w;
            const uint32_t c = SideWord::chain(w);
            if (!c || c == chain) continue;
            if (!chain) chain = c; else more.push_back(c);
        }
        if (end == SideWord::NONE) { __atomic_fetch_add(&unplaced, uint64_t(1), __ATOMIC_RELAXED); return; }
        __atomic_fetch_add(&placed, uint64_t(1), __ATOMIC_RELAXED);
        // Without UMIs reads come from all over a transcript, and only a tail says that one ends where the transcript does.
        if (has_umi || SideWord::tail(end)) cell.ends.push_back(end_key(end));
        if (chain && more.empty()) for (uint32_t i = atlas.chain_at[chain]; i < atlas.chain_at[chain + 1]; ++i) cell.links.push_back(atlas.items[i]);
        else if (chain) {
            more.push_back(chain);
            thread_local std::vector<uint32_t> all;
            all.clear();
            for (uint32_t c : more) all.insert(all.end(), atlas.items.begin() + atlas.chain_at[c], atlas.items.begin() + atlas.chain_at[c + 1]);
            std::sort(all.begin(), all.end());
            all.erase(std::unique(all.begin(), all.end()), all.end());
            cell.links.insert(cell.links.end(), all.begin(), all.end());
        }
        if (inside != SideWord::NONE) {
            const auto& g = atlas.genes[gene];
            const uint64_t at = SideWord::bin(inside) * SideWord::BIN + SideWord::BIN / 2U;
            if (g.len > 0 && at + SideWord::BIN >= g.from && at < g.from + g.len + SideWord::BIN) {
                const uint64_t along = std::min(at > g.from ? at - g.from : 0U, g.len - 1U);
                const uint64_t tenth = (g.strand < 0 ? g.len - 1U - along : along) * 10U / g.len;
                __atomic_fetch_add(&intron[size_t(gene) * 10U + size_t(tenth)], 1U, __ATOMIC_RELAXED);
            }
        }
    }
    void add_cell(const SideCell& c) { ends.add_row(c.ends); links.add_row(c.links); unique.add_row(c.unique); }
    void drop_cells(const std::vector<uint8_t>& out) {
        std::vector<int64_t> from;
        for (size_t i = 0; i < out.size(); ++i) if (!out[i]) from.push_back(int64_t(i));
        select(from);
    }
    // Row i of the result is row from[i] of now, or empty where that is negative.
    void select(const std::vector<int64_t>& from) {
        const auto pick = [&](std::vector<int64_t>& indptr, auto&... columns) {
            std::vector<int64_t> to{0};
            for (int64_t r : from) to.push_back(to.back() + (r < 0 ? 0 : indptr[size_t(r) + 1] - indptr[size_t(r)]));
            const auto one = [&](auto& v) {
                typename std::remove_reference_t<decltype(v)> w(static_cast<size_t>(to.back()));
                for (size_t i = 0; i < from.size(); ++i) if (from[i] >= 0) std::copy(v.begin() + indptr[size_t(from[i])], v.begin() + indptr[size_t(from[i]) + 1], w.begin() + to[i]);
                v.swap(w);
            };
            (one(columns), ...);
            indptr.swap(to);
        };
        pick(ends.indptr, ends.rows);
        pick(links.indptr, links.rows);
        pick(unique.indptr, unique.genes, unique.counts);
    }
};

// A table by cell, turned: for each key the cells that have it. Cells go by their number in the order of `rank`, deepest first,
// so that most gaps between them are small; that takes half the room of the same rows cell by cell.
template <class V> struct SideTurned {
    std::vector<uint64_t> keys;
    std::vector<uint32_t> cells, gaps;                         // cells of each key; the first one's number, then the steps to the next
    std::vector<V> values;

    // `row(r, key, value)` reads row r; the rows of cell i are indptr[i] .. indptr[i + 1).
    template <class Row> void turn(const std::vector<int64_t>& indptr, const std::vector<uint32_t>& rank, uint64_t n_keys, int nt, Row&& row) {
        (void)nt;
        constexpr size_t BUCKETS = 256, CHUNKS = 64;
        struct Item { uint64_t key; uint32_t rank; V value; };
        const size_t n_cells = indptr.size() - 1, n = size_t(indptr.back());
        const auto bucket = [&](uint64_t key) { return size_t(key * BUCKETS / std::max<uint64_t>(1, n_keys)); };
        std::vector<Item> items(n);
        std::vector<size_t> at(BUCKETS * CHUNKS + 1, 0), first(BUCKETS + 1, 0);
        const auto each = [&](size_t c, auto&& f) {
            for (size_t i = n_cells * c / CHUNKS; i < n_cells * (c + 1) / CHUNKS; ++i) for (int64_t r = indptr[i]; r < indptr[i + 1]; ++r) { Item x{}; row(size_t(r), x.key, x.value); x.rank = rank[i]; f(x); }
        };
        #pragma omp parallel for num_threads(std::max(1, nt)) schedule(dynamic, 1)
        for (size_t c = 0; c < CHUNKS; ++c) each(c, [&](const Item& x) { ++at[bucket(x.key) * CHUNKS + c + 1]; });
        for (size_t i = 1; i < at.size(); ++i) at[i] += at[i - 1];
        for (size_t b = 0; b <= BUCKETS; ++b) first[b] = at[b * CHUNKS];
        #pragma omp parallel for num_threads(std::max(1, nt)) schedule(dynamic, 1)
        for (size_t c = 0; c < CHUNKS; ++c) {
            size_t to[BUCKETS];
            for (size_t b = 0; b < BUCKETS; ++b) to[b] = at[b * CHUNKS + c];
            each(c, [&](const Item& x) { items[to[bucket(x.key)]++] = x; });
        }
        #pragma omp parallel for num_threads(std::max(1, nt)) schedule(dynamic, 1)
        for (size_t b = 0; b < BUCKETS; ++b)
            std::sort(items.begin() + std::ptrdiff_t(first[b]), items.begin() + std::ptrdiff_t(first[b + 1]), [](const Item& x, const Item& y) { return x.key != y.key ? x.key < y.key : x.rank < y.rank; });
        gaps.reserve(n); values.reserve(n);
        for (size_t i = 0; i < n; ++i) {
            const bool fresh = i == 0 || items[i].key != items[i - 1].key;
            if (fresh) { keys.push_back(items[i].key); cells.push_back(0); }
            ++cells.back();
            gaps.push_back(fresh ? items[i].rank : items[i].rank - items[i - 1].rank);
            values.push_back(items[i].value);
        }
    }
};

// What the caller hands to Python: plain arrays by name.
struct SideOutput {
    std::vector<SideJunction> junctions;                       // only those that a kept row names
    std::vector<uint32_t> j_chrom, j_strand;
    std::vector<uint64_t> j_start, j_end;
    struct Part { SideTable ends, links; SideUnique unique; std::vector<uint32_t> intron; uint64_t placed = 0, unplaced = 0; };
    std::vector<Part> parts;                                   // molecules; for Smart-seq3 a second one of its reads without a UMI
    std::vector<uint8_t> kept;                                 // by row of the matrix: has its rows here
    std::vector<uint64_t> outside_keys;                        // bin << 5 | strand << 3 | antisense << 2 | tail << 1 | shared
    std::vector<uint32_t> outside_counts;
    std::vector<uint64_t> first_bin;
    std::string chroms;
    uint64_t outside_reads = 0, outside_molecules = 0;
    bool has_umi = true;
    struct Turned { SideTurned<uint32_t> ends, links; SideTurned<float> unique; };
    std::vector<Turned> turned;                                // of `parts`, whose rows are gone then
    std::vector<uint32_t> depth;                               // rows of each barcode in all tables: the order of the cells is by it

    void turn(uint64_t n_genes, int nt) {
        depth.assign(kept.size(), 0U);
        for (const auto& p : parts) for (const auto* at : {&p.ends.indptr, &p.links.indptr, &p.unique.indptr})
            for (size_t i = 0; i < depth.size(); ++i) depth[i] += uint32_t((*at)[i + 1] - (*at)[i]);
        std::vector<uint32_t> order(depth.size()), rank(depth.size());
        for (size_t i = 0; i < order.size(); ++i) order[i] = uint32_t(i);
        std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) { return depth[a] != depth[b] ? depth[a] > depth[b] : a < b; });
        for (size_t i = 0; i < order.size(); ++i) rank[order[i]] = uint32_t(i);
        for (auto& p : parts) {
            Turned& t = turned.emplace_back();
            const auto counted = [&](SideTurned<uint32_t>& to, SideTable& from, uint64_t n_keys) {
                to.turn(from.indptr, rank, n_keys, nt, [&](size_t r, uint64_t& key, uint32_t& v) { key = from.rows[r] >> SideTable::COUNT_BITS; v = uint32_t(from.rows[r] & SideTable::MOST); });
                std::vector<uint64_t>().swap(from.rows);
            };
            counted(t.ends, p.ends, first_bin.back() << 3);
            counted(t.links, p.links, j_chrom.size());
            t.unique.turn(p.unique.indptr, rank, n_genes, nt, [&](size_t r, uint64_t& key, float& v) { key = uint64_t(p.unique.genes[r]); v = p.unique.counts[r]; });
            std::vector<int32_t>().swap(p.unique.genes);
            std::vector<float>().swap(p.unique.counts);
        }
    }

    void finish_junctions(const SideAtlas& atlas) {
        std::vector<uint32_t> to(atlas.junctions.size(), 0U);
        for (const auto& p : parts) for (uint64_t r : p.links.rows) to[size_t(r >> SideTable::COUNT_BITS)] = 1U;
        uint32_t n = 0;
        for (size_t i = 0; i < to.size(); ++i) if (to[i]) {
            const auto& j = atlas.junctions[i];
            j_chrom.push_back(j.chrom); j_strand.push_back(j.strand); j_start.push_back(j.start); j_end.push_back(j.end);
            to[i] = n++;
        }
        for (auto& p : parts) for (uint64_t& r : p.links.rows) r = (uint64_t(to[size_t(r >> SideTable::COUNT_BITS)]) << SideTable::COUNT_BITS) | (r & SideTable::MOST);
    }
};

// The words of one lane, beside its .vsh: a header that names the .vsh by its checksum, the chains, one word for each record in
// the order of the .vsh, and the reads outside of genes. Little-endian, ended by a CRC-32 of all before it.
struct SideShard {
    static constexpr char MAGIC[8] = {'V', 'R', 'N', 'V', 'S', 'C', '0', '1'};
    class Out {
        SideFile f;
        const std::string path;
        uLong crc = crc32(0L, Z_NULL, 0);
    public:
        explicit Out(const std::string& p) : f(p, "wb"), path(p) {}
        void raw(const void* p, size_t n) {
            const auto* b = static_cast<const Bytef*>(p);
            if (n && std::fwrite(b, 1, n, f.fp) != n) throw std::runtime_error("Disk write error writing sidecar shard: " + path);
            for (size_t k; n; n -= k, b += k) { k = std::min<size_t>(n, 1U << 30); crc = crc32(crc, b, uInt(k)); }
        }
        template <class T> void pod(const T& v) { raw(&v, sizeof(T)); }
        void text(const std::string& s) { pod(uint64_t(s.size())); raw(s.data(), s.size()); }
        template <class T> void array(const std::vector<T>& v) { pod(uint64_t(v.size())); raw(v.data(), v.size() * sizeof(T)); }
        void end() {
            const uint64_t c = crc;
            FILE* fp = f.fp;
            const bool ok = std::fwrite(&c, sizeof(c), 1, fp) == 1;
            f.fp = nullptr;
            if (std::fclose(fp) != 0 || !ok) throw std::runtime_error("Failed closing sidecar shard: " + path);
        }
    };
    class In {
        SideFile f;
        const std::string path;
        uLong crc = crc32(0L, Z_NULL, 0);
    public:
        explicit In(const std::string& p) : f(p, "rb"), path(p) {}
        [[noreturn]] void bad(const char* what) const { throw std::runtime_error("Corrupt sidecar shard (" + std::string(what) + "): " + path); }
        void raw(void* p, size_t n) {
            auto* b = static_cast<Bytef*>(p);
            if (n && std::fread(b, 1, n, f.fp) != n) bad("truncated");
            for (size_t k; n; n -= k, b += k) { k = std::min<size_t>(n, 1U << 30); crc = crc32(crc, b, uInt(k)); }
        }
        template <class T> T pod() { T v{}; raw(&v, sizeof(T)); return v; }
        std::string text() { const uint64_t n = pod<uint64_t>(); if (n > (1ULL << 20)) bad("length"); std::string s(size_t(n), '\0'); raw(s.data(), s.size()); return s; }
        template <class T> void array(std::vector<T>& v) {     // grown as it is read: a wrong length ends at the end of the file
            const uint64_t n = pod<uint64_t>();
            v.clear();
            for (uint64_t left = n; left;) { const size_t k = size_t(std::min<uint64_t>(left, 1U << 20)), at = v.size(); v.resize(at + k); raw(v.data() + at, k * sizeof(T)); left -= k; }
        }
        void end() { const uint64_t want = crc; uint64_t have = 0; if (std::fread(&have, sizeof(have), 1, f.fp) != 1 || have != want || std::fgetc(f.fp) != EOF) bad("checksum"); }
    };
    // Reads the words of a lane in order, with chains renumbered.
    class Words {
        In& in;
        const std::vector<uint32_t>& chain;
        std::vector<uint64_t> buf;
        size_t at = 0;
        uint64_t left;
    public:
        Words(In& f, const std::vector<uint32_t>& to) : in(f), chain(to), left(f.pod<uint64_t>()) {}
        uint64_t next() {
            if (at == buf.size()) {
                if (!left) in.bad("fewer words than records");
                buf.resize(size_t(std::min<uint64_t>(left, 65536U))); at = 0;
                in.raw(buf.data(), buf.size() * sizeof(uint64_t));
                left -= buf.size();
            }
            const uint64_t w = buf[at++];
            const uint32_t c = SideWord::chain(w);
            if (c >= chain.size()) in.bad("junction chain");
            return c ? SideWord::with_chain(w, chain[c]) : w;
        }
        void end() const { if (left || at != buf.size()) in.bad("more words than records"); }
    };
    static std::string path_beside(const std::string& vsh) {
        const bool ext = vsh.size() > 4 && vsh.compare(vsh.size() - 4, 4, ".vsh") == 0;
        return (ext ? vsh.substr(0, vsh.size() - 4) : vsh) + ".vsc";
    }
};

} // namespace vernier
