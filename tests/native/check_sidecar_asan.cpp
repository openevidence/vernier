// The sidecar's words from the records of two lanes to the rows of the matrix: through RAM and disk, through .vsh and .vsc
// and their merge, with corrected barcodes, and with damaged files. Meant for -fsanitize=address,undefined,float-cast-overflow.
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <iterator>
#include <random>
#include <string>
#include <vector>
#include "vernier_core.hpp"
#include "vernier_shard.hpp"

using namespace vernier;

#define CHECK(x) do { if (!(x)) { std::cerr << "FAILED line " << __LINE__ << ": " #x "\n"; std::exit(1); } } while (0)

struct Chrom { std::string name; uint64_t length; };
static const std::vector<Chrom> CHROMS{{"a", 5000}, {"b", 90000}};
static constexpr uint32_t GENES = 40;

struct Read { std::string cb, umi; uint32_t gene; std::vector<uint64_t> chain; uint64_t at; bool tail, shared; bool outside; };

static std::string dna(std::mt19937_64& g, int n) { std::string s; for (int i = 0; i < n; ++i) s += "ACGT"[g() & 3]; return s; }

struct Lane {
    SideStore store;
    MolAccumulator acc, internal, iso;
    explicit Lane(uint64_t limit) {
        store.lay_out(CHROMS); store.prefix = acc.spill_prefix; store.limit = limit;
        acc.spill_threshold = limit; acc.with_side = internal.with_side = true;
        acc.single_gene_eq_id.assign(GENES, UINT32_MAX);
    }
    void put(const Read& r) {
        const uint32_t chrom = r.gene % 2;
        const uint32_t chain = r.chain.empty() ? 0U : store.chains.put([&] { JunctionChains::Key k{(uint64_t(chrom) << 2) | 1U}; k.insert(k.end(), r.chain.begin(), r.chain.end()); return k; }());
        const uint64_t w = SideWord::make(r.outside ? 1U : chain, r.tail, r.shared, 1U, store.first_bin[chrom] + r.at / SideWord::BIN);
        CHECK(SideWord::tail(w) == r.tail && SideWord::shared(w) == r.shared && SideWord::strand(w) == 1U && store.chrom_of(SideWord::bin(w)) == chrom);
        if (r.outside) {
            uint64_t cb = 0, umi = 0;
            if (!pack_dna_inline(r.cb, cb)) cb = SideStore::pooled(r.cb, store.cb_pool, store.cb_at);
            if (!pack_dna_inline(r.umi, umi)) umi = SideStore::pooled(r.umi, store.umi_pool, store.umi_at);
            store.add_outside(MolAccumulator::shard_for_inline(cb), {cb, umi, w});
        } else acc.add(r.cb, r.umi, {r.gene}, {}, r.gene % 3 == 0 ? 1 : 0, 0.01f, nullptr, nullptr, SourceTest::Evidence{}.bits(), 255, w);
    }
};

struct Result { std::vector<std::string> names; std::vector<uint64_t> ends, links; std::vector<int64_t> at_ends, at_links; std::vector<float> unique, umis; std::vector<uint32_t> intron; std::vector<SideJunction> junctions; std::vector<std::pair<uint64_t, uint64_t>> moved; bool umi = false; };

static Result quantify(Lane& l, int nt) {
    SideAtlas atlas;
    atlas.index_chains(l.store.chains);
    for (uint32_t g = 0; g < GENES; ++g) atlas.genes.push_back({l.store.first_bin[g % 2] * SideWord::BIN, CHROMS[g % 2].length, int8_t(g % 4 < 2 ? 1 : -1)});
    SideSink sink(atlas, GENES);
    const QuantResult qr = run_native_quantification(l.acc, GENES, 1, true, nullptr, true, nt, false, {}, nullptr, true, nullptr, nullptr, &sink);
    CHECK(sink.ends.n() == qr.obs_names.size() && sink.links.n() == qr.obs_names.size() && sink.unique.indptr.size() == qr.obs_names.size() + 1);
    std::sort(sink.moved.begin(), sink.moved.end());
    return {qr.obs_names, sink.ends.rows, sink.links.rows, sink.ends.indptr, sink.links.indptr, sink.unique.counts, qr.obs_umis, sink.intron, atlas.junctions, sink.moved, sink.has_umi};
}

static void same(const Result& a, const Result& b) {
    CHECK(a.names == b.names && a.ends == b.ends && a.links == b.links && a.at_ends == b.at_ends && a.at_links == b.at_links);
    CHECK(a.unique == b.unique && a.umis == b.umis && a.intron == b.intron && a.junctions == b.junctions && a.moved == b.moved);
}

static std::vector<OutsideRec> outside(Lane& l) {
    std::vector<OutsideRec> all;
    for (auto& c : l.store.outside) for (const auto& r : c.take(true)) all.push_back(r);
    return all;
}

int main() {
    std::mt19937_64 g(7);
    std::vector<Read> reads;
    std::vector<std::string> cells;
    for (int i = 0; i < 60; ++i) cells.push_back(dna(g, i < 50 ? 16 : 33));        // some too long for 64 bits
    size_t molecules = 0;
    for (const auto& cb : cells) for (int m = 0; m < 40; ++m) {
        Read r{cb, dna(g, 12), uint32_t(g() % GENES), {}, 0, false, false, m % 7 == 0};
        const uint64_t len = CHROMS[r.gene % 2].length;
        if (g() % 2) for (uint64_t a = 100 + g() % 50, k = 0; k < 1 + g() % 3; ++k, a += 400) { r.chain.push_back(a); r.chain.push_back(a + 200); }
        molecules += !r.outside;
        for (int copy = 0; copy < 3; ++copy) {
            r.at = g() % len; r.tail = g() % 4 == 0; r.shared = copy == 2 && g() % 5 == 0;
            if (copy == 1 && !r.chain.empty()) r.chain.resize(2);
            reads.push_back(r);
            if (cb.size() == 16 && g() % 20 == 0) { Read e = r; e.cb[g() % 16] = "ACGT"[g() & 3]; reads.push_back(e); }   // misread barcode
        }
    }
    std::shuffle(reads.begin(), reads.end(), g);
    const char* tmp = std::getenv("TMPDIR");
    const std::string dir = tmp && tmp[0] ? tmp : ".";
    Lane whole(1U << 30), disk(500);
    for (const auto& r : reads) { whole.put(r); disk.put(r); }
    CHECK(!whole.acc.spilled && disk.acc.spilled && disk.store.on_disk);
    const size_t n_outside = outside(whole).size();
    CHECK(outside(disk).size() == n_outside && n_outside == size_t(std::count_if(reads.begin(), reads.end(), [](const Read& r) { return r.outside; })));
    const Result want = quantify(whole, 4);
    same(want, quantify(disk, 1));
    {   // a table turned by key and back
        std::vector<uint32_t> rank(want.names.size());
        for (size_t i = 0; i < rank.size(); ++i) rank[i] = uint32_t(rank.size() - 1 - i);
        SideTurned<uint32_t> t;
        t.turn(want.at_links, rank, want.junctions.size(), 3, [&](size_t r, uint64_t& k, uint32_t& v) { k = want.links[r] >> SideTable::COUNT_BITS; v = uint32_t(want.links[r] & SideTable::MOST); });
        std::vector<std::vector<uint64_t>> back(rank.size());
        size_t at = 0;
        for (size_t k = 0; k < t.keys.size(); ++k) for (uint32_t i = 0, c = 0; i < t.cells[k]; ++i, ++at) {
            c = i ? c + t.gaps[at] : t.gaps[at];
            back[rank.size() - 1 - c].push_back((t.keys[k] << SideTable::COUNT_BITS) | t.values[at]);
        }
        std::vector<uint64_t> rows;
        for (const auto& b : back) rows.insert(rows.end(), b.begin(), b.end());
        CHECK(rows == want.links && at == rows.size());
        SideTurned<uint32_t> none;
        none.turn({0}, {}, 0, 2, [](size_t, uint64_t&, uint32_t&) {});
        CHECK(none.keys.empty());
    }
    CHECK(want.umi && !want.moved.empty() && !want.links.empty());
    uint64_t n_ends = 0;
    for (uint64_t r : want.ends) n_ends += r & SideTable::MOST;
    CHECK(n_ends + 60 >= molecules && n_ends <= molecules + 60);

    std::vector<std::string> paths;
    ShardHeaderMeta meta;
    meta.index_sha256 = std::string(64, 'e'); meta.n_genes = GENES; meta.n_txs = 1; meta.flags = SHARD_FLAG_HAS_GENIC_LOG2 | SHARD_FLAG_HAS_EXT_STATS;
    for (int lane = 0; lane < 2; ++lane) {
        Lane l(lane ? 300 : 1U << 30);
        for (size_t i = size_t(lane); i < reads.size(); i += 2) l.put(reads[i]);
        l.acc.merge_shard_cb_counts();
        meta.source_id = "lane" + std::to_string(lane);
        meta.layout_json = std::string("{\"cb_spans\":[[0,16]],\"segments\":\"") + (lane ? "2:0|3:0" : "1:0|2:0") + "\",\"umi_span\":[16,28]}";
        paths.push_back(dir + "/check_sidecar_" + std::to_string(getpid()) + "_" + std::to_string(lane) + ".vsh");
        std::string sha;
        write_vernier_shard(paths.back(), meta, l.acc, nullptr, nullptr, &sha);
        write_sidecar_shard(SideShard::path_beside(paths.back()), meta.index_sha256, sha, l.store, l.acc, nullptr);
    }
    const auto merge = [&](uint64_t limit, const std::vector<std::string>& p) {
        auto l = std::make_unique<Lane>(limit);
        read_and_merge_vernier_shards(p, meta.index_sha256, GENES, 1, l->acc, l->internal, l->iso, &l->store);
        return l;
    };
    for (uint64_t limit : {uint64_t(1) << 30, uint64_t(400)}) for (int turn = 0; turn < 2; ++turn) {
        const auto l = merge(limit, turn ? std::vector<std::string>{paths[1], paths[0]} : paths);
        CHECK(outside(*l).size() == n_outside);
        same(want, quantify(*l, 3));
    }
    {   // without a sidecar the companions are not needed
        Lane l(1U << 30); l.acc.with_side = l.internal.with_side = false;
        read_and_merge_vernier_shards(paths, meta.index_sha256, GENES, 1, l.acc, l.internal, l.iso);
        const QuantResult qr = run_native_quantification(l.acc, GENES, 1, true, nullptr, true, 2);
        CHECK(qr.obs_names == want.names && qr.obs_umis == want.umis);
    }
    CHECK(layout_across_lanes("{\"a\":1,\"segments\":\"1:0|2:0\"}") == "{\"a\":1}");
    CHECK(layout_across_lanes("{\"segments\":\"1:0|2:0\",\"a\":1}") == "{\"a\":1}" && layout_across_lanes("{\"segments\":\"\"}") == "{}");
    CHECK(layout_across_lanes("{\"a\":1}") == "{\"a\":1}" && layout_across_lanes("") == "" && layout_across_lanes("{\"segments\":\"1") == "{\"segments\":\"1");

    // Damage anywhere is an error, never a wrong table.
    const std::string vsc = SideShard::path_beside(paths[0]);
    std::ifstream f(vsc, std::ios::binary);
    const std::string good((std::istreambuf_iterator<char>(f)), {});
    size_t refused = 0;
    const int trials = 300;
    for (int t = 0; t < trials; ++t) {
        std::string bad = good;
        if (t % 3 == 0) bad.resize(g() % good.size());
        else if (t % 3 == 1) bad[t < 150 ? g() % 400 : g() % good.size()] ^= char(1 + g() % 255);
        else bad += char(g());
        std::ofstream(vsc, std::ios::binary) << bad;
        try { merge(1U << 30, paths); } catch (const std::exception&) { ++refused; }
    }
    CHECK(refused == size_t(trials));
    for (const auto& p : paths) { std::remove(p.c_str()); std::remove(SideShard::path_beside(p).c_str()); }
    std::cout << "sidecar: " << molecules << " molecules, " << want.links.size() << " junction rows, " << want.ends.size() << " ends, " << n_outside << " reads outside, " << refused << " damaged files refused\n";
}
