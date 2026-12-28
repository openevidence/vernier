#include <algorithm>
#include <cassert>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>
#include "vernier_quant.hpp"

using namespace vernier;

struct RefMol {
    uint64_t umi_pk;
    uint32_t orig_cnt;
    std::vector<uint32_t> g_union;
    std::vector<size_t> rec_ids;
};

static std::vector<RefMol> brute_force_reduce(
    const std::vector<size_t>& ridxs,
    const std::vector<PackedRec>& b_recs,
    const MolAccumulator& acc
) {
    std::vector<std::pair<uint64_t, size_t>> by_umi;
    for (size_t ri : ridxs) by_umi.push_back({b_recs[ri].umi_pk, ri});
    std::sort(by_umi.begin(), by_umi.end());
    std::vector<RefMol> pre;
    for (size_t at = 0, to; at < by_umi.size(); at = to) {
        const uint64_t upk = by_umi[at].first;
        std::vector<size_t> u_recs;
        for (to = at; to < by_umi.size() && by_umi[to].first == upk; ++to) u_recs.push_back(by_umi[to].second);
        std::vector<std::pair<std::vector<uint32_t>, std::vector<size_t>>> comps;
        for (size_t ri : u_recs) {
            const auto& gv = acc.gene_eq_pool[b_recs[ri].g_eq_id];
            std::vector<size_t> hit;
            for (size_t k = 0; k < comps.size(); ++k) {
                for (uint32_t g : gv) {
                    if (std::binary_search(comps[k].first.begin(), comps[k].first.end(), g)) { hit.push_back(k); break; }
                }
            }
            if (hit.empty()) {
                auto g0 = gv;
                std::sort(g0.begin(), g0.end());
                g0.erase(std::unique(g0.begin(), g0.end()), g0.end());
                comps.push_back({std::move(g0), {ri}});
            } else {
                size_t b0 = hit[0];
                comps[b0].first.insert(comps[b0].first.end(), gv.begin(), gv.end());
                comps[b0].second.push_back(ri);
                for (size_t hi = hit.size(); hi-- > 1; ) {
                    size_t k = hit[hi];
                    comps[b0].first.insert(comps[b0].first.end(), comps[k].first.begin(), comps[k].first.end());
                    comps[b0].second.insert(comps[b0].second.end(), comps[k].second.begin(), comps[k].second.end());
                    comps.erase(comps.begin() + k);
                }
                std::sort(comps[b0].first.begin(), comps[b0].first.end());
                comps[b0].first.erase(std::unique(comps[b0].first.begin(), comps[b0].first.end()), comps[b0].first.end());
            }
        }
        for (auto& [cg, cr] : comps) {
            std::sort(cr.begin(), cr.end());
            pre.push_back({upk, uint32_t(cr.size()), std::move(cg), std::move(cr)});
        }
    }
    auto umi_cmp = [&](uint64_t a, uint64_t b) {
        if (a == b) return 0;
        bool fa = (a >> 63) != 0, fb = (b >> 63) != 0;
        if (fa != fb) return fa ? 1 : -1;
        if (!fa) return (a < b) ? -1 : 1;
        return acc.umi_fallback_pool[a & 0x7FFFFFFFFFFFFFFFULL].compare(acc.umi_fallback_pool[b & 0x7FFFFFFFFFFFFFFFULL]);
    };
    std::sort(pre.begin(), pre.end(), [&](const RefMol& a, const RefMol& b) {
        if (a.orig_cnt != b.orig_cnt) return a.orig_cnt > b.orig_cnt;
        if (int c = umi_cmp(a.umi_pk, b.umi_pk); c != 0) return c < 0;
        return a.g_union < b.g_union;
    });
    auto sub1 = [](uint64_t a, uint64_t b) {
        if ((a >> 63) || (b >> 63)) return false;
        uint64_t x = a ^ b;
        if (!x || (x >> 58)) return false;
        uint64_t y = (x | (x >> 1)) & 0x5555555555555555ULL;
        return (y & (y - 1)) == 0;
    };
    std::vector<RefMol> mols;
    for (const auto& pm : pre) {
        uint32_t req = std::max<uint32_t>(2, 2 * pm.orig_cnt - 1);
        uint32_t best = UINT32_MAX;
        for (uint32_t mid = 0; mid < uint32_t(mols.size()); ++mid) {
            const auto& mc = mols[mid];
            if (mc.orig_cnt < req || !sub1(mc.umi_pk, pm.umi_pk)) continue;
            bool sh = false;
            for (uint32_t g : pm.g_union) if (std::binary_search(mc.g_union.begin(), mc.g_union.end(), g)) { sh = true; break; }
            if (sh) { best = mid; break; }
        }
        if (best != UINT32_MAX) {
            auto& dst = mols[best];
            dst.rec_ids.insert(dst.rec_ids.end(), pm.rec_ids.begin(), pm.rec_ids.end());
            dst.g_union.insert(dst.g_union.end(), pm.g_union.begin(), pm.g_union.end());
            std::sort(dst.g_union.begin(), dst.g_union.end());
            dst.g_union.erase(std::unique(dst.g_union.begin(), dst.g_union.end()), dst.g_union.end());
        } else {
            mols.push_back(pm);
        }
    }
    return mols;
}

int main() {
    std::mt19937_64 rng(911001ULL);
    IncidenceGraph graph;
    for (int trial = 0; trial < 64; ++trial) {
        MolAccumulator acc;
        const uint32_t n_genes = 20 + uint32_t(trial % 25);
        std::vector<std::string> base_umis;
        const size_t ulen = 6 + size_t(trial % 7);
        for (int u = 0; u < 12; ++u) {
            std::string s(ulen, 'A');
            for (size_t j = 0; j < ulen; ++j) s[j] = "ACGT"[rng() & 3];
            base_umis.push_back(s);
        }
        std::vector<PackedRec> b_recs;
        const int n_reads = (trial == 0) ? 0 : (15 + int(rng() % 180));
        for (int r = 0; r < n_reads; ++r) {
            std::string u = base_umis[rng() % base_umis.size()];
            if ((rng() % 3) == 0) {
                size_t p = rng() % u.size();
                u[p] = "ACGT"[(std::string("ACGT").find(u[p]) + 1 + (rng() % 3)) & 3];
            }
            uint64_t upk = acc.encode_umi(u);
            std::vector<uint32_t> gs;
            int ng_r = 1 + int(rng() % 3);
            for (int k = 0; k < ng_r; ++k) gs.push_back(uint32_t(rng() % n_genes));
            std::sort(gs.begin(), gs.end());
            gs.erase(std::unique(gs.begin(), gs.end()), gs.end());
            uint32_t eq = acc.intern_gene_eq(gs, 0, nullptr, nullptr);
            PackedRec rec{};
            rec.cb_pk = 1;
            rec.umi_pk = upk;
            rec.g_eq_id = eq;
            rec.t_eq_id = UINT32_MAX;
            b_recs.push_back(rec);
        }
        std::vector<size_t> ridxs(b_recs.size());
        std::iota(ridxs.begin(), ridxs.end(), size_t(0));
        if (trial % 2 == 1) std::shuffle(ridxs.begin(), ridxs.end(), rng);

        auto ref = brute_force_reduce(ridxs, b_recs, acc);
        graph.make(ridxs, b_recs, acc, n_genes);
        for (size_t row : graph.order) {
            const auto& pm = graph.pre_mols[row];
            uint32_t req = std::max<uint32_t>(2, 2 * pm.orig_cnt - 1);
            uint32_t best = graph.index.find(pm.umi_pk, pm.g_union, graph.mols, req);
            if (best != UINT32_MAX) graph.absorb(best, pm);
            else graph.put(pm);
        }
        assert(graph.mols.size() == ref.size());
        for (size_t i = 0; i < ref.size(); ++i) {
            assert(graph.mols[i].umi_pk == ref[i].umi_pk);
            assert(graph.mols[i].orig_cnt == ref[i].orig_cnt);
            std::vector<uint32_t> gu(graph.mols[i].g_union.begin(), graph.mols[i].g_union.end());
            assert(gu == ref[i].g_union);
            std::vector<size_t> ri(graph.mols[i].rec_ids.begin(), graph.mols[i].rec_ids.end());
            std::sort(ri.begin(), ri.end());
            std::vector<size_t> ri_ref = ref[i].rec_ids;
            std::sort(ri_ref.begin(), ri_ref.end());
            assert(ri == ri_ref);
        }
    }
    std::cout << "check_incidence_asan PASS (64/64 adversarial fixtures bit-exact vs brute-force oracle)\n";
    return 0;
}
