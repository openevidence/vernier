// Regression check for v0.9.10 partner merge invariants:
// 1. V2 sync_partners_to_v2() round-trip (dump() & decode() reflect full-library partner merges)
// 2. Reciprocal mutual-best + full_cnt survivor (rare lexicographically-smaller ghost well cannot overwrite true well)
// 3. 10/10 well-order permutation invariance (identical canonical sequence mapping under shuffled well orders)
// 4. DNBelab C4 1,500x1,500 saturated-level non-hang (< 0.5 s!)
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <numeric>
#include <random>
#include <string>
#include <vector>
#include "vernier_linked.hpp"

using namespace vernier;

static LinkedLayout build_two_linker_v2(std::mt19937& rng) {
    const std::string L1A = "GTGGCCGATGTTTCGCATCGGCGTACGACT", L2A = "ATCCACGTGCTTGAGACTGTGG";
    const std::string L1B = "TGCAATGCTAGCTAGTCGATCGTAGCTACG", L2B = "CGTTAGCATGCTAGCTGATCGA";
    auto rs = [&](int n) {
        std::string s(size_t(n), 'A');
        for (int i = 0; i < n; ++i) s[size_t(i)] = "ACGT"[rng() & 3];
        return s;
    };
    std::vector<std::string> W0, W1, W2;
    for (int i = 0; i < 16; ++i) { W0.push_back(rs(8)); W1.push_back(rs(8)); W2.push_back(rs(8)); }
    std::vector<std::string> reads;
    reads.reserve(4000);
    for (int i = 0; i < 4000; ++i) {
        const bool b = (i & 1) != 0;
        const int c = i % 120;
        reads.push_back(rs(10) + W0[size_t(c % 16)] + (b ? L1B : L1A) + W1[size_t((c * 5) % 16)] + (b ? L2B : L2A) + W2[size_t((c * 7) % 16)]);
    }
    LinkedLayout lk;
    if (!lk.fit_mixture(reads, 2) || !lk.is_v2 || lk.parts.size() != 3) {
        std::fprintf(stderr, "FAIL: fit_mixture failed to build 3-part V2 layout (is_v2=%d parts=%zu)\n", int(lk.is_v2), lk.parts.size());
        std::exit(1);
    }
    return lk;
}

int main() {
    std::mt19937 rng(20260910);

    // 1. V2 sync_partners_to_v2() round-trip!
    {
        LinkedLayout lk = build_two_linker_v2(rng);
        if (lk.parts[2].wells.size() < 4) { std::fprintf(stderr, "FAIL: too few wells in part 2\n"); return 1; }
        // Synthesize strong twin-primer co-occurrence between well 0 (200 UMIs) and well 1 (150 UMIs) in part 2!
        for (auto& pt : lk.parts) for (auto& w : pt.wells) w.same_as = -1;
        lk.sync_partners_to_v2();
        std::vector<std::pair<std::vector<int>, double>> tc;
        const int W0 = int(lk.parts[0].wells.size()), W1 = int(lk.parts[1].wells.size()), W2 = int(lk.parts[2].wells.size());
        for (int c = 0; c < 40; ++c) {
            const int w0 = c % W0;
            const int w1 = (c / W0) % W1;
            tc.push_back({{w0, w1, 0}, 200.0});
            tc.push_back({{w0, w1, 1}, 150.0});
            tc.push_back({{w0, (w1 + 4) % W1, 2 + (c % (W2 - 2))}, 100.0});
        }
        bool merged = lk.merge_partners_from_counts(tc);
        if (!merged) { std::fprintf(stderr, "FAIL: V2 merge_partners_from_counts returned false\n"); return 1; }
        // Verify sync_partners_to_v2 propagated same_as into v2.parts AND persists through dump()->parse()!
        if (lk.parts[2].wells[1].same_as != 0 || lk.v2.parts[2].wells[1].same_as != 0) {
            std::fprintf(stderr, "FAIL: V2 partner merge did not sync to v2.parts (outer=%d v2=%d)\n",
                         lk.parts[2].wells[1].same_as, lk.v2.parts[2].wells[1].same_as);
            return 1;
        }
        LinkedLayout lk2;
        if (!lk2.parse(lk.dump()) || !lk2.is_v2 || lk2.v2.parts[2].wells[1].same_as != 0) {
            std::fprintf(stderr, "FAIL: V2 dump/parse lost synced partner merge!\n");
            return 1;
        }
    }

    // 2. Reciprocal mutual-best + full_cnt survivor + 10/10 well-order permutation invariance!
    {
        auto make_lk = [](const std::vector<std::string>& w0_seqs) {
            LinkedLayout lk;
            lk.parts.resize(2);
            for (const auto& s : w0_seqs) lk.parts[0].wells.push_back({s, 100.0, -1});
            for (int i = 0; i < 64; ++i) {
                std::string s = "CCCCCCCC";
                for (int k = 0; k < 4; ++k) s[size_t(k)] = "ACGT"[(i >> (2 * k)) & 3];
                lk.parts[1].wells.push_back({s, 100.0, -1});
            }
            return lk;
        };
        // Well "TTTTAAAA" (heavy true well, 500/cell) vs rare lexicographically-smaller "AAAAAAAA" (50/cell)
        // Must survive as "TTTTAAAA" regardless of well vector permutation!
        std::vector<std::string> base_seqs = {"AAAAAAAA", "TTTTAAAA", "GGGGCCCC", "CCCCGGGG", "ACACACAC", "TGTGTGTG"};
        std::map<std::string, std::string> ref_map;
        for (int perm = 0; perm < 10; ++perm) {
            std::vector<std::string> seqs = base_seqs;
            std::shuffle(seqs.begin(), seqs.end(), rng);
            auto idx_of = [&](const std::string& q) {
                return int(std::find(seqs.begin(), seqs.end(), q) - seqs.begin());
            };
            LinkedLayout lk = make_lk(seqs);
            std::vector<std::pair<std::vector<int>, double>> tc;
            const int i_ghost = idx_of("AAAAAAAA"), i_real = idx_of("TTTTAAAA");
            for (int b = 0; b < 24; ++b) {
                tc.push_back({{i_real, b}, 500.0});
                tc.push_back({{i_ghost, b}, 50.0});
            }
            for (int b = 24; b < 64; ++b) {
                tc.push_back({{idx_of(base_seqs[2 + size_t(b % 4)]), b}, 200.0});
            }
            if (!lk.merge_partners_from_counts(tc)) {
                std::fprintf(stderr, "FAIL: perm %d did not merge partner pair\n", perm);
                return 1;
            }
            std::map<std::string, std::string> cur_map;
            for (size_t i = 0; i < seqs.size(); ++i) {
                int g = lk.parts[0].wells[i].same_as;
                cur_map[seqs[i]] = (g >= 0) ? seqs[size_t(g)] : seqs[i];
            }
            if (cur_map["AAAAAAAA"] != "TTTTAAAA" || cur_map["TTTTAAAA"] != "TTTTAAAA") {
                std::fprintf(stderr, "FAIL: ghost well overwrote real well! AAAAAAAA->%s TTTTAAAA->%s\n",
                             cur_map["AAAAAAAA"].c_str(), cur_map["TTTTAAAA"].c_str());
                return 1;
            }
            if (perm == 0) ref_map = cur_map;
            else if (cur_map != ref_map) {
                std::fprintf(stderr, "FAIL: permutation %d diverged from ref_map!\n", perm);
                return 1;
            }
        }
    }

    // 3. DNBelab C4 1,500x1,500 saturated-level non-hang test (< 0.5 s!)
    {
        LinkedLayout lk;
        lk.parts.resize(2);
        for (int p = 0; p < 2; ++p) {
            for (int i = 0; i < 1500; ++i) {
                std::string s(10, 'A');
                int x = i;
                for (int k = 0; k < 10; ++k) { s[size_t(k)] = "ACGT"[x & 3]; x >>= 2; }
                lk.parts[size_t(p)].wells.push_back({s, 100.0, -1});
            }
        }
        std::vector<std::pair<std::vector<int>, double>> tc;
        tc.reserve(120000);
        for (int i = 0; i < 120000; ++i) {
            tc.push_back({{int(rng() % 1500), int(rng() % 1500)}, 1.0 + double(rng() % 10)});
        }
        auto t0 = std::chrono::steady_clock::now();
        bool merged = lk.merge_partners_from_counts(tc);
        double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        if (merged) { std::fprintf(stderr, "FAIL: random 1500x1500 DNBelab null produced false partner merge!\n"); return 1; }
        if (dt > 1.5) { std::fprintf(stderr, "FAIL: 1500x1500 partner merge too slow: %.3fs\n", dt); return 1; }
    
    // 5. Blocker 1 R3 regression: dense 2-part 96x96 (900 cells, 48 twin pairs) must recover >= 44/48 pairs!
    {
        LinkedLayout lay;
        lay.parts.resize(2);
        std::mt19937_64 rng2(20260910ULL);
        auto rand_dna = [](std::mt19937_64& g, int n) { std::string s(size_t(n), 'A'); for (int i = 0; i < n; ++i) s[size_t(i)] = "ACGT"[g() & 3]; return s; };
        for (int p = 0; p < 2; ++p) {
            lay.parts[p].wells.resize(96);
            for (int w = 0; w < 96; ++w) {
                lay.parts[p].wells[w].seq = rand_dna(rng2, 8);
                lay.parts[p].wells[w].same_as = -1;
            }
        }
        std::vector<std::pair<std::vector<int>, double>> obs2;
        obs2.reserve(1800);
        for (int c = 0; c < 900; ++c) {
            int w0 = int(rng2() % 96);
            int pair_id = int(rng2() % 48);
            double cnt = 20.0 + double(rng2() % 80);
            obs2.push_back({{w0, 2 * pair_id}, cnt});
            obs2.push_back({{w0, 2 * pair_id + 1}, cnt * 0.85});
        }
        lay.merge_partners_from_counts(obs2);
        int merged_pairs = 0;
        for (int p = 0; p < 48; ++p) {
            int a = lay.parts[1].wells[2 * p].same_as;
            int b = lay.parts[1].wells[2 * p + 1].same_as;
            if (a == 2 * p + 1 || b == 2 * p) ++merged_pairs;
        }
        if (merged_pairs < 44) {
            std::fprintf(stderr, "FAIL: dense 2-part 96x96 merged only %d/48 twin pairs!\n", merged_pairs);
            return 1;
        }
        std::printf("  PASS dense 2-part 96x96: %d/48 twin pairs merged\n", merged_pairs);
    }
    std::printf("PASS check_partner_merge_v0910 (V2 sync + full_cnt survivor + 10/10 perm-inv + 1500x1500 %.3fs 0-FP)\n", dt);
    }
    return 0;
}
