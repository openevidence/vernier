// T-299 ASan+UBSan regression test for ReadCache bit-exactness with genic_q8 (v0.9.11).
#include <cmath>
#include <cstdio>
#include <string>
#include "vernier_replay.hpp"

int main() {
    using namespace vernier;
    ReadCache rc(1024);
    SourceTest st;
    const std::string seq = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
    const std::string qual(seq.size(), 'I');
    const std::string state(seq.size(), '=');

    for (uint8_t gq : {uint8_t(1), uint8_t(17), uint8_t(128), uint8_t(255)}) {
        ReadCache::Result in{};
        in.mapped = 1; in.status = 0; in.n_genes = 2; in.genic_q8 = gq; in.pep = 0.00125f;
        in.genes[0] = 42; in.genes[1] = 109;
        in.mask[0] = 1; in.mask[1] = 2;
        in.weight[0] = 255; in.weight[1] = 128;
        in.evidence = weigh_qualities(st, state.data(), qual.data(), seq.size()).bits();

        const size_t slot = rc.prefetch(size_t(gq) * 13U);
        rc.put(slot, seq, int8_t(1), true, in, &state);

        ReadCache::Result out{};
        const bool hit = rc.get(slot, seq, int8_t(1), qual.data(), st, out);
        if (!hit || out.mapped != in.mapped || out.status != in.status || out.n_genes != in.n_genes ||
            out.genic_q8 != in.genic_q8 || std::fabs(out.pep - in.pep) > 0.0f || out.evidence != in.evidence ||
            out.genes[0] != 42 || out.genes[1] != 109 || out.weight[1] != 128) {
            std::fprintf(stderr, "FAIL: ReadCache mismatch for genic_q8=%u (hit=%d out.gq=%u)\n", unsigned(gq), int(hit), unsigned(out.genic_q8));
            return 1;
        }
        const size_t slot2 = rc.prefetch(size_t(gq) * 13U + 1U);
        rc.put(slot2, seq, int8_t(-1), false, in, nullptr);
        ReadCache::Result out2{};
        const bool hit2 = rc.get(slot2, seq, int8_t(-1), nullptr, st, out2);
        if (!hit2 || out2.genic_q8 != in.genic_q8 || out2.n_genes != 2 || out2.genes[0] != 42) {
            std::fprintf(stderr, "FAIL: ReadCache no-qual mismatch for genic_q8=%u\n", unsigned(gq));
            return 1;
        }
    }
    std::printf("PASS check_replay_cache_g1_g2_asan (max_genes=%zu, Slot=%zu B, 4/4 genic_q8 bit-exact)\n",
                ReadCache::max_genes, size_t(ReadCache::line));
    return 0;
}
