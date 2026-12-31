// Edge cases of the read layout and of the poly(A) model, run under address and undefined-behaviour checks.
#include "vernier_core.hpp"
#include "vernier_pilot.hpp"
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <random>
using namespace vernier;

static std::mt19937 rng(11);
static std::string dna(int n) { std::string s; for (int i = 0; i < n; ++i) s += "ACGT"[rng() % 4]; return s; }

static layout::Segment pack(const std::vector<std::string>& reads) {
    layout::Segment s;
    s.n = int64_t(reads.size()); s.L = int(reads[0].size());
    s.x.resize(reads.size() * reads[0].size());
    for (size_t i = 0; i < reads.size(); ++i) for (size_t j = 0; j < reads[0].size(); ++j) s.x[j * reads.size() + i] = std::min<uint8_t>(base2bit(reads[i][j]), 4);
    return s;
}
// What the first look at the columns gives: a column in which one letter has nearly half of the reads counts as known.
static std::vector<layout::Column> look(const layout::Segment& s) {
    std::vector<layout::Column> C(size_t(s.L));
    for (int j = 0; j < s.L; ++j) {
        double n[5] = {0, 0, 0, 0, 0};
        for (int64_t i = 0; i < s.n; ++i) ++n[s.at(i, j)];
        const double all = n[0] + n[1] + n[2] + n[3];
        auto& c = C[size_t(j)];
        c.none = n[4] / double(s.n);
        for (int b = 0; b < 4; ++b) c.f[b] = n[b] / std::max(1.0, all);
        c.top = *std::max_element(c.f, c.f + 4);
        c.told = c.top >= 0.48;
    }
    return C;
}
static bool one_cell(const std::vector<std::string>& reads, int barcode) {
    const auto s = pack(reads);
    std::vector<int> cols(static_cast<size_t>(barcode));
    for (int j = 0; j < barcode; ++j) cols[size_t(j)] = j;
    return layout::is_equal_cluster_diverse_pool(s, nullptr, cols, look(s));
}

// One cell with most of the reads: 12 bases of barcode, 6 of UMI, 2 fixed, 12 of cDNA.
static std::vector<std::string> dominant(int molecules, int copies) {
    std::vector<std::string> r, others;
    const std::string cell = dna(12);
    for (int c = 0; c < 150; ++c) others.push_back(dna(12));
    for (int m = 0; m < molecules; ++m) { const std::string x = cell + dna(6) + "GA" + dna(12); for (int k = 0; k < copies; ++k) r.push_back(x); }
    for (int m = 0; m < molecules * 2 / 3; ++m) { const std::string x = others[size_t(m) % others.size()] + dna(6) + "GA" + dna(12); for (int k = 0; k < copies; ++k) r.push_back(x); }
    return r;
}

int main(int argc, char** argv) {
    const char* tmp = std::getenv("TMPDIR");
    const std::string dir = argc > 1 ? argv[1] : (tmp ? tmp : ".");
    int bad = 0;
    for (int molecules : {500, 1000, 2000}) for (int copies : {1, 5, 10}) if (molecules * copies <= 10000) {
        const bool ok = one_cell(dominant(molecules, copies), 12);
        if (!ok) { std::printf("%d molecules in %d copies each: not taken for one cell\n", molecules, copies); ++bad; }
    }
    // the reads of the dominant cell have no base at all in a stretch that others show
    {
        std::vector<std::string> r, pool;
        const std::string cell = dna(10);
        for (int c = 0; c < 20; ++c) pool.push_back(dna(10));
        for (int i = 0; i < 260; ++i) r.push_back((i < 100 ? cell + "NNNNNNNN" : pool[size_t(i) % 20] + dna(8)) + "GACT" + dna(12));
        (void)one_cell(r, 10);
    }
    // A tail of A in the genome, and reads that end in its first two bases: with A they may be the start of a poly(A) tail, with
    // other bases they are mismatches and nothing more.
    {
        const std::string body = dna(200) + "C", path = dir + "/tract.fa";
        std::ofstream(path) << ">c\n" << body << "AAAAAAAA" << "C" << dna(200) << "\n";
        PackedGenome g; g.load_fasta(path);
        ScoringModel sm;
        const auto turned = [](const std::string& s) { std::string o; for (size_t i = s.size(); i-- > 0; ) o += s[i] == 'A' ? 'T' : s[i] == 'C' ? 'G' : s[i] == 'G' ? 'C' : 'A'; return o; };
        const std::string same = body.substr(141, 60);
        const uint64_t from = 141, to = 203;
        for (int dir = 0; dir < 2; ++dir) {
            const auto cost = [&](const std::string& end) { PolyATailProfile p; const std::string r = same + end; p.init(dir ? turned(r) : r, sm); return p.eval_plus(g, 0, from, to, dir, uint32_t(r.size())).first; };
            const double aa = cost("AA"), cc = cost("CC"), ca = cost("CA");
            if (!(aa < -1.0) || cc != 0.0 || !(ca < 0.0 && ca > aa)) { std::printf("end %d: AA %g CC %g CA %g\n", dir, aa, cc, ca); ++bad; }
        }
        // the same on the other strand: T in the genome before the read
        const std::string path2 = dir + "/tract2.fa", rest = "G" + dna(200);
        std::ofstream(path2) << ">c\n" << dna(200) << "G" << "TTTTTTTT" << rest << "\n";
        PackedGenome h; h.load_fasta(path2);
        for (int dir = 0; dir < 2; ++dir) {
            const auto cost = [&](const std::string& start) { PolyATailProfile p; const std::string r = start + rest.substr(0, 60); p.init(dir ? turned(r) : r, sm); return p.eval_minus(h, 0, 207, 269, dir, 0).first; };
            const double tt = cost("TT"), gg = cost("GG");
            if (!(tt < -1.0) || gg != 0.0) { std::printf("start %d: TT %g GG %g\n", dir, tt, gg); ++bad; }
        }
        for (uint64_t pos : {uint64_t(0), g.total_len - 1, g.total_len, UINT64_MAX - 19}) if (g.has_n(pos, 60) != (pos != 0)) { std::printf("has_n at %llu\n", static_cast<unsigned long long>(pos)); ++bad; }
    }
    std::printf(bad ? "%d failed\n" : "all edge cases hold\n", bad);
    return bad != 0;
}
