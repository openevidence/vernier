// Address and undefined-behaviour checks for the layout law and the linker template: files of reads (one spot a line, its reads
// parted by tabs), odd inputs of every shape, and split-pool reads that lose, gain and miss bases.
#include "vernier_pilot.hpp"
#include <cstdio>
#include <fstream>
#include <iostream>
#include <random>
#include <sstream>
using Spots = std::vector<std::vector<std::string>>;
static Spots load(const std::string& p) {
    std::ifstream f(p); std::string l; Spots s;
    while (std::getline(f, l)) {
        std::vector<std::string> v; std::stringstream q(l); std::string x; while (std::getline(q, x, '\t')) v.push_back(x);
        if (!l.empty() && l.back() == '\t') v.push_back("");
        if (s.empty()) s.resize(v.size());
        if (v.size() == s.size()) for (size_t i = 0; i < v.size(); ++i) s[i].push_back(v[i]);
    }
    return s;
}
int main(int argc, char** argv) {
    for (int a = 1; a < argc; ++a) { const Spots s = load(argv[a]); const auto o = vernier::read_pilot(s, 4); std::cout << argv[a] << " " << (s.empty() ? 0 : s[0].size()) << " " << o.json().substr(0, 160) << "\n"; }
    std::mt19937 g(7); auto base = [&](const char* of) { return of[g() % std::char_traits<char>::length(of)]; };
    auto seq = [&](int n, const char* of = "ACGT") { std::string s; for (int i = 0; i < n; ++i) s += base(of); return s; };
    int odd = 0;
    for (int n : {0, 1, 2, 3, 19, 101, 1500}) for (int m : {0, 1, 2, 3, 5}) for (int kind = 0; kind < 9; ++kind) {
        Spots s(static_cast<size_t>(m));
        for (int i = 0; i < n; ++i) for (int k = 0; k < m; ++k) {
            std::string x;
            switch (kind) {
                case 0: x = seq(k ? 91 : 28); break;
                case 1: x = std::string(size_t(k ? 91 : 28), 'N'); break;
                case 2: x = std::string(size_t(k ? 91 : 28), 'A'); break;
                case 3: x = seq(int(g() % 160)); break;                                              // every length, also none
                case 4: x = seq(1); break;
                case 5: x = seq(k ? 300 : 200, "ACGTN"); break;
                case 6: x = seq(4, "AC") + (k ? seq(91) : "GATTACAGATTACA" + seq(12)); break;
                case 7: x = seq(int(g() % 5)) + "GAGTGATTGCTTGTGACGCC" + seq(14); break;             // a linker that lies at five places
                default: x = "acgtnACGTN.-*" + seq(20, "acgtRYK.");
            }
            s[size_t(k)].push_back(x);
        }
        const auto o = vernier::read_pilot(s, 1 + int(g() % 4)); odd += !o.name.empty();
    }
    std::cout << "odd inputs done, named " << odd << "\n";
    // two versions of a linker, bases lost and gained: fitted, saved, read back, and used on every read and on scraps of them
    const std::string l1[2] = {seq(30), seq(30)}, l2 = seq(22);
    std::vector<std::vector<std::string>> w(3, std::vector<std::string>(48));
    for (auto& x : w) for (auto& s : x) s = seq(8);
    std::vector<std::string> tx(100); for (auto& s : tx) s = seq(400);
    Spots s(2);
    for (int i = 0; i < 6000; ++i) {
        const int c = int(g() % 200);
        std::string r = seq(10) + w[0][size_t(c * 7 % 48)] + l1[i % 2] + w[1][size_t(c * 5 % 48)] + l2 + w[2][size_t(c % 48)];
        if (i % 17 == 0) r.erase(25, 1);
        if (i % 23 == 0) r.insert(50, 1, 'G');
        s[0].push_back(r); s[1].push_back(tx[g() % 100].substr(g() % 300, 90));
    }
    const auto o = vernier::read_pilot(s, 3);
    vernier::LinkedLayout l, again;
    if (o.name.size() != 3 || !l.parse(o.linked) || !again.fit(s[0], l.frame(s[0]), 3) || !l.parse(again.dump())) { std::cout << "split pool failed\n"; return 1; }
    vernier::LinkedLayout::Work k; std::vector<uint8_t> buf; int well[16], u0, u1, told = 0;
    for (const auto& r : s[0]) { told += l.decode(r.data(), int(r.size()), k, buf, well, u0, u1); for (int n : {0, 1, 7, 40}) l.decode(r.data() + 3, n, k, buf, well, u0, u1); }
    std::cout << "split pool done, " << told << " of 6000 follow the template\n";
    { vernier::LinkedLayout default_m1; vernier::LinkedLayout::Work mw; std::vector<uint8_t> mbuf; int mwell[4]{}; int mu0 = 0, mu1 = 0; if (default_m1.decode("ACGTACGT", 8, mw, mbuf, mwell, mu0, mu1)) return 1; }
    return told < 5700;
}
