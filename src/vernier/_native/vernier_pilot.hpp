// vernier_pilot.hpp - from a pilot of whole spots to what the mapper needs: which reads of a spot name the cell and the
// molecule, where, and which read is the transcript's.
#pragma once
#include "vernier_layout.hpp"
#include "vernier_linked.hpp"
#include <cstdio>

namespace vernier {

constexpr int TAG = 30;  // an oligo read in place of a transcript (antibody tag, guide) has fewer bases of its own

struct PilotLayout {
    struct Piece {
        int seg, width;
    };
    std::vector<Piece>
        tech;  // the reads that name cell and molecule, joined in this order; each but the last is cut or filled to `width` bases
    int insert = -1;  // the transcript's read
    std::vector<std::pair<int, int>> name;  // columns of the joined read, or of the template if there is one
    std::pair<int, int> index{0, 0};
    std::string linked;  // template of reads whose parts are held by linkers
    double placed = 1;  // share of the pilot's reads whose parts are all told by it
    bool tags = false;  // of the inserts seen more than once most are one short oligo each
    double sure = 0, cells = 0, saved = 0, found = 0, in_place = 0;
    int free = 0;  // see layout::Reading
    size_t spots = 0;    // how many it was read from
    int insert_len = 0;  // median length of the transcript's read
    std::string bases;  // what each column holds, see layout::Reading

    // The two reads a spot of an archive is handed on as, in the order of their first segments: "0:8,2:0|3:0", see SraLayout.
    std::string reads() const {
        std::string t;
        for (const Piece& p : tech) t += (t.empty() ? "" : ",") + std::to_string(p.seg) + ":" + std::to_string(p.width);
        const std::string i = std::to_string(insert) + ":0";
        return tech.empty() ? "" : tech_first() ? t + "|" + i : i + "|" + t;
    }
    bool tech_first() const {
        return std::any_of(tech.begin(), tech.end(), [&](const Piece& p) { return p.seg < insert; });
    }
    std::string json() const {
        std::string o = "{\"named\":";
        char b[64];
        auto num = [&](const char* k, double v) {
            std::snprintf(b, sizeof b, ",\"%s\":%.6g", k, v);
            o += b;
        };
        auto span = [&](std::pair<int, int> p) {
            std::snprintf(b, sizeof b, "[%d,%d]", p.first, p.second);
            o += b;
        };
        o += name.empty() ? "false" : "true";
        o += ",\"segments\":[";
        for (size_t k = 0; k < tech.size(); ++k) {
            if (k) o += ',';
            span({tech[k].seg, tech[k].width});
        }
        o += "],\"reads\":\"" + reads() + "\",\"first\":" + (tech_first() ? "true" : "false") + ",\"name\":[";
        for (size_t k = 0; k < name.size(); ++k) {
            if (k) o += ',';
            span(name[k]);
        }
        o += "],\"index\":";
        if (index.second > index.first)
            span(index);
        else
            o += "null";
        num("insert", insert);
        num("confidence", sure);
        num("cells", cells);
        num("saved", saved);
        num("pieces", found);
        num("in_place", in_place);
        num("free", free);
        num("spots", double(spots));
        num("insert_len", insert_len);
        num("placed", placed);
        o += tags ? ",\"tags\":true" : ",\"tags\":false";
        return o + ",\"bases\":\"" + bases + "\",\"linked\":\"" + linked + "\"}";
    }
};

// spots: by read of the spot (all of the same number), the bases of every spot.
inline PilotLayout read_pilot(const std::vector<std::vector<std::string>>& spots, int nt, bool cut = false) {
    using namespace layout;
    PilotLayout o;
    const size_t m = spots.size();
    std::vector<int> length;
    if (m < 2 || spots[0].empty()) return o;
    // Whole spots only.
    std::vector<size_t> whole;
    for (size_t i = 0; i < spots[0].size(); ++i)
        if (std::none_of(spots.begin(), spots.end(), [&](const auto& s) { return s[i].empty(); })) whole.push_back(i);
    const size_t n = whole.size();
    if (n < 2) return o;
    std::vector<Segment> S(m);
    for (size_t s = 0; s < m; ++s) {
        std::vector<int> l;
        for (size_t i : whole) l.push_back(int(spots[s][i].size()));
        std::sort(l.begin(), l.end());
        length.push_back(l[n / 2]);
        S[s].n = int64_t(n);
        S[s].L = std::min(WIDTH, l[(n - 1) * 9 / 10]);
        S[s].x.assign(n * size_t(S[s].L), END);
        for (size_t i = 0; i < n; ++i) {
            const std::string& r = spots[s][whole[i]];
            for (int j = 0; j < S[s].L && j < int(r.size()); ++j) {
                const uint8_t c = LinkedLayout::code(r[size_t(j)]);
                S[s].x[size_t(j) * n + i] = c < 4 ? c : uint8_t(NONE);
            }
        }
    }
    PacketTeam team(nt, true);
    struct TeamGuard {
        PacketTeam* prev;
        explicit TeamGuard(PacketTeam* t) : prev(layout::current_team()) { layout::current_team() = t; }
        ~TeamGuard() { layout::current_team() = prev; }
    } guard(&team);
    Layout r = read_library(S, length, cut);
    o.insert = r.insert;
    o.spots = n;
    o.insert_len = r.insert < 0 ? 0 : length[size_t(r.insert)];
    o.sure = r.sure;
    o.cells = r.cells;
    o.saved = r.saved / LN2;
    o.found = r.found;
    o.in_place = r.in_place;
    o.free = r.free;
    o.tags = r.in_place > 0.5 && r.free < TAG;
    if (r.name.empty()) return o;
    // The reads that name something, one after another; one whose spots were moved goes last, so that no other read moves with it.
    std::vector<int> order;
    for (size_t s = 0; s < m; ++s)
        if (int(s) == r.index[0] || std::any_of(r.name.begin(), r.name.end(), [&](const auto& b) { return b[0] == int(s); }))
            order.push_back(int(s));
    std::stable_partition(order.begin(), order.end(), [&](int s) { return r.reads[size_t(s)].shift.empty(); });
    // Concatenated single-HMM decoding supports phasing stagger on at most the final technical segment.
    for (size_t k = 0; k + 1 < order.size(); ++k)
        if (!r.reads[size_t(order[k])].shift.empty()) return o;
    std::vector<int> at(m, 0);
    int width = 0;
    for (int s : order) {
        o.tech.push_back({s, s == order.back() ? 0 : S[size_t(s)].L});
        at[size_t(s)] = width;
        width += r.reads[size_t(s)].L;
        o.bases += r.bases[size_t(s)];
    }
    for (int s : order)
        for (const auto& b : r.name)
            if (b[0] == s) {
                const std::pair<int, int> p{at[size_t(s)] + b[1], at[size_t(s)] + b[2]};
                if (!o.name.empty() && o.name.back().second == p.first)
                    o.name.back().second = p.second;
                else
                    o.name.push_back(p);
            }
    if (r.index[0] >= 0) o.index = {at[size_t(r.index[0])] + r.index[1], at[size_t(r.index[0])] + r.index[2]};
    // Linkers in front of the last part, or beside parts that begin early or late, tell where each part lies.
    int end = std::max(o.name.back().second, o.index.second);
    std::vector<uint8_t> cls(size_t(width), 3);
    for (int j = 0; j < width; ++j)
        if (std::strchr("ACGT|^", o.bases[size_t(j)])) cls[size_t(j)] = 0;
    for (int j = o.index.first; j < o.index.second; ++j) cls[size_t(j)] = 2;
    for (auto [a, b] : o.name)
        for (int j = a; j < b; ++j) cls[size_t(j)] = 1;
    int raw_w = 0;
    for (int s : order) raw_w += S[size_t(s)].L;
    auto clamp_spans = [&](int lim) {
        for (auto& p : o.name) {
            p.first = std::max(0, std::min(p.first, lim));
            p.second = std::max(p.first, std::min(p.second, lim));
        }
        o.name.erase(std::remove_if(o.name.begin(), o.name.end(), [](const auto& p) { return p.second <= p.first; }), o.name.end());
        if (o.index.second > o.index.first) {
            o.index.first = std::max(0, std::min(o.index.first, lim));
            o.index.second = std::max(o.index.first, std::min(o.index.second, lim));
            if (o.index.second <= o.index.first) o.index = {0, 0};
        }
    };
    const bool held = r.moved() || std::count(cls.begin(), cls.begin() + end, uint8_t(0)) > 0;
    if (!held) {
        clamp_spans(raw_w);
        return o;
    }
    while (end < width && cls[size_t(end)] == 0) ++end;
    LinkedLayout::Frame f;
    f.parts = o.name;
    f.ua = o.index.first;
    f.ub = o.index.second;
    f.cls.assign(cls.begin(), cls.begin() + end);
    std::vector<std::string> joined(r.spots.size());
    for (size_t i = 0; i < joined.size(); ++i)
        for (size_t k = 0; k < order.size(); ++k) {
            std::string x = spots[size_t(order[k])][whole[r.spots[i]]];
            if (k + 1 < order.size()) x.resize(size_t(o.tech[k].width), 'N');
            joined[i] += x;
        }
    // What each column holds, given the base before: the last read may have been moved.
    f.count.assign(size_t(end), {});
    const int last = at[size_t(order.back())];
    const auto& shift = r.reads[size_t(order.back())].shift;
    for (size_t i = 0; i < joined.size(); ++i) {
        const std::string& x = joined[i];
        const int d = shift.empty() ? 0 : shift[i];
        f.shift[d] += 1;
        for (int j = 0; j < end; ++j) {
            const int q = j < last ? j : j - d;
            if (q >= int(x.size()) || (j >= last && q < last)) continue;
            const uint8_t c = LinkedLayout::code(x[size_t(q)]), before = q > 0 ? LinkedLayout::code(x[size_t(q - 1)]) : uint8_t(4);
            if (c < 4) f.count[size_t(j)][size_t(5 * before + c)] += 1;
        }
    }
    LinkedLayout l;
    bool ok_fit = l.fit(joined, f, nt);
    bool has_internal_mix = false;
    if (o.tech.size() == 1 && o.name.size() >= 2) {
        const int lo = std::min(std::max(0, o.name.front().first), 4);
        const int hi = std::min(int(o.bases.size()), o.name.back().second);
        for (int j = lo; j < hi; ++j) if (o.bases[size_t(j)] == '|') { has_internal_mix = true; break; }
    }
    if (o.tech.size() == 1 && o.name.size() >= 2 && (has_internal_mix || !ok_fit || l.told < NEARLY)) {
        LinkedLayout lm;
        if (lm.fit_mixture(joined, nt) && lm.parts.size() >= 2 && lm.ub > lm.ua) {
            l = std::move(lm);
            ok_fit = true;
            o.name.clear();
            for (const auto& pt : l.parts) o.name.push_back({pt.a, pt.b});
            o.index = {l.ua, l.ub};
        }
    }
    if (ok_fit && l.told >= HALF) {
        if (!l.parts.empty()) {
            o.name.clear();
            for (const auto& pt_l : l.parts) o.name.push_back({pt_l.a, pt_l.b});
            if (l.ub > l.ua) o.index = {l.ua, l.ub};
        }
        o.linked = l.dump();
        o.placed = l.told;
        int max_jl = raw_w;
        for (const auto& js : joined) max_jl = std::max(max_jl, int(js.size()));
        clamp_spans(max_jl);
    } else if (r.moved()) {
        // Phantom stagger produced an unplaced/degenerate linked fit (e.g. placed == 0.0 on 4dom_20x4):
        // drop the invalid moved layout and fall back cleanly to unmoved fixed-position discovery!
        Layout r0 = read_as(S, r.insert, /*in_step=*/true);
        if (!r0.name.empty()) {
            o.name.clear(); o.tech.clear(); o.index = {0, 0}; o.bases.clear(); o.linked.clear(); o.placed = 1.0;
            o.insert = r0.insert; o.insert_len = r0.insert < 0 ? 0 : length[size_t(r0.insert)];
            o.sure = r0.sure; o.cells = r0.cells; o.saved = r0.saved / LN2;
            o.found = r0.found; o.in_place = r0.in_place; o.free = r0.free;
            o.tags = r0.in_place > 0.5 && r0.free < TAG;
            std::vector<int> ord0;
            for (size_t s = 0; s < m; ++s)
                if (int(s) == r0.index[0] || std::any_of(r0.name.begin(), r0.name.end(), [&](const auto& b) { return b[0] == int(s); }))
                    ord0.push_back(int(s));
            std::vector<int> at0(m, 0);
            int w0 = 0;
            for (int s : ord0) {
                o.tech.push_back({s, s == ord0.back() ? 0 : S[size_t(s)].L});
                at0[size_t(s)] = w0;
                w0 += r0.reads[size_t(s)].L;
                o.bases += r0.bases[size_t(s)];
            }
            for (int s : ord0)
                for (const auto& b : r0.name)
                    if (b[0] == s) {
                        const std::pair<int, int> p{at0[size_t(s)] + b[1], at0[size_t(s)] + b[2]};
                        if (!o.name.empty() && o.name.back().second == p.first) o.name.back().second = p.second;
                        else o.name.push_back(p);
                    }
            if (r0.index[0] >= 0) o.index = {at0[size_t(r0.index[0])] + r0.index[1], at0[size_t(r0.index[0])] + r0.index[2]};
            clamp_spans(w0);
        } else {
            o.name.clear();
            o.tech.clear();
            o.index = {0, 0};
        }
    } else {
        clamp_spans(raw_w);
    }
    return o;
}

}  // namespace vernier
