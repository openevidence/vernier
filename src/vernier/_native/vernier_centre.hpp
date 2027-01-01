#pragma once
#include <array>
#include <algorithm>
#include <bit>
#include <cstdint>
#include <vector>
#include <memory>
#include <cstring>
#include <stdexcept>

namespace vernier {
// The central 8-mer has to beat four competitors on each side. The left four
// tests only look at the left flank, the right four at the right. Thus all
// valid 16-mers with this centre form a Cartesian product of two small lists.
class CentreRanks {
    struct Centre { uint32_t base; uint16_t mirror, width; };
    std::vector<Centre> frame;
    std::vector<uint8_t> left;
    std::vector<uint16_t> rank;
    uint32_t total = 0;
public:
    static inline uint32_t reverse_pairs(uint32_t x) {
        x = __builtin_bswap32(x);
        x = ((x & 0x33333333U) << 2) | ((x >> 2) & 0x33333333U);
        return ((x & 0x0F0F0F0FU) << 4) | ((x >> 4) & 0x0F0F0F0FU);
    }
    CentreRanks() : frame(65536), left(1U<<24), rank(65536) {
        std::vector<std::pair<uint64_t, uint16_t>> ordered;
        ordered.reserve(rank.size());
        for (uint32_t i=0;i<rank.size();++i) {
            uint16_t v=uint16_t(reverse_pairs(i)>>16), r=uint16_t(i^65535U);
            ordered.emplace_back(mix64(std::min(v,r)), i);
            frame[i].mirror=uint16_t(~v);
        }
        std::sort(ordered.begin(),ordered.end());
        uint16_t index=0;
        for(size_t j=0;j<ordered.size();++j){
            if(j && ordered[j-1].first!=ordered[j].first)++index;
            rank[ordered[j].second]=index;
        }
        std::array<unsigned,65536> size{};
        for(uint32_t c=0;c<rank.size();++c) {
            for(uint32_t l=0;l<256;++l) {
                uint32_t x=(c<<8)|l;
                bool ok=true;
                for(int j=0;j<4;++j)ok &= rank[uint16_t(x>>(2*j))] > rank[c];
                if(ok)left[x]=uint8_t(size[c]++);
            }
        }
        for(uint32_t c=0;c<rank.size();++c) {
            uint32_t r=frame[c].mirror;
            if(c<=r){
                frame[c].base=frame[r].base=total;
                frame[c].width=frame[r].width=uint16_t(size[r]);
                total+=size[c]*size[r]; // a palindromic centre leaves half its rectangle unused
            }
        }
    }
    // Visit one representative per strand orbit. The left-hand ordering
    // at the reflected centre is exactly the right-hand ordering here.
    // A symmetric centre pairs two different flanks; the equal ones
    // are full reverse-complement palindromes and never a seed.
    template<class Emit> void orbits(uint32_t c,Emit emit)const{
        const uint32_t other=frame[c].mirror;
        if(c>other)return;
        auto list=[&](uint32_t mid,uint8_t* output){
            uint32_t n=0;
            for(uint32_t i=0;i<256;++i){
                const uint32_t w=(mid<<8)|i;bool valid=true;
                for(unsigned j=0;j<4;++j)valid&=rank[uint16_t(w>>(2*j))]>rank[mid];
                if(valid)output[n++]=uint8_t(i);
            }
            return n;
        };
        uint8_t l[256],r[256];const uint32_t n=list(c,l),m=list(other,r);
        for(uint32_t i=0;i<n;++i){
            const uint32_t start=frame[c].base+i*m;
            for(uint32_t j=(c==other?i+1:0);j<m;++j){
                const uint32_t raw=(c<<8)|l[i]|(reverse_pairs(~uint32_t(r[j]))&0xff000000U);
                emit(start+j,raw);
            }
        }
    }
    uint32_t size() const { return total; }
    // Low pair first, known valid. The two mirror words have the same id.
    inline uint32_t id(uint32_t w) const {
        uint32_t c=(w>>8)&65535U, r=frame[c].mirror;
        uint32_t a=left[w&0xffffff], b=left[(r<<8)|uint8_t(~reverse_pairs(w))];
        if (c>r || (c==r && a>b)) std::swap(a,b);
        return frame[c].base + a*frame[c].width+b;
    }
    inline bool valid(uint32_t w) const {
        uint16_t v=rank[uint16_t(w>>8)];
        for(int i=0;i<9;++i) if(i!=4 && v>=rank[uint16_t(w>>(i*2))]) return false;
        return w!=~reverse_pairs(w);
    }
private:
    static inline uint32_t word(const uint8_t* data,uint64_t p) {
        uint64_t w; std::memcpy(&w,data+(p>>2),sizeof(w));
        return uint32_t(w>>(2*(p&3U)));
    }
    static constexpr unsigned STEP=2048;
#if VERNIER_HAS_X86_SIMD
    __attribute__((target("avx2"))) static inline void winners(const uint16_t* h,unsigned n,uint32_t* mask) {
        for(unsigned j=0;j<n;j+=32){
            __m256i ans[2];
            for(unsigned b=0;b<2;++b) {
                auto at=[&](unsigned s) __attribute__((target("avx2"),always_inline)) { return _mm256_loadu_si256(reinterpret_cast<const __m256i*>(h+j+b*16+s)); };
                auto l=_mm256_min_epu16(_mm256_min_epu16(at(0),at(1)),_mm256_min_epu16(at(2),at(3)));
                auto r=_mm256_min_epu16(_mm256_min_epu16(at(5),at(6)),_mm256_min_epu16(at(7),at(8)));
                auto x=_mm256_min_epu16(l,r);
                ans[b]=_mm256_cmpeq_epi16(_mm256_min_epu16(at(4),x),x);
            }
            *mask++=~unsigned(_mm256_movemask_epi8(_mm256_permute4x64_epi64(_mm256_packs_epi16(ans[0],ans[1]),0xd8)));
        }
    }
#endif
public:
    // [begin,end) contains only in-contig, N-free starts. As in PackedGenome,
    // bits are little-endian with two zero padding words at the end.
    template<class Emit>
    void visit(const uint64_t* words, uint64_t begin, uint64_t end, Emit emit) const {
        const uint8_t* data=reinterpret_cast<const uint8_t*>(words);
        alignas(64) uint16_t hashes[STEP+40]{};
        alignas(64) uint32_t bits[STEP/32];
        for (uint64_t lo=begin;lo<end;lo+=STEP) {
            const unsigned n=unsigned(std::min<uint64_t>(STEP,end-lo));
            for(unsigned j=0;j<n+8;j+=8){
                const uint32_t w=word(data,lo+j);
                for(unsigned z=0;z<8;++z) hashes[j+z]=rank[uint16_t(w>>(2*z))];
            }
#if VERNIER_HAS_X86_SIMD
            if(cpu_has_avx2()) winners(hashes,n,bits);
            else
#endif
            {
                std::fill_n(bits,(n+31)/32,0U);
                for(unsigned j=0;j<n;++j){
                    uint16_t v=hashes[j+4];bool ok=true;
                    for(unsigned k=0;k<9;++k)if(k!=4 && hashes[j+k]<=v) ok=false;
                    bits[j>>5]|=uint32_t(ok)<<(j&31U);
                }
            }
            if(n&31U)bits[n>>5]&=(1U<<(n&31U))-1;
            for(unsigned j=0;j<n;j+=32){
                for(uint32_t use=bits[j>>5];use;use &= use-1){
                    const uint64_t p=lo+j+std::countr_zero(use);
                    const uint32_t w=word(data,p);
                    if(w!=~reverse_pairs(w)) emit(w,p);
                }
            }
        }
    }
    struct Span { uint64_t lo,hi; };
    template<class G> static std::vector<Span> intervals(const G& g,uint64_t tile) {
        std::vector<Span> out;
        auto split=[&](uint64_t lo,uint64_t hi){
            if(hi<lo+16)return;
            const uint64_t stop=hi-15;
            while(lo<stop){out.push_back({lo,std::min(lo+tile,stop)});lo+=tile;}
        };
        for(const auto& chr:g.chroms){
            uint64_t lo=chr.offset, hi=lo+chr.length;
            auto it=std::lower_bound(g.n_runs.begin(),g.n_runs.end(),lo,[](const auto& iv,uint64_t p){return iv.second<=p;});
            for(;it!=g.n_runs.end() && it->first<hi;++it){split(lo,it->first);lo=it->second;}
            split(lo,hi);
        }
        return out;
    }
    static inline uint32_t msb_to_raw(uint64_t km) { return reverse_pairs(uint32_t(km)); }
    static inline uint64_t raw_to_msb(uint32_t raw) { return reverse_pairs(raw); }
    static inline uint64_t rc_msb(uint32_t raw) { return uint32_t(~raw); }
};

// Centered (k=17, s=9, t=4) open syncmer rank bijection for > 4.29 Gb genomes (4.29 Gb .. 17.18 Gb).
// Central 9-mer has 4^9 = 262,144 states; 4-bp flanks have 256 states. Since 9 and 17 are odd,
// neither central 9-mers nor 17-mers can ever be reverse-complement palindromes.
class CentreRanks17 {
    static constexpr uint32_t NS = 1U << 18;
    static constexpr uint32_t NS_MASK = NS - 1U;
    static constexpr uint64_t KMASK = (1ULL << 34) - 1ULL;
    struct Centre { uint32_t base; uint32_t mirror; uint16_t width; };
    std::vector<Centre> frame;
    std::vector<uint8_t> left;
    std::vector<uint32_t> rank;
    uint32_t total = 0;
public:
    static inline uint64_t reverse_pairs64(uint64_t x) {
        x = __builtin_bswap64(x);
        x = ((x & 0x3333333333333333ULL) << 2) | ((x >> 2) & 0x3333333333333333ULL);
        return ((x & 0x0F0F0F0F0F0F0F0FULL) << 4) | ((x >> 4) & 0x0F0F0F0F0F0F0F0FULL);
    }
    static inline uint64_t msb_to_raw(uint64_t km) { return reverse_pairs64(km & KMASK) >> 30; }
    static inline uint64_t raw_to_msb(uint64_t raw) { return reverse_pairs64(raw & KMASK) >> 30; }
    static inline uint64_t rc_msb(uint64_t raw) { return (~raw) & KMASK; }
    static inline uint64_t rc_raw(uint64_t raw) { return (~reverse_pairs64(raw & KMASK)) >> 30; }

    explicit CentreRanks17(int nt) : frame(NS), left(1U << 26), rank(NS) {
        std::vector<std::pair<uint64_t, uint32_t>> ordered;
        ordered.reserve(NS);
        for (uint32_t i = 0; i < NS; ++i) {
            uint32_t v = uint32_t(reverse_pairs64(i) >> 46);
            uint32_t r = i ^ NS_MASK;
            ordered.emplace_back(mix64(std::min(v, r)), i);
            frame[i].mirror = (~v) & NS_MASK;
        }
        std::sort(ordered.begin(), ordered.end());
        uint32_t idx = 0;
        for (size_t j = 0; j < ordered.size(); ++j) {
            if (j && ordered[j - 1].first != ordered[j].first) ++idx;
            rank[ordered[j].second] = idx;
        }
        std::vector<uint16_t> sz(NS, 0);
        (void)nt;
        #pragma omp parallel for num_threads(nt) schedule(static)
        for (uint32_t c = 0; c < NS; ++c) {
            for (uint32_t l = 0; l < 256U; ++l) {
                uint32_t x = (c << 8) | l;
                bool ok = true;
                for (int j = 0; j < 4; ++j) ok &= rank[(x >> (2 * j)) & NS_MASK] > rank[c];
                if (ok) left[x] = uint8_t(sz[c]++);
            }
        }
        for (uint32_t c = 0; c < NS; ++c) {
            uint32_t r = frame[c].mirror;
            if (c < r) {
                frame[c].base = frame[r].base = total;
                frame[c].width = frame[r].width = sz[r];
                total += uint32_t(sz[c]) * uint32_t(sz[r]);
            }
        }
    }
    uint32_t size() const { return total; }
    static constexpr uint32_t num_centres() { return NS; }

    template<class Emit> void orbits(uint32_t c, Emit emit) const {
        const uint32_t other = frame[c].mirror;
        if (c >= other) return;
        auto list = [&](uint32_t mid, uint8_t* output) {
            uint32_t n = 0;
            for (uint32_t i = 0; i < 256U; ++i) {
                const uint32_t w = (mid << 8) | i;
                bool ok = true;
                for (unsigned j = 0; j < 4; ++j) ok &= rank[(w >> (2 * j)) & NS_MASK] > rank[mid];
                if (ok) output[n++] = uint8_t(i);
            }
            return n;
        };
        uint8_t l[256], r[256];
        const uint32_t n = list(c, l), m = list(other, r);
        for (uint32_t i = 0; i < n; ++i) {
            const uint32_t start = frame[c].base + i * m;
            for (uint32_t j = 0; j < m; ++j) {
                const uint32_t rf = (~CentreRanks::reverse_pairs(uint32_t(r[j]))) >> 24;
                const uint64_t raw = (uint64_t(c) << 8) | uint64_t(l[i]) | (uint64_t(rf) << 26);
                emit(start + j, raw);
            }
        }
    }

    inline uint32_t id(uint64_t raw) const {
        uint32_t c = uint32_t((raw >> 8) & NS_MASK);
        uint32_t r = frame[c].mirror;
        uint32_t a = left[uint32_t(raw & 0x3FFFFFFULL)];
        uint32_t rf_rc = uint32_t(rc_raw(raw) & 0xFFULL);
        uint32_t b = left[(r << 8) | rf_rc];
        if (c > r) std::swap(a, b);
        return frame[c].base + a * frame[c].width + b;
    }

    inline bool valid(uint64_t raw) const {
        uint32_t v = rank[uint32_t((raw >> 8) & NS_MASK)];
        for (int i = 0; i < 9; ++i) {
            if (i != 4 && v >= rank[uint32_t((raw >> (i * 2)) & NS_MASK)]) return false;
        }
        return true;
    }

private:
    static constexpr unsigned STEP = 2048;
    static inline uint64_t word34(const uint8_t* data, uint64_t p) {
        uint64_t w;
        std::memcpy(&w, data + (p >> 2), sizeof(w));
        return (w >> (2 * (p & 3ULL))) & KMASK;
    }
#if VERNIER_HAS_X86_SIMD
    __attribute__((target("avx2"))) static inline void winners17(const uint32_t* h, unsigned n, uint32_t* mask_out) {
        unsigned j = 0;
        for (; j + 8 <= n; j += 8) {
            const uint32_t* p = h + j + 4;
            __m256i center = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(p));
            __m256i nb = _mm256_set1_epi32(-1);
            for (int d = 1; d <= 4; ++d) {
                __m256i a = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(p - d));
                __m256i b = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(p + d));
                nb = _mm256_min_epu32(nb, _mm256_min_epu32(a, b));
            }
            __m256i mn = _mm256_min_epu32(center, nb);
            __m256i le = _mm256_cmpeq_epi32(mn, center);
            __m256i eq = _mm256_cmpeq_epi32(center, nb);
            __m256i strict_lt = _mm256_andnot_si256(eq, le);
            unsigned bits = unsigned(_mm256_movemask_ps(_mm256_castsi256_ps(strict_lt))) & 0xFFU;
            mask_out[j >> 5] |= bits << (j & 31U);
        }
        for (; j < n; ++j) {
            uint32_t v = h[j + 4];
            bool ok = true;
            for (unsigned k = 0; k < 9; ++k) if (k != 4 && h[j + k] <= v) ok = false;
            if (ok) mask_out[j >> 5] |= uint32_t(ok) << (j & 31U);
        }
    }
#endif
public:
    template<class Emit>
    void visit(const uint64_t* words, uint64_t begin, uint64_t end, Emit emit) const {
        const uint8_t* data = reinterpret_cast<const uint8_t*>(words);
        alignas(64) uint32_t hashes[STEP + 40]{};
        alignas(64) uint32_t bits[STEP / 32 + 2];
        for (uint64_t lo = begin; lo < end; lo += STEP) {
            const unsigned n = unsigned(std::min<uint64_t>(STEP, end - lo));
            for (unsigned j = 0; j < n + 8; ++j) {
                uint64_t w;
                std::memcpy(&w, data + ((lo + j) >> 2), sizeof(w));
                hashes[j] = rank[uint32_t((w >> (2 * ((lo + j) & 3ULL))) & NS_MASK)];
            }
            std::fill_n(bits, (n + 31) / 32 + 1, 0U);
#if VERNIER_HAS_X86_SIMD
            if (cpu_has_avx2()) winners17(hashes, n, bits);
            else
#endif
            {
                for (unsigned j = 0; j < n; ++j) {
                    uint32_t v = hashes[j + 4];
                    bool ok = true;
                    for (unsigned k = 0; k < 9; ++k) if (k != 4 && hashes[j + k] <= v) ok = false;
                    bits[j >> 5] |= uint32_t(ok) << (j & 31U);
                }
            }
            if (n & 31U) bits[n >> 5] &= (1U << (n & 31U)) - 1U;
            for (unsigned j = 0; j < n; j += 32) {
                for (uint32_t use = bits[j >> 5]; use; use &= use - 1U) {
                    const uint64_t p = lo + j + std::countr_zero(use);
                    emit(word34(data, p), p);
                }
            }
        }
    }

    using Span = CentreRanks::Span;
    template<class G> static std::vector<Span> intervals(const G& g, uint64_t tile) {
        std::vector<Span> out;
        auto split = [&](uint64_t lo, uint64_t hi) {
            if (hi < lo + 17) return;
            const uint64_t stop = hi - 16;
            while (lo < stop) { out.push_back({lo, std::min(lo + tile, stop)}); lo += tile; }
        };
        for (const auto& chr : g.chroms) {
            uint64_t lo = chr.offset, hi = lo + chr.length;
            auto it = std::lower_bound(g.n_runs.begin(), g.n_runs.end(), lo, [](const auto& iv, uint64_t p) { return iv.second <= p; });
            for (; it != g.n_runs.end() && it->first < hi; ++it) { split(lo, it->first); lo = it->second; }
            split(lo, hi);
        }
        return out;
    }
};
} // namespace vernier

