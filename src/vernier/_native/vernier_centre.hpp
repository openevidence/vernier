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
};
} // namespace vernier
