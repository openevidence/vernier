#pragma once
#include "vernier_centre.hpp"
#include <algorithm>
#include <array>
#include <numeric>
#include <vector>
#include <atomic>

namespace vernier::index_stream {
struct ReachablePairs {
    using U=uint32_t; using O=uint64_t;
    // Every ordinary occurrence increments n_gen_anc, including a hit
    // whose extension was redundant. The two ordinates of a queried pair
    // can therefore contribute at most this limit minus one. Keep a
    // saturating frequency per *strand*, never a combined copy count.
    static constexpr U limit=8;
    std::vector<O> keys;
    std::vector<U> starts,positions,directory;
    unsigned shift=0;
    static U reverse(U x){return ~CentreRanks::reverse_pairs(x);}
    template<class Index> void append(const Index& ref,size_t i){
        keys.push_back(ref.l2_keys[i]);starts.push_back(U(positions.size()));
        for(size_t a=ref.l2_off[i];a<ref.l2_off[i+1];++a)positions.push_back(U(ref.l2_vals[a]));
    }
    template<class Index>void build(const Index& idx,const CentreRanks& ranks,int nt){
        nt=std::max(1,nt);
        const size_t n=idx.l2_keys.size();
        // On small references the entire pair table is smaller than even
        // one rank-domain bit set. Storing it verbatim is also always exact.
        if(12*n+4*idx.l2_vals.size()<(ranks.size()+7)/8){
            for(size_t i=0;i<n;++i)append(idx,i);
            starts.push_back(U(positions.size()));return;
        }
        const auto& g=idx.genome;
        auto rank=[&](U x){return size_t(ranks.id(CentreRanks::reverse_pairs(x)))*2+(x>reverse(x));};
        auto valid=[&](U x){return ranks.valid(CentreRanks::reverse_pairs(x));};
        std::vector<uint8_t> frequency(2ULL*ranks.size());
        #pragma omp parallel for num_threads(nt) schedule(static)
        for(size_t i=0;i<idx.fp_arr.size();++i){
            const U p=idx.post_off[i],m=idx.post_off[i+1]-p;
            U x=U(g.get_kmer(idx.postings32[p],16));
            frequency[rank(x)]=uint8_t(std::min(m,limit));
        }
        // The last mix64 is a bijection (odd multipliers, xor-shifts,
        // addition). Equality before it is x XOR mix64(y) = middle. For
        // each y only middles sharing the upper 32 bits can match. Every
        // eligible 16-mer is visited, not only those found in the genome:
        // a pair tag may coincide with a completely different input pair.
        const unsigned bits=std::min(32U,unsigned(std::bit_width(n-1)));
        const size_t buckets=size_t(1)<<bits;
        std::vector<O> middle(n),by_prefix(n);
        std::vector<U> offsets(buckets+1);
        std::atomic<bool> invalid{false};
        #pragma omp parallel for num_threads(nt) schedule(static)
        for(size_t i=0;i<n;++i){
            U p=U(idx.l2_vals[idx.l2_off[i]]),x=U(g.get_kmer(p,16));bool found=false;
            for(O q=O(p)+8;q<=O(p)+48&&q+16<=g.total_len;++q){
                U y=U(g.get_kmer(q,16));O v=x^mix64(y);
                if(mix64(v)==idx.l2_keys[i]){middle[i]=v;found=true;break;}
            }
            if(!found)invalid.store(true,std::memory_order_relaxed);
        }
        if(invalid)throw std::runtime_error("Unresolvable paired location");
        for(O v:middle)++offsets[v>>(64-bits)];
        std::partial_sum(offsets.begin(),offsets.end(),offsets.begin());
        for(O v:middle)by_prefix[--offsets[v>>(64-bits)]]=v;
        std::vector<O>().swap(middle);
        std::vector<std::vector<O>> slots(static_cast<size_t>(nt));
        #pragma omp parallel for num_threads(nt) schedule(dynamic,8192)
        for(O value=0;value<=UINT32_MAX;++value){
            const U y=U(value);if(!valid(y))continue;
            const O bits_y=mix64(y);const U b=U(bits_y>>(64-bits));
            for(size_t j=offsets[b];j<offsets[size_t(b)+1];++j){
                const O first=by_prefix[j]^bits_y;
                if(first>UINT32_MAX||!valid(U(first)))continue;
                const U x=U(first);
                if(U(frequency[rank(x)])+frequency[rank(y)]>=limit)continue;
                auto& v=slots[omp_get_thread_num()];
                v.push_back(mix64(by_prefix[j]));
                // Its reverse tag is looked up for the combined weight,
                // even when a search in the other direction is ineligible.
                v.push_back(mix64(reverse(y)^mix64(reverse(x))));
            }
        }
        std::vector<O> keep;
        for(auto& v:slots)keep.insert(keep.end(),v.begin(),v.end());
        std::sort(keep.begin(),keep.end());
        size_t here=0;
        for(size_t i=0;i<n&&here<keep.size();++i){
            while(here<keep.size()&&keep[here]<idx.l2_keys[i])++here;
            if(here<keep.size()&&keep[here]==idx.l2_keys[i])append(idx,i);
        }
        starts.push_back(U(positions.size()));
    }
    void prepare(){
        // On average one 64-byte cache line of 64-bit tags per bucket.
        unsigned bits=keys.empty()?0:unsigned(std::bit_width((keys.size()-1)/(64/sizeof(O))));
        shift=64-bits;directory.resize((size_t(1)<<bits)+1);
        size_t written=0;
        for(size_t i=0;i<keys.size();++i){
            const size_t b=bits?keys[i]>>shift:0;
            while(written<=b)directory[written++]=U(i);
        }
        while(written<directory.size())directory[written++]=U(keys.size());
    }
    std::pair<U,U> find(O key)const{
        size_t b=shift==64?0:key>>shift;
        for(size_t i=directory[b];i<directory[b+1];++i)if(keys[i]==key)return {starts[i],starts[i+1]};
        return {};
    }
};
} // namespace vernier::index_stream
