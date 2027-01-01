#pragma once
#include "vernier_centre.hpp"
#include "vernier_reachable.hpp"
#include "vernier_index_io.hpp"
#include <atomic>
#include <cstdio>
#include <stdexcept>
#include <cstdint>
#include <algorithm>
#include <string>
#include <utility>
#include <array>
#include <memory>
#include <vector>
#include <limits>
#include <cstring>
#include <bit>
#include <zlib.h>
#include <unistd.h>
#include <fcntl.h>
#include <sys/stat.h>
#include <sys/mman.h>

namespace vernier::index_stream {
using O = uint64_t;
using U = uint32_t;
constexpr size_t KiB = size_t(1) << 10;
constexpr size_t MiB = KiB*KiB;
constexpr unsigned PART_BITS=11, PARTS=1U<<PART_BITS;
constexpr size_t ALIGNMENT=64;
constexpr unsigned STRIPE_BITS=22;
constexpr size_t STRIPE=1U<<STRIPE_BITS;
constexpr size_t WordBits=sizeof(uint64_t)*8;
constexpr uint32_t MAGIC=0x56455237U;
struct Rec { U km, pos; };
struct Band { U keys=0, positions=0, pairs=0, values=0; };

struct BandClass {
    std::vector<O> med,hv;
    explicit BandClass(size_t total): med((total+63)/64), hv((total+63)/64){}
    static void set(std::vector<O>& bits,U n) { bits[n>>6] |= 1ULL<<(n&63); }
    static bool get(const std::vector<O>& bits,U n){return (bits[n>>6]>>(n&63))&1;}
    bool medium(U n) const {return get(med,n);}
    bool frequent(U n) const {return get(hv,n);}
};
struct Slot { U raw=UINT32_MAX, offset=0, count=0, bits=0; };
struct Heavy {
    std::vector<Slot> keys;
    U mask=0;
    template<class A,class B> void init(const A& words,const B& begin) {
        const size_t n=std::bit_ceil(size_t(2)*words.size()+1);
        keys.resize(n);mask=U(n-1);
        for(size_t i=0;i<words.size();++i){
            U raw=U(words[i]);U b=U(mix64(raw))&mask;
            while(keys[b].raw!=UINT32_MAX)b=(b+1)&mask;
            const U count=U(begin[i+1]-begin[i]);
            keys[b]={raw,U(begin[i]),count,U(std::bit_width(count-1))};
        }
    }
    const Slot& operator[](U raw)const{
        U b=U(mix64(raw))&mask;
        while(keys[b].raw!=raw && keys[b].raw!=UINT32_MAX)b=(b+1)&mask;
        return keys[b];
    }
};
struct Strip { O bit=0, next=0; U prev_pos=0, prev_km=0; };
struct Header {
    U magic=MAGIC, version=3, bucket_mask=0, stripe_bits=STRIPE_BITS;
    O length=0, header_bytes=0, dna_bytes=0;
    std::array<O,15> entries{};
    O valid=0,medium=0,heavy=0,cbits=0,kept=0,links=0;
    O reachable_keys=0,reachable_vals=0;
    O n_keys=0,n_primary=0,n_pair_keys=0,n_pair_vals=0,n_hv_keys=0;
    std::array<Band,PARTS+1> bands{};
};
inline U rc(U k){return ~CentreRanks::reverse_pairs(k);}
inline U canon(U k){return std::min(k,rc(k));}
inline void add(std::vector<O>& bits,O& cursor,U word,unsigned width){
    size_t at=cursor>>6;unsigned shift=cursor&63;
    if(bits.size()<at+2)bits.resize(at+2);
    bits[at]|=O(word)<<shift;
    if(shift+width>64)bits[at+1]|=O(word)>>(64-shift);
    cursor+=width;
}
inline U get(const O*bits,O& cursor,unsigned width){
    if(!width)return 0;
    size_t at=cursor>>6;unsigned shift=cursor&63;
    O v=bits[at]>>shift;
    if(shift+width>64)v|=bits[at+1]<<(64-shift);
    cursor+=width;return U(v & ((1ULL<<width)-1));
}
struct Plan {
    CentreRanks ranks;
    BandClass classes{ranks.size()};
    Heavy repeat;
    Header meta;
    std::vector<Strip> strips;
    std::vector<O> permutation, selected;
    std::vector<O> high_word, high_begin;
    std::vector<CentreRanks::Span> segments;
    std::vector<size_t> span_offsets;
    void prepare(const PackedGenome& genome){
        const size_t n=(genome.total_len+STRIPE-1)/STRIPE;
        span_offsets.assign(n+1,0);segments.clear();
        for(auto s: CentreRanks::intervals(genome,STRIPE)){
            while(s.lo<s.hi){
                size_t id=s.lo>>STRIPE_BITS;
                O stop=std::min<O>(s.hi,(id+1)*STRIPE);
                segments.push_back({s.lo,stop});s.lo=stop;
                ++span_offsets[id+1];
            }
        }
        std::partial_sum(span_offsets.begin(),span_offsets.end(),span_offsets.begin());
    }
    template<class E>void each(const PackedGenome& g,size_t t,E emit)const{
        for(size_t j=span_offsets[t];j<span_offsets[t+1];++j){const auto& s=segments[j];ranks.visit(g.bits.data(),s.lo,s.hi,emit);}
    }
    template<class Index>
    void build(const Index& idx,const std::string& prefix){
        if(idx.k!=16 ||idx.s!=8||idx.t!=4||idx.use_64bit_pos||!idx.is_ver6)throw std::runtime_error("Unsupported seed tape layout");
        auto& g=idx.genome;
        prepare(g);
        meta.length=g.total_len;
        meta.header_bytes=prefix.size(); meta.dna_bytes=idx.genome.bits.size()*sizeof(O);
        meta.bucket_mask=idx.bkt_mask;
        meta.entries = {
            idx.genome.bits.size(), idx.bucket_start.size(), idx.fp_arr.size(), idx.post_off.size(),
            idx.postings32.size(), idx.l2_keys.size(), idx.l2_off.size(), idx.l2_vals.size(),
            idx.junc_bkt.size(), idx.junc_keys.size(), idx.junc_off.size(), idx.junc_vals.size(),
            idx.hv_keys.size(), idx.hv_off.size(), idx.hv_pos32.size()
        };
        meta.n_keys=idx.fp_arr.size();meta.n_primary=idx.postings32.size();meta.n_pair_keys=idx.l2_keys.size();meta.n_pair_vals=idx.l2_vals.size();meta.n_hv_keys=idx.hv_keys.size();
        const size_t nb=size_t(meta.bucket_mask)+1;
        if(nb<PARTS||!std::has_single_bit(nb))throw std::runtime_error("Tape needs a full bucket directory");
        for(size_t t=0;t<=PARTS;++t) {
            auto& b=meta.bands[t];b.keys=idx.bucket_start[t*(nb/PARTS)];b.positions=idx.post_off[b.keys];
            b.pairs=t==PARTS?U(idx.l2_keys.size()):U(std::lower_bound(idx.l2_keys.data(),idx.l2_keys.data()+idx.l2_keys.size(),O(t)<<(64-PART_BITS))-idx.l2_keys.data());
            b.values=idx.l2_off[b.pairs];
        }
        // Adjacent strands in VER6, so only the first position of an oriented word is needed.
        for(size_t i=0;i<idx.fp_arr.size();){
            U k=U(g.get_word32_lsb(idx.postings32[idx.post_off[i]]));
            size_t j=i+1;
            if(j<idx.fp_arr.size() && CentreRanks::reverse_pairs(k)<~k && U(g.get_word32_lsb(idx.postings32[idx.post_off[j]]))==rc(k))++j;
            if(idx.post_off[j]-idx.post_off[i]>Index::B_CACHE)BandClass::set(classes.med,ranks.id(k));
            i=j;
        }
        if(!idx.hv_keys.empty())high_word.assign(idx.hv_keys.data(),idx.hv_keys.data()+idx.hv_keys.size());
        high_begin.assign(idx.hv_off.data(),idx.hv_off.data()+idx.hv_off.size());
        repeat.init(high_word,high_begin);
        std::vector<O> reorder;
        reorder.reserve(idx.hv_pos32.size());
        for(size_t i=0;i<idx.hv_keys.size();++i){
            BandClass::set(classes.hv,ranks.id(CentreRanks::reverse_pairs(U(idx.hv_keys[i]))));
            for(O j=idx.hv_off[i];j<idx.hv_off[i+1];++j)reorder.push_back(O(idx.hv_pos32[j])<<32|(j-idx.hv_off[i]));
        }
        std::sort(reorder.begin(),reorder.end());
        std::vector<U> links(idx.l2_vals.size());
        for(size_t j=0;j<links.size();++j)links[j]=U(idx.l2_vals[j]);
        std::sort(links.begin(),links.end());
        Strip now{};strips.clear();permutation.clear();selected.clear();
        for(size_t t=0;t+1<span_offsets.size();++t){
            strips.push_back(now);
            each(g,t,[&](U raw,O p){
                ++meta.valid; const U r=ranks.id(raw);const U km=CentreRanks::reverse_pairs(raw);
                if(classes.frequent(r)){
                    const auto& a=repeat[canon(km)];
                    if(a.raw==UINT32_MAX||meta.heavy>=reorder.size()||(reorder[meta.heavy]>>32)!=p)throw std::runtime_error("Invalid frequent posting");
                    add(permutation,now.bit,U(reorder[meta.heavy]),a.bits);++meta.heavy;
                }else if(classes.medium(r)){
                    O d=p-now.prev_pos;
                    if(meta.medium && d>=8 && d<=48){
                        bool emit=meta.kept<links.size()&&links[meta.kept]==now.prev_pos;
                        add(selected,now.next,U(emit),1);meta.kept+=emit;
                    }
                    now.prev_pos=U(p);now.prev_km=km;++meta.medium;
                }
            });
        }
        strips.push_back(now);meta.cbits=now.bit;meta.links=now.next;
        if(meta.heavy!=reorder.size() || meta.kept!=links.size() ||meta.valid!=meta.n_primary+meta.heavy)throw std::runtime_error("Tape cannot reproduce reference");
    }
};
inline void need(bool ok,const char* what){if(!ok)throw std::runtime_error(what);}
inline void write_at(int fd,O at,const void* data,size_t length){
    const char* p=reinterpret_cast<const char*>(data);
    while(length){ssize_t n=pwrite(fd,p,length,off_t(at));if(n<0&&errno==EINTR)continue;need(n>0,"Cannot write reference scratch");length-=n;at+=n;p+=n;}
}
inline void read_at(int fd,O at,void* data,size_t length){ need(index_read(fd,size_t(at),data,length),"Cannot read reference tape"); }
struct Chunk { O size=0, stored=0; };
struct Output {
    std::ostream& os;
    void append(const void* src, size_t n){
        if(n)os.write(static_cast<const char*>(src),std::streamsize(n));
        need(os.good(),"Cannot write packed index");
    }
    // The mapping is private, page-aligned and backed by a regular file.
    // Retire each completed stripe before publishing the next one: the
    // genome never needs to be resident next to the compact metadata.
    void mapped_pages(void* data,size_t n){
        auto* p=static_cast<uint8_t*>(data);
        const size_t page=size_t(sysconf(_SC_PAGESIZE));
        const size_t block=std::max(STRIPE/4,page);
        for(size_t a=0;a<n;a+=block){
            const size_t z=std::min(n-a,block);
            append(p+a,z);madvise(p+a,z,MADV_DONTNEED);
        }
    }
    template<class V> void pack(const V& v, bool compress=true){
        const size_t n=v.size()*sizeof(v[0]);
        const void* src=v.data();
        std::vector<uint8_t> tmp;
        Chunk c{n,n};
        if(n&&compress){
            tmp.resize(compressBound(n));uLongf bound=tmp.size();
            need(compress2(tmp.data(),&bound,static_cast<const Bytef*>(src),n,1)==Z_OK,"Cannot compress reference");
            if(bound<n){c.stored=bound;src=tmp.data();}
        }
        append(&c,sizeof(c));append(src,c.stored);
    }
    template<class Index> void encode(const Index& idx,const std::string& header,int threads) {
        Plan plan;plan.build(idx,header);
        ReachablePairs iso;iso.build(idx,plan.ranks,threads);
        plan.meta.reachable_keys=iso.keys.size();plan.meta.reachable_vals=iso.positions.size();
        publish(idx,header,plan,iso);
    }
    template<class Index> void publish(const Index& idx,const std::string& header,const Plan& plan,const ReachablePairs& iso) {
        append(&plan.meta,sizeof(Header));
        pack(header); pack(idx.junc_bkt); pack(idx.junc_keys); pack(idx.junc_off); pack(idx.junc_vals);
        pack(iso.keys);pack(iso.starts);pack(iso.positions);
        pack(plan.high_word); pack(plan.high_begin); pack(plan.strips); pack(plan.classes.med); pack(plan.classes.hv);
        pack(plan.selected);pack(plan.permutation,false);
        const auto at=os.tellp(); need(at>=0,"Invalid reference offset");
        uint8_t zeros[ALIGNMENT]{};
        append(zeros, (ALIGNMENT-size_t(at)%ALIGNMENT)%ALIGNMENT);
        if(idx.packed_base==idx.genome.bits.data())mapped_pages(idx.packed_base,plan.meta.dna_bytes);
        else append(idx.genome.bits.data(),plan.meta.dna_bytes);
    }
};
struct PackedFile {
    int fd=-1;
    explicit PackedFile(const std::string& prefix){
        std::string s=prefix+".XXXXXX";fd=mkstemp(s.data());
        need(fd>=0,"Cannot create temporary seed file");
        if(unlink(s.c_str())||fcntl(fd,F_SETFD,FD_CLOEXEC)){close(fd);throw std::runtime_error("Cannot secure temporary seed file");}
    }
    PackedFile(const PackedFile&)=delete;
    ~PackedFile(){if(fd>=0)close(fd);}
};
struct Input {
    int fd; O size=0, pos=0;
    explicit Input(int f):fd(f){struct stat st{};need(fstat(f,&st)==0&&st.st_size>0,"Cannot size reference");size=st.st_size;}
    void read(void*dst,size_t n){need(n<=size-pos,"Truncated tape");read_at(fd,pos,dst,n);pos+=n;}
    void check_next_chunk(size_t n) const {
        need(sizeof(Chunk)<=size-pos,"Truncated tape");
        Chunk c{};read_at(fd,pos,&c,sizeof(c));
        const O rem=size-pos-sizeof(Chunk);
        need(c.size==n&&c.stored<=n&&c.stored<=rem,"Invalid tape chunk");
        if(c.stored<n)need(c.stored>0&&c.size<=1032ULL*c.stored,"Corrupt compressed index chunk");
    }
    void unpack(void*dst,size_t n){
        Chunk c;read(&c,sizeof(c));need(c.size==n&&c.stored<=n&&c.stored<=size-pos,"Invalid tape chunk");
        if(c.stored==n)read(dst,n);
        else{need(c.stored>0&&c.size<=1032ULL*c.stored,"Corrupt compressed index chunk");std::vector<uint8_t> tmp(c.stored);read(tmp.data(),tmp.size());uLongf len=n;auto st=uncompress(static_cast<uint8_t*>(dst),&len,tmp.data(),tmp.size());need(st==Z_OK&&len==n,"Corrupt compressed index chunk");}
    }
    template<class V>void unpack(V& v){unpack(v.data(),v.size()*sizeof(v[0]));}
};
// Packed bases remain in the caller's file. Only derived directories are
// materialised in an unlinked scratch file; no reference bases are copied.
struct Section { O start=0, length=0; };
struct Decoder {
    Plan plan;
    ReachablePairs iso;
    // Primary occurrences retained in reference order. A second set of
    // queries (for instance controls decided by the first alignment) can
    // then use the same valid-start map. Offsets in each group are bytes;
    // counts need nine bits, even without the syncmer spacing condition.
    struct Directory {
        struct Block { O address=0; U length=0,crc=0; };
        std::vector<Block> blocks;
        PackedFile pages;
        std::atomic<O> next{0};
        Directory(size_t n,const std::string& name):blocks(n),pages(name){}
    };
    std::unique_ptr<Directory> directory;
    bool has_repeats=false;
    const uint8_t* original=nullptr;
    size_t rehydrate_at=0;
    void release_permutation(){
        std::vector<O>().swap(plan.classes.med);std::vector<O>().swap(plan.classes.hv);
        std::vector<O>().swap(plan.permutation);std::vector<O>().swap(plan.selected);
    }
    void reload(){
        if(!plan.classes.hv.empty())return;
        plan.classes=BandClass(plan.ranks.size());
        const uint8_t* p=original+rehydrate_at;
        auto unpack=[&](std::vector<O>& v){
            Chunk c;std::memcpy(&c,p,sizeof(c));p+=sizeof(c);
            v.resize(c.size/8);
            if(c.stored==c.size){if(c.size)std::memcpy(v.data(),p,c.size);}
            else{uLongf len=c.size;need(uncompress(reinterpret_cast<uint8_t*>(v.data()),&len,p,c.stored)==Z_OK&&len==c.size,"Cannot reload compact dictionary");}
            p+=c.stored;
        };
        unpack(plan.classes.med);unpack(plan.classes.hv);unpack(plan.selected);unpack(plan.permutation);
    }
    const PackedGenome& g;
    std::array<Section,16> arrays{};
    O table_size=0;
    PackedFile table;
    const int out;
    const size_t nt;
    const O* dna=nullptr;
    std::vector<O> offset;
    std::vector<U> hv;
    std::string header;
    static std::string scratch(){
        const char* p=std::getenv("VERNIER_TMPDIR");
        if(!p||!*p)p=std::getenv("TMPDIR");
        return std::string(p&&*p?p:"/tmp")+"/vernier-dictionary";
    }
    Decoder(int src,const uint8_t* archive,size_t payload,const PackedGenome& genome,int n_threads=0)
      :g(genome),table(scratch()),out(table.fd),nt(size_t(std::max(1,n_threads>0?n_threads:omp_get_max_threads()))){
        Input in(src);need(in.size==payload+sizeof(O),"Changed reference file");in.size=payload;
        auto& m=plan.meta;in.read(&m,sizeof(m));
        const auto& e=m.entries;
        need(m.magic==MAGIC && m.version==3 && m.length && m.length<=UINT32_MAX &&
             STRIPE_BITS==m.stripe_bits && std::has_single_bit(O(m.bucket_mask)+1) &&
             O(m.bucket_mask)+1>=PARTS && O(m.bucket_mask)+1<=m.length &&
             e[0]==(m.length+31)/32+2 && m.dna_bytes==8*e[0] && m.dna_bytes<=payload,
             "Invalid compact reference header");
        need(m.valid<=m.length && m.n_primary<=m.length && m.heavy<=m.length &&
             m.valid==m.n_primary+m.heavy && m.medium<=m.n_primary && m.n_keys<=m.n_primary &&
             m.n_hv_keys<=m.heavy && m.cbits<=32*m.heavy && m.links<=m.medium &&
             m.n_pair_vals==m.kept && m.kept<=m.links && m.n_pair_keys<=m.n_pair_vals,
             "Invalid compact posting counts");
        need(e[1]==O(m.bucket_mask)+2 && e[2]==m.n_keys && e[3]==m.n_keys+1 && e[4]==m.n_primary &&
             e[5]==m.n_pair_keys && e[6]==m.n_pair_keys+1 && e[7]==m.n_pair_vals &&
             e[12]==m.n_hv_keys && e[13]==m.n_hv_keys+1 && e[14]==m.heavy,
             "Invalid compact dictionary dimensions");
        constexpr size_t width[15]={8,4,1,4,4,8,4,8,4,8,4,8,8,8,4};
        for(size_t i=1;i<e.size();++i){
            need(e[i]<=UINT32_MAX+1ULL,"Oversized reference table");
            table_size=(table_size+ALIGNMENT-1)&~O(ALIGNMENT-1);
            arrays[i+1]={table_size,width[i]*e[i]};table_size+=arrays[i+1].length;
        }
        const U trailer=0x56455245U;
        need(!ftruncate(out,off_t(table_size+sizeof(trailer))),"Cannot allocate reference scratch");
        write_at(out,table_size,&trailer,sizeof(trailer));table_size+=sizeof(trailer);
        need(m.header_bytes<=UINT32_MAX,"Invalid packed metadata size");
        in.check_next_chunk(m.header_bytes);
        header.resize(m.header_bytes);in.unpack(header);
        for(size_t i=9;i<=12;++i){
            in.check_next_chunk(arrays[i].length);
            std::vector<uint8_t> v(arrays[i].length);in.unpack(v);
            write_at(out,arrays[i].start,v.data(),v.size());
        }
        need(m.reachable_keys<=m.n_pair_keys&&m.reachable_vals<=m.n_pair_vals,"Invalid reachable dictionary");
        in.check_next_chunk(m.reachable_keys*sizeof(O));
        iso.keys.resize(m.reachable_keys);in.unpack(iso.keys);
        in.check_next_chunk((m.reachable_keys+1)*sizeof(U));
        iso.starts.resize(m.reachable_keys+1);in.unpack(iso.starts);
        in.check_next_chunk(m.reachable_vals*sizeof(U));
        iso.positions.resize(m.reachable_vals);in.unpack(iso.positions);
        need(iso.starts.front()==0&&iso.starts.back()==m.reachable_vals,"Invalid reachable terminal");
        for(size_t i=0;i<iso.keys.size();++i)need((i==0||iso.keys[i]>iso.keys[i-1])&&iso.starts[i]<iso.starts[i+1],"Invalid key order");
        for(U p:iso.positions)need(O(p)+16<=m.length,"Invalid reachable position");
        iso.prepare();
        in.check_next_chunk(m.n_hv_keys*sizeof(O));
        plan.high_word.resize(m.n_hv_keys);in.unpack(plan.high_word);
        in.check_next_chunk((m.n_hv_keys+1)*sizeof(O));
        plan.high_begin.resize(m.n_hv_keys+1);in.unpack(plan.high_begin);
        need(plan.high_begin.front()==0 && plan.high_begin.back()==m.heavy,"Invalid repeat offset");
        for(size_t j=0;j<m.n_hv_keys;++j){
            const auto key=plan.high_word[j];
            need(key<UINT32_MAX && canon(U(key))==key && (!j||key>plan.high_word[j-1]) &&
                 plan.high_begin[j+1]<=m.heavy && plan.high_begin[j+1]>plan.high_begin[j] && plan.high_begin[j+1]-plan.high_begin[j]>256,
                 "Invalid ordered repeat table");
        }
        plan.repeat.init(plan.high_word,plan.high_begin);
        write_at(out,arrays[13].start,plan.high_word.data(),arrays[13].length);
        write_at(out,arrays[14].start,plan.high_begin.data(),arrays[14].length);
        const size_t strips=(m.length+STRIPE-1)/STRIPE;
        plan.strips.resize(strips+1);in.unpack(plan.strips);
        original=archive;rehydrate_at=in.pos;
        in.unpack(plan.classes.med);in.unpack(plan.classes.hv);
        for(auto strip:plan.strips)need(strip.bit<=m.cbits&&strip.next<=m.links,"Invalid packed strip offset");
        const size_t sel_n=m.links?((m.links-1)/64+2):0;
        in.check_next_chunk(sel_n*sizeof(O));
        plan.selected.resize(sel_n);
        in.unpack(plan.selected);
        // The last rank may start a few bits before a word boundary. Store
        // the exact padding length in its block, not a guess from the end.
        Chunk c;in.read(&c,sizeof(c));
        need(c.size==c.stored && c.stored<=in.size-in.pos && c.size%8==0 &&
             c.size>=((m.cbits+63)/64)*8 && c.size<=((m.cbits+63)/64+1)*8,
             "Invalid repeat permutation length");
        plan.permutation.resize(c.size/8);in.read(plan.permutation.data(),c.size);
        const size_t start=(size_t(in.pos)+ALIGNMENT-1)&~(ALIGNMENT-1);
        need(start<=payload && m.dna_bytes+sizeof(U)==payload-start,"Invalid packed genome span");
        dna=reinterpret_cast<const O*>(archive+start);
        U marker=0;std::memcpy(&marker,archive+payload-sizeof(U),sizeof(U));
        need(marker==trailer,"Invalid packed reference trailer");
        const Band& first=m.bands.front();const Band& last=m.bands.back();
        need(!(first.keys|first.positions|first.pairs|first.values) && last.keys==m.n_keys &&
             last.positions==m.n_primary && last.pairs==m.n_pair_keys && last.values==m.n_pair_vals,
             "Invalid packed reference band totals");
    }
    void check_genome(){
        const auto& m=plan.meta;
        need(g.total_len==m.length && g.bits.size()==m.entries[0],"Inconsistent direct genome dimensions");
        O past=0;
        for(const auto& c:g.chroms){
            need(c.offset>=past && c.offset<=g.total_len && c.length<=g.total_len-c.offset,"Invalid packed chromosome");
            past=c.offset+c.length;
        }
    }
    void materialize(){
        check_genome();reload();plan.prepare(g);
        PackedFile staging(scratch());scatter(staging.fd);finish(staging.fd);
    }
    int take(){return std::exchange(table.fd,-1);}
    template<class Fn>void parallel(size_t n,Fn f){
        std::exception_ptr err;
        #pragma omp parallel for num_threads(nt) schedule(dynamic)
        for(size_t i=0;i<n;++i){try{f(i);}catch(...){
            #pragma omp critical(vn_restore_error)
            if(!err)err=std::current_exception();
        }}
        if(err)std::rethrow_exception(err);
    }
    struct Pair {U lo,hi,pos; O key()const{return O(hi)<<32|lo;} };
    struct Stripe {
        std::vector<std::vector<Rec>> primary{PARTS};
        std::vector<std::vector<Pair>> linked{PARTS};
        std::vector<uint8_t> bytes;
        template<class V>void gather(V& bins,O*limits){
            size_t size=bytes.size();for(auto& bin:bins){*limits++=size;size+=bin.size()*sizeof(bin[0]);}
            bytes.resize(size);size_t at=size;
            for(size_t i=bins.size();i-->0;){auto& x=bins[i];if(!x.empty()){
                size_t len=x.size()*sizeof(x[0]);at-=len;memcpy(bytes.data()+at,x.data(),len);x.clear();}
            }
        }
    };
    static constexpr size_t ROW=2*PARTS+1;
    void scatter(int buf){
        const auto& m=plan.meta;
        const size_t strips=plan.strips.size()-1;
        const unsigned shift=std::bit_width(m.bucket_mask)-PART_BITS;
        offset.resize(strips*ROW);hv.assign(m.heavy,UINT32_MAX);
        std::atomic<O> end{0};
        std::vector<Stripe> workers(nt);
        for(size_t from=0;from<strips;from+=4*nt){
            parallel(std::min(4*nt,strips-from),[&](size_t i){
                size_t t=from+i;
                auto now=plan.strips[t];const auto last=plan.strips[t+1];
                auto& worker=workers[omp_get_thread_num()];
                plan.each(g,t,[&](U raw,O p){
                    const U id=plan.ranks.id(raw);const U km=CentreRanks::reverse_pairs(raw);
                    const U ck=std::min(km,~raw);
                    if(plan.classes.frequent(id)){
                        const auto& h=plan.repeat[ck];
                        need(h.raw!=UINT32_MAX && now.bit+h.bits<=m.cbits,"Inconsistent high-copy seed");
                        const U rank=get(plan.permutation.data(),now.bit,h.bits);
                        need(rank<h.count && size_t(h.offset)+rank<hv.size(),"Invalid high-copy rank");
                        const U old=__atomic_exchange_n(&hv[size_t(h.offset)+rank],U(p),__ATOMIC_RELAXED);
                        need(old==UINT32_MAX,"Duplicate high-copy rank");
                    } else {
                        const size_t slot=(U(mix64(ck)) & m.bucket_mask)>>shift;
                        worker.primary[slot].push_back({km,U(p)});
                        if(plan.classes.medium(id)) {
                            const O d=p-now.prev_pos;
                            if(now.prev_km && d>=8&&d<=48){
                                need(now.next<m.links,"Missing pair retention bit");
                                if(get(plan.selected.data(),now.next,1)){
                                    O pk=mix64(now.prev_km^mix64(km));
                                    worker.linked[pk>>(64-PART_BITS)].push_back({U(pk),U(pk>>32),now.prev_pos});
                                }
                            }
                            now.prev_pos=U(p);now.prev_km=km;
                        }
                    }
                });
                need(now.bit==last.bit&&now.next==last.next&&now.prev_pos==last.prev_pos&&now.prev_km==last.prev_km,"Inconsistent seed tape");
                O* ranges=offset.data()+t*ROW;
                worker.bytes.clear();worker.gather(worker.primary,ranges);worker.gather(worker.linked,ranges+PARTS);
                ranges[2*PARTS]=worker.bytes.size();
                const O at=end.fetch_add(ranges[2*PARTS],std::memory_order_relaxed);
                write_at(buf,at,worker.bytes.data(),worker.bytes.size());
                for(size_t i=0;i<ROW;++i)ranges[i]+=at;
            });
            // Once a whole stripe is in the transpose file, no later strip
            // needs this part of the reference. Release reads at the barrier.
            const auto page=size_t(sysconf(_SC_PAGESIZE));
            const auto a=(uintptr_t(dna)+(from*(STRIPE/4)))&~(page-1);
            const auto b=(uintptr_t(dna)+(std::min<O>((from+4*nt)*(STRIPE/4),m.dna_bytes)))&~(page-1);
            if(page&&b>a)madvise(reinterpret_cast<void*>(a),b-a,MADV_DONTNEED);
        }
        need(end.load()==m.n_primary*sizeof(Rec)+m.n_pair_vals*sizeof(Pair),"Restored seed count mismatch");
        need(std::find(hv.begin(),hv.end(),UINT32_MAX)==hv.end(),"Missing frequent seed");
        write_at(out,arrays[15].start,hv.data(),hv.size()*sizeof(U));
        std::vector<U>().swap(hv);std::vector<O>().swap(plan.classes.med);std::vector<O>().swap(plan.classes.hv);
        std::vector<O>().swap(plan.permutation);std::vector<O>().swap(plan.selected);
    }
    template<class V>void collect(int buf,size_t part,size_t n,V& dst){
        dst.resize(n);
        size_t done=0,bytes=n*sizeof(typename V::value_type);
        for(size_t r=part;r<offset.size();r+=ROW){
            const O len=offset[r+1]-offset[r];need(len<=bytes-done,"Reference shard overflow");
            if(len)read_at(buf,offset[r],reinterpret_cast<uint8_t*>(dst.data())+done,len);
            done+=len;
        }
        need(done==bytes,"Incomplete reference shard");
    }
    struct Sorted {
        U key,pos,tag;
        bool operator<(const Sorted& x)const {return key!=x.key ? key<x.key : tag!=x.tag ? tag<x.tag : pos<x.pos;}
    };
    struct Buffers {
        std::vector<Pair> linked;
        std::vector<Rec> raw;
        std::vector<Sorted> ordered;
        std::vector<U> bucket,offset,position;
        std::vector<O> keys,values;
        std::vector<uint8_t> tags;
    };
    template<class V>void store(size_t arr,size_t first,const V& v){
        const auto& a=arrays[arr];const size_t stride=sizeof(typename V::value_type);
        need(first<=a.length/stride&&v.size()<=a.length/stride-first,"Output array overflow");
        if(!v.empty())write_at(out,a.start+stride*first,v.data(),stride*v.size());
    }
    void finish(int buf){
        const auto& m=plan.meta;const auto& a=arrays;
        const size_t nb=(O(m.bucket_mask)+1)/PARTS;
        std::vector<Buffers> workers(nt);
        parallel(PARTS,[&](size_t part){
            auto& w=workers[omp_get_thread_num()];
            auto lo=m.bands[part],hi=m.bands[part+1];
            need(hi.positions>=lo.positions && hi.positions<=m.n_primary&&hi.keys>=lo.keys&&hi.keys<=m.n_keys&&hi.values>=lo.values&&hi.values<=m.n_pair_vals&&hi.pairs>=lo.pairs&&hi.pairs<=m.n_pair_keys,"Invalid part ranges");
            const U n=hi.positions-lo.positions;collect(buf,part,n,w.raw);
            w.bucket.assign(nb+1,0);w.ordered.resize(n);w.tags.clear();w.offset.clear();w.position.resize(n);
            for(auto& rec:w.raw){U ca=canon(rec.km);++w.bucket[(U(mix64(ca))&(nb-1))+1];}
            std::partial_sum(w.bucket.begin(),w.bucket.end(),w.bucket.begin());
            // Traversing stripes from right to left restores sorted positions per word.
            for(size_t j=n;j-->0;){const auto& rec=w.raw[j];U ca=canon(rec.km),b=U(mix64(ca))&(nb-1);
                w.ordered[--w.bucket[b+1]]={ca,rec.pos,ca!=rec.km};}
            U stop=n;
            for(size_t b=0;b<nb;++b){
                U left=w.bucket[b+1],right=(b+1==nb)?stop:w.bucket[b+2];
                w.bucket[b]=lo.keys+U(w.tags.size());
                if(left==right)continue;
                std::sort(w.ordered.begin()+left,w.ordered.begin()+right);
                for(U i=left;i<right;++i){auto& e=w.ordered[i];
                    if(i==left || e.key!=w.ordered[i-1].key || e.tag!=w.ordered[i-1].tag){
                        w.tags.push_back(uint8_t(mix64(e.tag?rc(e.key):e.key)>>56));w.offset.push_back(lo.positions+i);
                    }
                    w.position[i]=e.pos;
                }
            }
            w.bucket.resize(nb);
            need(w.tags.size()==hi.keys-lo.keys,"Restored key count mismatch");
            store(2,part*nb,w.bucket);store(3,lo.keys,w.tags);store(4,lo.keys,w.offset);store(5,lo.positions,w.position);
            collect(buf,PARTS+part,hi.values-lo.values,w.linked);
            std::sort(w.linked.begin(),w.linked.end(),[](const auto& a,const auto& b){return a.key()!=b.key()?a.key()<b.key():a.pos<b.pos;});
            w.keys.clear();w.values.clear();w.offset.clear();
            for(auto& e:w.linked){
                if(w.keys.empty()||w.keys.back()!=e.key()){w.keys.push_back(e.key());w.offset.push_back(lo.values+U(w.values.size()));}
                w.values.push_back(e.pos);
            }
            need(w.keys.size()==hi.pairs-lo.pairs,"Restored pair count mismatch");
            store(6,lo.pairs,w.keys);store(7,lo.pairs,w.offset);store(8,lo.values,w.values);
        });
        write_at(out,a[2].start+a[2].length-4,&m.bands.back().keys,4);
        write_at(out,a[4].start+a[4].length-4,&m.bands.back().positions,4);
        write_at(out,a[7].start+a[7].length-4,&m.bands.back().values,4);
    }
};
} // namespace vernier::index_stream
