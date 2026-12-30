#pragma once
#include "vernier_index_stream.hpp"
#include <unordered_map>
#include <algorithm>
#include <array>
#include <bit>
#include <numeric>
#include <utility>
#include <vector>
#include <cstdint>
#include <cstdio>
namespace vernier::index_stream {
namespace construction {
using H=uint16_t;using B=uint8_t;
// Once a word has 257 genomic copies its precise total lives only in
// the high-copy directory. For a primary word, each strand also needs a
// count up to the paired-word admission limit. If the forward count is
// smaller, the total minus that count determines the reverse count. If
// not, count only the reverse. This remains closed under one new hit.
struct Census {
    static constexpr U limit=ReachablePairs::limit, high=257;
    static constexpr U shift=std::bit_width(high),mask=(1U<<shift)-1;
    static_assert(shift+std::bit_width(limit*2)<=sizeof(H)*8 && high>=2*limit);
    static U total(H x){return x&mask;}
    static U fwd(H x){return std::min(limit,U(x)>>shift);}
    static U rev(H x){const U n=x>>shift;return n>=limit?n-limit:std::min(limit,total(x)-n);}
    static H plus(H x,bool side){
        const U a=std::min(limit,fwd(x)+!side), b=std::min(limit,rev(x)+side);
        return H(std::min(high,total(x)+1)|((a<limit?a:limit+b)<<shift));
    }
    static U record(H* at,bool side){
        H old=__atomic_load_n(at,__ATOMIC_RELAXED);
        for(;;){H next=plus(old,side);
            if(old==next||__atomic_compare_exchange_n(at,&old,next,true,__ATOMIC_RELAXED,__ATOMIC_RELAXED))return total(old);
        }
    }
};
// Keep a reference built from raw data independent of any path a caller
// later chooses to write, overwrite or remove. On return from load(),
// the only name is gone; the private file lives as long as its mapping.
struct Image {
    std::string path=Decoder::scratch()+".XXXXXX";
    Image(){
        const int fd=mkstemp(path.data());
        need(fd>=0,"Cannot open private reference");
        if(close(fd)){unlink(path.c_str());throw std::runtime_error("Cannot close private reference");}
    }
    Image(const Image&)=delete;
    ~Image(){unlink(path.c_str());}
};
// A position already lives in the packed genome. No unqueried primary
// posting is stored by the builder. Only the rank census, adjacency of
// medium-copy starts, and the order of high-copy suffixes are sufficient.
template<class Index>
struct Compiler {
    Index& idx;
    const int nt;
    const double start;
    Plan plan;
    Header& m=plan.meta;
    ReachablePairs reachable;
    PackedFile disk{Decoder::scratch()};
    using P=std::pair<U,U>;
    std::vector<U> positions;
    std::vector<size_t> boundary;
    std::vector<B> widths;
    struct Link {O key,middle;U pos,ordinal;};
    std::array<size_t,PARTS+1> buckets{};
    static U slice(O k){return U(k>>(64-PART_BITS));}
    static constexpr U cache=Index::B_CACHE;
    static constexpr U common=Index::MAX_COPIES;
    static_assert(common+1==Census::high);
    static constexpr O threshold=ReachablePairs::limit;
    Compiler(Index& ref,int threads,double clock):idx(ref),nt(threads),start(clock){}
    template<class Fn>void parallel(size_t n,Fn work){
        std::exception_ptr failed;
        #pragma omp parallel for num_threads(nt) schedule(dynamic,1)
        for(size_t i=0;i<n;++i)try{work(i);}catch(...){
            #pragma omp critical(vn_compile_error)
            {if(!failed)failed=std::current_exception();}
        }
        if(failed)std::rethrow_exception(failed);
    }
    template<class F>void orbits(F work){
        parallel(1U<<16,[&](size_t c){plan.ranks.orbits(U(c),[&](U id,U raw){work(id,raw);});});
    }
    // Scan in genome order. Threads of a wave can see arbitrarily sized
    // chromosomes and runs of unknown bases; a strip boundary is never
    // a biological boundary. Release its pages before advancing.
    template<class Visit,class Retire>void scan(Visit visit,Retire retire){
        const size_t n=plan.span_offsets.size()-1;
        for(size_t lo=0;lo<n;lo+=nt){
            const auto count=std::min<size_t>(nt,n-lo);
            parallel(count,[&](size_t j){plan.each(idx.genome,lo+j,[&](U raw,O p){visit(j,raw,U(p));});});
            for(size_t j=0;j<count;++j)retire(j,lo+j);
            const size_t a=lo*(STRIPE/4),b=std::min<size_t>((lo+count)*(STRIPE/4),idx.packed_size);
            need(a<b,"Invalid DNA window");
            madvise(static_cast<uint8_t*>(idx.packed_base)+a,b-a,MADV_DONTNEED);
        }
    }
    void attach(){
        auto& genome=idx.genome;
        need(!idx.use_64bit_pos && genome.total_len<=UINT32_MAX && idx.k==16 && idx.s==8 && idx.t==4,"Incompatible rank layout");
        plan.prepare(genome);m.length=genome.total_len;
        m.dna_bytes=genome.bits.size()*sizeof(O);m.bucket_mask=idx.bkt_mask;
        // mmap is read-only; the scratch inode is anonymous. The FASTA,
        // a growable hash table and a second packed copy never coexist.
        PackedFile bases(Decoder::scratch());
        write_at(bases.fd,0,genome.bits.data(),m.dna_bytes);
        void* p=mmap(nullptr,size_t(m.dna_bytes),PROT_READ,MAP_PRIVATE,bases.fd,0);
        need(p!=MAP_FAILED,"Cannot map packed bases");
        idx.packed_base=p;idx.packed_size=m.dna_bytes;
        genome.bits.bind_ext(static_cast<const O*>(p),m.dna_bytes/sizeof(O));
    }
    void count(){
        const size_t size=plan.ranks.size();
        std::vector<H> counts(size);
        std::vector<std::unordered_map<U,U>> high(nt);
        std::vector<O> visits(nt);
        scan([&](size_t j,U raw,U){
            const U x=CentreRanks::reverse_pairs(raw),y=~raw;
            auto& v=counts[plan.ranks.id(raw)];
            if(Census::record(&v,x>y)>=common)++high[j][std::min(x,y)];
            ++visits[j];
        },[](size_t,size_t){});
        m.valid=std::accumulate(visits.begin(),visits.end(),O(0));
        auto& excess=high[0];
        for(size_t j=1;j<high.size();++j)for(auto [k,n]:high[j])excess[k]+=n;
        for(auto [k,n]:excess)plan.high_word.push_back(k);
        std::sort(plan.high_word.begin(),plan.high_word.end());
        for(O k:plan.high_word){plan.high_begin.push_back(m.heavy);m.heavy+=O(common)+excess.at(U(k));}
        plan.high_begin.push_back(m.heavy);
        m.n_hv_keys=plan.high_word.size();plan.repeat.init(plan.high_word,plan.high_begin);
        std::vector<B> frequency(size);
        std::vector<O> medium(nt);
        static_assert(Census::limit<=15);
        #pragma omp parallel for num_threads(nt) schedule(static)
        for(size_t b=0;b<plan.classes.hv.size();++b){
            O hv=0,med=0,mass=0;
            for(size_t j=0;j<64 && b*64+j<size;++j){
                const H x=counts[b*64+j];const U v=Census::total(x);
                if(v>common)hv|=O(1)<<j;
                else{
                    if(v>cache){med|=O(1)<<j;mass+=v;}
                    frequency[b*64+j]=B(Census::fwd(x)|(Census::rev(x)<<4));
                }
            }
            plan.classes.hv[b]=hv;plan.classes.med[b]=med;
            medium[omp_get_thread_num()]+=mass;
        }
        m.medium=std::accumulate(medium.begin(),medium.end(),O(0));
        write_at(disk.fd,0,frequency.data(),size);std::vector<B>().swap(frequency);
        std::vector<std::array<Band,PARTS>> totals(nt);
        const U shift=std::bit_width(m.bucket_mask)-PART_BITS;
        orbits([&](U id,U raw){
            const H x=counts[id];const U total=Census::total(x);
            if(!total||total>common)return;
            const U q=std::min(CentreRanks::reverse_pairs(raw),~raw);
            auto& band=totals[omp_get_thread_num()][(U(mix64(q))&m.bucket_mask)>>shift];
            band.keys+=U(Census::fwd(x)>0)+U(Census::rev(x)>0);band.positions+=total;
        });
        for(size_t i=0;i<PARTS;++i){
            auto& b=m.bands[i+1];b=m.bands[i];
            for(const auto& t:totals){b.keys+=t[i].keys;b.positions+=t[i].positions;}
        }
        m.n_primary=m.bands.back().positions;m.n_keys=m.bands.back().keys;
        need(m.valid==m.n_primary+m.heavy,"Incomplete rank census");
    }
    void collect(){
        struct Output {std::vector<P> medium;std::vector<B> widths;};
        std::vector<Output> local(nt);
        std::vector<U> cursor(plan.repeat.keys.size());
        std::vector<Link> batch;
        positions.resize(m.heavy);widths.reserve(m.heavy);
        Strip now{};O seen=0;
        scan([&](size_t j,U raw,U pos){
            const U id=plan.ranks.id(raw);auto& port=local[j];
            if(plan.classes.medium(id))port.medium.emplace_back(pos,CentreRanks::reverse_pairs(raw));
            else if(plan.classes.frequent(id)){
                const U key=std::min(CentreRanks::reverse_pairs(raw),~raw);
                const auto& row=plan.repeat[key];
                need(row.raw!=UINT32_MAX,"Missing frequent word");
                const U i=__atomic_fetch_add(&cursor[&row-plan.repeat.keys.data()],1U,__ATOMIC_RELAXED);
                need(i<row.count,"Repeated position overflow");positions[row.offset+i]=pos;port.widths.push_back(B(row.bits));
            }
        },[&](size_t j,size_t){
            plan.strips.push_back(now);boundary.push_back(widths.size());
            auto& port=local[j];
            for(B w:port.widths){now.bit+=w;widths.push_back(w);}port.widths.clear();
            batch.clear();
            for(const auto& [pos,km]:port.medium){
                const U d=pos-now.prev_pos;
                if(seen && d>=8 && d<=48){
                    const O middle=now.prev_km^mix64(km);
                    const O key=std::min(mix64(middle),mix64(rc(km)^mix64(rc(now.prev_km))));
                    ++buckets[1+slice(key)];
                    batch.push_back({key,middle,now.prev_pos,U(now.next+batch.size())});
                }
                now.prev_pos=pos;now.prev_km=km;++seen;
            }
            port.medium.clear();
            write_at(disk.fd,plan.ranks.size()+now.next*sizeof(Link),batch.data(),batch.size()*sizeof(Link));
            now.next+=batch.size();
        });
        plan.strips.push_back(now);boundary.push_back(widths.size());
        m.cbits=now.bit;m.links=now.next;
        need(widths.size()==m.heavy && seen==m.medium,"Seed classes changed during second pass");
        std::partial_sum(buckets.begin(),buckets.end(),buckets.begin());
        need(buckets.back()==m.links,"Missing pair records");
        for(size_t i=0;i<cursor.size();++i)need(cursor[i]==plan.repeat.keys[i].count,"Incorrect repeat census");
    }
    // Each frequent word is independent. The first context fits in one
    // register. Wider groups can be ordered directly in their final
    // array instead of duplicating all their positions in lane scratch.
    void suffix(){
        struct Prefix {O first;U pos;bool rev;};
        std::vector<std::vector<Prefix>> cache(nt);
        parallel(plan.high_word.size(),[&](size_t j){
            const U key=U(plan.high_word[j]);
            const size_t start=plan.high_begin[j],n=plan.high_begin[j+1]-start;
            U* p=positions.data()+start;
            auto read=[&](U pos){
                const bool rev=U(idx.genome.get_kmer(pos,16))!=key;
                return Prefix{idx.context(pos,rev,0),pos,rev};
            };
            auto before=[&](const Prefix& a,const Prefix& b){
                if(a.first!=b.first)return a.first<b.first;
                for(U block=1;block<Index::HV_BLOCKS;++block){
                    const O x=idx.context(a.pos,a.rev,block),y=idx.context(b.pos,b.rev,block);
                    if(x!=y)return x<y;
                }
                return a.pos<b.pos;
            };
            if(n<=STRIPE*sizeof(U)/(nt*sizeof(Prefix))){
                auto& t=cache[omp_get_thread_num()];t.resize(n);
                for(size_t i=0;i<n;++i)t[i]=read(p[i]);
                std::sort(t.begin(),t.end(),before);
                for(size_t i=0;i<n;++i)p[i]=t[i].pos;
            }else std::sort(p,p+n,[&](U a,U b){return before(read(a),read(b));});
        });
        idx.release_resident();
    }
    void inverse(){
        std::vector<O> sorted(positions.size());
        auto write=boundary;
        for(size_t j=0;j<plan.high_word.size();++j){
            const O first=plan.high_begin[j];
            for(O k=first;k<plan.high_begin[j+1];++k){
                const U p=positions[k],t=p>>STRIPE_BITS;
                need(t+1<boundary.size()&&write[t]<boundary[t+1],"Invalid suffix range");
                sorted[write[t]++]=(O(p)<<32)|(k-first);
            }
        }
        std::vector<U>().swap(positions);
        parallel(boundary.size()-1,[&](size_t t){
            need(write[t]==boundary[t+1],"Missing suffix position");
            std::sort(sorted.begin()+boundary[t],sorted.begin()+boundary[t+1]);
        });
        O bit=0;plan.permutation.reserve(m.cbits/64+2);
        for(size_t j=0;j<sorted.size();++j){
            need((!j || U(sorted[j-1]>>32)<U(sorted[j]>>32)) && std::bit_width(U(sorted[j]))<=widths[j],"Invalid suffix code");
            add(plan.permutation,bit,U(sorted[j]),widths[j]);
        }
        need(bit==m.cbits,"Wrong permutation length");
        std::vector<B>().swap(widths);
    }
    void pairs(){
        std::vector<Link> links(m.links);
        auto offset=buckets;
        {
            std::vector<Link> buffer(STRIPE/sizeof(Link));
            for(size_t a=0;a<m.links;a+=buffer.size()){
                const size_t count=std::min<size_t>(m.links-a,buffer.size());
                read_at(disk.fd,plan.ranks.size()+a*sizeof(Link),buffer.data(),count*sizeof(Link));
                for(size_t i=0;i<count;++i){
                    const U k=slice(buffer[i].key);auto& j=offset[k];
                    need(j<buckets[k+1],"Damaged pair bucket");
                    links[j++]=buffer[i];
                }
            }
        }
        parallel(PARTS,[&](size_t t){
            need(offset[t]==buckets[t+1],"Invalid pair bucket");
            std::sort(links.begin()+buckets[t],links.begin()+buckets[t+1],[](const Link& a,const Link& b){return a.key<b.key;});
        });
        // Retention counts are for the two-strand class, not the label
        // of one strand. Only after that filter do we group by label.
        if(m.links)plan.selected.assign((m.links-1)/64+2,0);
        size_t out=0;
        for(size_t i=0;i<links.size();){
            size_t j=i+1;while(j<links.size()&&links[j].key==links[i].key)++j;
            if(j-i<=48)for(size_t k=i;k<j;++k){
                need(links[k].ordinal<m.links,"Invalid pair ordinal");
                BandClass::set(plan.selected,links[k].ordinal);
                links[out++]=links[k];
            }
            i=j;
        }
        links.resize(out);m.n_pair_vals=m.kept=out;
        std::sort(links.begin(),links.end(),[](const Link& a,const Link& b){return a.middle!=b.middle?a.middle<b.middle:a.pos<b.pos;});
        for(size_t i=0;i<links.size();){
            size_t j=i+1;while(j<links.size()&&links[j].middle==links[i].middle)++j;
            auto& b=m.bands[1+slice(mix64(links[i].middle))];
            ++b.pairs;b.values+=U(j-i);i=j;
        }
        for(size_t i=1;i<=PARTS;++i){m.bands[i].values+=m.bands[i-1].values;m.bands[i].pairs+=m.bands[i-1].pairs;}
        m.n_pair_keys=m.bands.back().pairs;
        need(m.bands.back().values==out,"Incorrect retained pair total");
        std::vector<std::pair<O,U>> matches;
        auto emit=[&](const Link& x){matches.emplace_back(mix64(x.middle),x.pos);};
        // Keep the same small-table representation as a dense encoder.
        if(12*m.n_pair_keys+4*m.n_pair_vals<(plan.ranks.size()+7)/8){
            for(const auto& x:links)emit(x);
        }else{
            // Each oriented word y can meet only ordered middles with
            // the same upper 32 bits. Keep every matching position and
            // the reverse lookup which determines the combined weight.
            const U bits=std::min(32U,U(std::bit_width(m.n_pair_keys-1)));
            need(bits>0,"Empty pair directory");
            std::vector<U> first((size_t(1)<<bits)+1);
            std::vector<B> frequency(plan.ranks.size());
            read_at(disk.fd,0,frequency.data(),frequency.size());
            auto group=[&](O term){return size_t(term>>(64-bits));};
            size_t written=0;
            for(size_t i=0;i<links.size();++i){
                const size_t k=group(links[i].middle);
                while(written<=k)first[written++]=U(i);
            }
            while(written<first.size())first[written++]=U(links.size());
            std::vector<std::vector<O>> by_thread(nt);
            auto copies=[&](U word,U id){return U(frequency[id]>>(4*(word>rc(word))))&15;};
            orbits([&](U id,U raw){
                auto visit=[&](U y){
                    const O v=mix64(y);const size_t b=group(v);
                    for(size_t j=first[b];j<first[b+1];++j){
                        const O m=links[j].middle;
                        if(j&&m==links[j-1].middle)continue;
                        const O a=m^v;if(a>UINT32_MAX)continue;
                        const U x=U(a),u=CentreRanks::reverse_pairs(x);
                        if(!plan.ranks.valid(u)||copies(x,plan.ranks.id(u))+copies(y,id)>=threshold)continue;
                        auto& found=by_thread[omp_get_thread_num()];found.push_back(m);found.push_back(rc(y)^mix64(rc(x)));
                    }
                };
                visit(CentreRanks::reverse_pairs(raw));visit(~raw);
            });
            std::vector<O> keep;
            for(const auto& list:by_thread)keep.insert(keep.end(),list.begin(),list.end());
            std::sort(keep.begin(),keep.end());keep.erase(std::unique(keep.begin(),keep.end()),keep.end());
            size_t current=0;
            for(const auto& link:links){
                while(current<keep.size()&&keep[current]<link.middle)++current;
                if(current==keep.size())break;
                if(keep[current]==link.middle)emit(link);
            }
        }
        std::sort(matches.begin(),matches.end());
        for(auto [label,pos]:matches){
            if(reachable.keys.empty()||reachable.keys.back()!=label){
                reachable.keys.push_back(label);reachable.starts.push_back(U(reachable.positions.size()));
            }
            reachable.positions.push_back(pos);
        }
        reachable.starts.push_back(U(reachable.positions.size()));
        m.reachable_keys=reachable.keys.size();m.reachable_vals=reachable.positions.size();
    }
    void publish(const std::string& path){
        m.entries={idx.genome.bits.size(),O(idx.bkt_mask)+2,m.n_keys,m.n_keys+1,m.n_primary,
            m.n_pair_keys,m.n_pair_keys+1,m.n_pair_vals,
            idx.junc_bkt.size(),idx.junc_keys.size(),idx.junc_off.size(),idx.junc_vals.size(),
            m.n_hv_keys,m.n_hv_keys+1,m.heavy};
        std::ostringstream os(std::ios::binary);idx.write_header(os,&m.entries);
        need(os.good(),"Cannot serialize compact metadata");
        auto text=std::move(os).str();m.header_bytes=text.size();
        std::ofstream out(path,std::ios::binary);need(out.good(),"Cannot open compiled reference");
        Output{out}.publish(idx,text,plan,reachable);
        Index::seal(out,path);
    }
    void run(const std::string& path,const std::string& annotation){
        attach();
        count();
        collect();
        suffix();
        inverse();
        pairs();
        idx.gtf.load_gtf(annotation,idx.genome);
        idx.release_resident();
        idx.gtf.unique_exons.clear();idx.gtf.unique_exons.shrink_to_fit();
        idx.build_junction_syncmers();idx.release_resident();
        idx.build_sec=omp_get_wtime()-start;
        publish(path);
    }
};
} // namespace construction
} // namespace vernier::index_stream
