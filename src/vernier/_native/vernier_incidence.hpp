#pragma once

// Upper bits encode the length, lower bits two bits per base. Pairs
// a substitution apart agree in one whole half of the sequence; a split
// lookup therefore needs only two keys per incident gene, not 3L postings
// lists for *all* genes. Both halves are recomputed from the full stored
// word, and the one differing base and the shared gene are checked exactly.
// An earlier parent may acquire another gene; index those incidences too.
class ParentIncidence {
    using U = uint32_t;
    using O = uint64_t;
    static constexpr size_t nil = SIZE_MAX;
    struct Node { size_t next; U parent, gene; };
    std::vector<Node> nodes;
    std::vector<size_t> head;
    static std::pair<O, O> parts(O word) {
        const unsigned shift = unsigned((word >> 58) & 30U);
        const O low = (O(1) << shift) - 1;
        return {(word & low) | (word & (~O(0) << 58)), (word & ~low) | (O(1)<<63)};
    }
    size_t slot(U gene, O half) const {
        return size_t(q_mix64(half ^ (O(gene) * 0x9e3779b97f4a7c15ULL))) & (head.size()-1);
    }
    static bool one(O a, O b) {
        const O x = a ^ b;
        if (!x || (x >> 58)) return false;
        const O y = (x | (x >> 1)) & 0x5555555555555555ULL;
        return (y & (y-1)) == 0;
    }
public:
    void build(size_t n) {
        nodes.clear(); head.clear();
        if (!n) return;
        nodes.reserve(2 * n);
        if (n > SIZE_MAX/4) throw std::length_error("Parent table too large");
        size_t cap=1; while (cap < 2*n) cap+=cap;
        head.assign(cap, nil);
    }
    void add(O word, U parent, U g) {
        if (word >> 63 || !(word >> 58)) return;
        const auto [left, right] = parts(word);
        for (O key : {left, right}) {
            size_t& first = head[slot(g,key)];
            nodes.push_back({first, parent, g});
            first = nodes.size()-1;
        }
    }
    template<class Genes, class Rows>
    U find(O word, const Genes& genes, const Rows& parents, U support) const {
        U best = UINT32_MAX;
        if (nodes.empty() || (word >> 63) || !(word >> 58)) return best;
        const auto [left, right] = parts(word);
        for (auto g : genes) for (O key : {left, right}) {
            for (size_t i = head[slot(g,key)]; i != nil; i = nodes[i].next) {
                const auto& n = nodes[i];
                if (n.gene != g || n.parent >= best) continue;
                const auto& p = parents[n.parent];
                if (p.orig_cnt >= support && one(p.umi_pk,word)) best = n.parent;
            }
        }
        return best;
    }
};

// One barcode: reads with the same word form an incidence graph with genes.
// Inside a component the order is the order of original record ids. Only
// roots acquiring a second component grow a private list; all other lists
// are views of three contiguous arrays or of an existing gene class.
template<class T> struct FamilyView {
    const std::vector<T>* table=nullptr;
    size_t pos=0,n=0;
    const T* begin() const { return table->data()+pos; }
    const T* end() const { return begin()+n; }
    const T& operator[](size_t i) const { return (*table)[pos+i]; }
    size_t size() const { return n; }
    bool empty() const { return n==0; }
    bool operator<(const FamilyView& b) const {
        return std::lexicographical_compare(begin(),end(),b.begin(),b.end());
    }
};
struct IncidenceGraph {
    using U=uint32_t; using O=uint64_t; using I=size_t;
    struct Row {
        O umi_pk;
        U orig_cnt;
        FamilyView<U> g_union;
        FamilyView<I> rec_ids;
    };
    std::vector<Row> pre_mols,mols;
    struct Added { std::vector<I> ids; std::vector<U> genes; };
    std::unordered_map<U,Added> joined;
    std::vector<I> records,owner,parent,component,id_cursor,g_cursor,order;
    struct Triple { O t[3]{}; O& operator[](unsigned j){return t[j];} };
    std::vector<Triple> simple;
    std::vector<U> genes,touched,used;
    using Pair=std::pair<O,I>;
    std::vector<Pair> words,tmp;
    ParentIncidence index;
    bool fallback=false;
    template<class R> void make(const R& input,const std::vector<PackedRec>& b,const MolAccumulator& acc,I ng) {
        pre_mols.clear();mols.clear();joined.clear();records.clear();genes.clear();words.clear();fallback=false;
        const I n=input.size();
        words.reserve(n);records.reserve(n);owner.resize(ng,SIZE_MAX);
        O diff=0;I last=0;bool asc=true;
        for (I id:input) {
            O u=b[id].umi_pk;
            if (!words.empty()) {diff|=u^words.front().first;asc&=last<id;}
            words.emplace_back(u,id);last=id;
        }
        // The two keys are (packed word, original record id). If the ids
        // already increase, stable byte passes over the varying word bytes
        // implement this exact ordering. Choose by the implied work count.
        unsigned passes=0;for(O d=diff;d;d>>=8)passes+=bool(d&255);
        unsigned levels=0;for(I k=n;k;k>>=1)++levels;
        if (!asc || (n+256)*passes*2 >= n*levels) std::sort(words.begin(),words.end());
        else if (passes) {
            tmp.resize(n);
            for(unsigned t=0;diff;diff>>=8,t+=8) if(diff&255) {
                I p[256]={};for(auto [v,id]:words)++p[(v>>t)&255];
                I s=0;for (auto& a:p) {const I old=a;a=s;s+=old;}
                for(const auto& k:words)tmp[p[(k.first>>t)&255]++]=k;
                words.swap(tmp);
            }
        }
        for(I at=0,to;at<n;at=to) {
            const O u=words[at].first;
            fallback|=(u>>63)!=0;
            const U eq=b[words[at].second].g_eq_id;
            bool one=true;to=at+1;
            while(to<n && words[to].first==u){one&=b[words[to].second].g_eq_id==eq;++to;}
            const auto& gseq=acc.gene_eq_pool[eq];
            if (one && (to==at+1 || std::adjacent_find(gseq.begin(),gseq.end(),[](U a,U b){return a>=b;})==gseq.end())) {
                const auto& g=gseq;
                pre_mols.push_back({u,U(to-at),{&g,0,g.size()},{&records,records.size(),to-at}});
                for(I j=at;j<to;++j)records.push_back(words[j].second);
                continue;
            }
            const I m=to-at;
            parent.resize(m);component.assign(m,SIZE_MAX);touched.clear();
            const auto root=[&](I i){
                while(parent[i]!=i){parent[i]=parent[parent[i]];i=parent[i];}
                return i;
            };
            for(I i=0;i<m;++i){
                parent[i]=i;
                for(U g:acc.gene_eq_pool[b[words[at+i].second].g_eq_id]){
                    if(owner[g]==SIZE_MAX){owner[g]=i;touched.push_back(g);}
                    else {const I a=root(i),d=root(owner[g]);parent[std::max(a,d)]=std::min(a,d);}
                }
            }
            const I start=pre_mols.size();
            for(I i=0;i<m;++i){
                I& row=component[root(i)];
                if(row==SIZE_MAX){row=pre_mols.size();pre_mols.push_back({u,0,{&genes},{&records}});}
                ++pre_mols[row].orig_cnt;
            }
            for(U g:touched)++pre_mols[component[root(owner[g])]].g_union.n;
            const I nr=pre_mols.size()-start;
            id_cursor.resize(nr);g_cursor.resize(nr);I next=records.size(),next_g=genes.size();
            for(I j=0;j<nr;++j){auto& a=pre_mols[start+j];
                a.rec_ids.n=a.orig_cnt;a.rec_ids.pos=id_cursor[j]=next;next+=a.rec_ids.n;
                a.g_union.pos=g_cursor[j]=next_g;next_g+=a.g_union.n;
            }
            records.resize(next);genes.resize(next_g);
            for(I i=0;i<m;++i)records[id_cursor[component[root(i)]-start]++]=words[at+i].second;
            for(U g:touched){genes[g_cursor[component[root(owner[g])]-start]++]=g;owner[g]=SIZE_MAX;}
            for(I j=start;j<pre_mols.size();++j){const auto& gv=pre_mols[j].g_union;
                std::sort(genes.begin()+gv.pos,genes.begin()+gv.pos+gv.n);
            }
        }
        const I count=pre_mols.size();order.resize(count);std::iota(order.begin(),order.end(),I(0));
        const O mask=~(O(1)<<63);
        auto less=[&](I i,I j){
            const auto& a=pre_mols[i];const auto& d=pre_mols[j];
            if(a.orig_cnt!=d.orig_cnt)return a.orig_cnt>d.orig_cnt;
            if(a.umi_pk!=d.umi_pk){
                if(!(a.umi_pk&d.umi_pk&~mask))return a.umi_pk<d.umi_pk;
                const int c=acc.umi_fallback_pool[a.umi_pk&mask].compare(acc.umi_fallback_pool[d.umi_pk&mask]);
                if(c!=0)return c<0;
            }
            return a.g_union<d.g_union;
        };
        std::sort(order.begin(),order.end(),less);
        mols.reserve(count);I mass=0;
        for(I i:order){const Row& x=pre_mols[i];if(x.orig_cnt<2)break;mass+=x.g_union.size();}
        index.build(mass);
    }
    void put(const Row& r){
        const U mid=U(mols.size());mols.push_back(r);
        if(r.orig_cnt>=2)for(U g:r.g_union)index.add(r.umi_pk,mid,g);
    }
    void absorb(U mid,const Row& c){
        auto& p=mols[mid];auto& v=joined[mid];
        if(v.ids.empty())v.ids.assign(p.rec_ids.begin(),p.rec_ids.end());
        v.ids.insert(v.ids.end(),c.rec_ids.begin(),c.rec_ids.end());p.rec_ids={&v.ids,0,v.ids.size()};
        if(std::includes(p.g_union.begin(),p.g_union.end(),c.g_union.begin(),c.g_union.end()))return;
        if(v.genes.empty())v.genes.assign(p.g_union.begin(),p.g_union.end());
        for(U g:c.g_union){
            auto a=std::lower_bound(v.genes.begin(),v.genes.end(),g);
            if(a!=v.genes.end()&&*a==g)continue;
            v.genes.insert(a,g);index.add(p.umi_pk,mid,g);
        }
        p.g_union={&v.genes,0,v.genes.size()};
    }
};
