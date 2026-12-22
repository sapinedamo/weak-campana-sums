// Sequential controls for the integer kernels. See kernel_audit.py.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <numeric>
#include <random>
#include <vector>

using Wide = unsigned __int128;
using Word = unsigned long long;
struct Index {unsigned x=0, y=0;} blockIdx, threadIdx;
#define __global__
#define __device__
#define __forceinline__ inline
inline Word __umul64hi(Word x,Word y){return Word((Wide(x)*y)>>64);}
inline unsigned __ffs(unsigned x){return x ? __builtin_ctz(x)+1 : 0;}
inline unsigned __ffsll(Word x){return x ? __builtin_ctzll(x)+1 : 0;}
inline unsigned __popc(unsigned x){return __builtin_popcount(x);}
inline unsigned atomicAdd(unsigned* p,unsigned n){unsigned t=*p; *p+=n;return t;}
#include "device.inc"

static_assert(sizeof(U)==8 && sizeof(I)==4 && sizeof(Wide)==16);
X limbs(Wide v){return {U(v),U(v>>64)};}
Wide wide(U l,U h){return (Wide(h)<<64)|l;}
Wide fourth(Wide x){return x*x*x*x;}
std::mt19937_64 rnd(2901707);
Wide random128(){return wide(rnd(),rnd());}
std::vector<I> primes, qs, cs, rough;
I bin2[128][128],bin3[128][128];
std::vector<I> edge2,edge3,f2,f3;

I modpow(I x,I e,I p){
    I r=1;
    while(e){ if(e&1)r=r*x%p; x=x*x%p; e>>=1; }
    return r;
}
void setup(){
    for(I p=3;p<128;p+=2){
        bool ok=true;
        for(I d=2;d*d<=p;d++)if(p%d==0)ok=false;
        if(ok)primes.push_back(p);
    }
    for(auto it=primes.rbegin();it!=primes.rend();++it){
        I p=*it;
        if(qs.size()<24)qs.push_back(p);
        if(cs.size()<14 && p%3==1)cs.push_back(p);
        for(I k:{2u,3u}){
            if((p-1)%k)continue;
            std::vector<I> v;
            for(I i=1;i<p;++i)v.push_back(modpow(i,(p-1)/k,p));
            std::sort(v.begin(),v.end());
            v.erase(std::unique(v.begin(),v.end()),v.end());
            assert(v.size()==k);
            auto table=k==2?bin2:bin3;
            for(I i=1;i<p;++i)
                table[p][i]=std::lower_bound(v.begin(),v.end(),modpow(i,(p-1)/k,p))-v.begin();
        }
    }
    assert(qs.size()==24 && cs.size()==14 && primes.size()==30);
}
template<typename T> I sig(T v,I k){
    I t=0;
    if(k==2)for(I p:qs)t=t*2+bin2[p][v%p];
    else for(I p:cs)t=t*3+bin3[p][v%p];
    return t;
}
void arithmetic(){
    for(I n=0;n<40000;++n){
        Wide x=n<256 ? Wide(n) : random128();
        if(n>=256 && n<512)x=~Wide(n-256);
        X m=limbs(x);
        assert(key2(m)==sig(x,2) && key3(m)==sig(x,3));
        I p=1+rnd()%ROUGH_LIMIT;
        assert(factor(m,p)==(x%p==0));
    }
    for(I p:primes){
        Wide a=1;
        for(int j=0;j<7;++j)a*=2-p*a;
        assert(a*p==1);
        Wide g=~Wide(0)/p;
        X ca=limbs(a),cg=limbs(g);
        for(I j=0;j<2000;++j){
            Wide x=random128();
            if(j%3==1)x=x/p*p;
            if(j%3==2)x=x/p/p*p*p;
            if(!j)x=g*p;
            assert(x);
            X m=limbs(x);
            bool keep=strip(m,ca.l,ca.h,cg.l,cg.h);
            unsigned e=0;
            while(x%p==0){x/=p;++e;}
            assert(keep==(e!=1) && x==wide(m.l,m.h));
        }
    }
    std::puts("key and divisibility checks 40000, exact stripping checks 60000");
}
void rough_tables(){
    std::vector<bool> live(ROUGH_LIMIT+1,true);
    for(I p:primes)for(I t=p;t<=ROUGH_LIMIT;t+=2*p)live[t]=false;
    for(I i=1;i<=ROUGH_LIMIT;i+=2)if(live[i])rough.push_back(i);
    std::printf("rough limit %u size %zu maximum %u\n",ROUGH_LIMIT,rough.size(),rough.back());
    for(I k:{2u,3u}){
        auto& edge=k==2?edge2:edge3;
        auto& fact=k==2?f2:f3;
        edge.resize((k==2?16777216:4782969)+1);
        fact.resize(rough.size());
        std::vector<I> key(rough.size());
        for(I i=0;i<rough.size();++i){
            U r=rough[i]; key[i]=sig(k==2?r:r*r,k); ++edge[key[i]+1];
        }
        std::partial_sum(edge.begin(),edge.end(),edge.begin());
        auto cursor=edge;
        for(I i=0;i<rough.size();++i)
            fact[cursor[key[i]]++]=rough[i];
        for(I i=0;i+1<edge.size();++i)assert(cursor[i]==edge[i+1]);
    }
}
#define TABLES edge2.data(),f2.data(),edge3.data(),f3.data()
bool full(Wide n){
#if FULL_FAST
    return maybe<true>(limbs(n),TABLES);
#else
    return maybe(limbs(n),TABLES);
#endif
}
void powers(){
    assert(full(Wide(1)<<64) && full(Wide(1)<<127) && full(4));
    for(I i=0;i<12000;++i){
        Wide b=1+rnd()%ROUGH_LIMIT,d=1+rnd()%ROUGH_LIMIT;
        assert(full(b*b*d*d*d));
        b=rough[rnd()%rough.size()]; d=rough[rnd()%rough.size()];
        Wide x=b*b*d*d*d;
        assert(full(x));
#if FULL_FAST
        assert(maybe<false>(limbs(x),TABLES));
#endif
        I p=primes[i%primes.size()];
        assert(!full(d*d*p));
    }
    std::puts("constructed powerful checks 24003, exact first-order rejections 12000");
}
void positions(I step){
    std::vector<Row> rows;
    std::vector<I> owner,base,ids;
    std::vector<U> expected;
    std::vector<int> mask;
    std::vector<I> lengths={1,2,31,32,33,63,64,65,127,128,129,255,256,257,511,512,513,1055};
    for(I j=0;j<lengths.size();++j){
        Wide w=1;
        I lo=3990000001u-1000001u*j*2;
#if !FULL_FAST
        if(j%3==1)w=3125,lo=10000001;
        if(step==18 && j%3==2){w=1;for(int e=0;e<42;++e)w*=3;lo=3001;}
#endif
        while(std::any_of(primes.begin(),primes.end(),[&](I p){return lo%p==0;}))lo+=2;
        U h=U(lo)+step*(lengths[j]-1)+1;
        assert(h+256*step < (U(1)<<32));
        assert(fourth(h)<~Wide(0)/w);
        I p=primes[2+j%28];
        Wide planted=(j%2)?4*Wide(p)*p*131*131*131:8*Wide(131)*131*131;
        if(!j)planted=Wide(1)<<64;
        assert(w*fourth(lo)>planted);
        Wide c=w*fourth(lo)-planted;
        rows.push_back({U(c),U(c>>64),U(w),U(w>>64),lo,I(h)});
        base.push_back(owner.size());
        owner.insert(owner.end(),(lengths[j]+255)/256,j);
        ids.push_back(j);
        mask.resize(256*owner.size(),-1);
        for(I index=0;index<lengths[j];++index){
            I x=lo+step*index;
            Wide v=w*fourth(x)-c;
            bool alive=true,square=false;
#if FULL_FAST
            for(I t:primes)if(t>5){
                if(x%(t*t)==0 || (x%t==0 && c%t==0) || (v%t==0 && v%(t*t)!=0))
                    alive=false;
                if(v%(t*t)==0)square=true;
            }
#endif
            if(alive){
                mask[base.back()*256+index]=int(square);
                if(full(v))expected.push_back(U(j)<<32|x);
            }
            if(!index)assert(alive && full(v));
        }
    }
    I stat[4]={}, n=owner.size();
    std::vector<U> out(n*256);
#if FULL_FAST
    assert(step==450);
    std::vector<I> large(primes.begin()+2,primes.end()), offset,ys;
    I total=0;
    for(I p:large){offset.push_back(total);total+=p*p;}
    assert(total==138796);
    for(auto r:rows)for(I p:large)ys.push_back(wide(r.cl,r.ch)%(p*p));
    std::vector<Masks> table(rows.size()*total);
    for(I id=0;id<ys.size();++id){
        blockIdx.y=id;
        I p=large[id%28];
        for(I i=0;i<p*p;++i){
            blockIdx.x=i/256;threadIdx.x=i%256;
            prepare(ys.data(),large.data(),offset.data(),table.data());
        }
    }
    std::vector<I> pos(256*n);
    std::vector<I> schedule(((n*8+255)/256)*256);
    std::iota(schedule.begin(),schedule.end(),0);
    std::shuffle(schedule.begin(),schedule.end(),rnd);
    for(I i:schedule){
        blockIdx.x=i/256;threadIdx.x=i%256;
        filter32(rows.data(),owner.data(),base.data(),ids.data(),table.data(),n,stat,pos.data());
    }
    std::vector<int> seen(n*256,-1);
    for(I i=0;i<stat[2]+stat[3];++i){
        bool right=i>=stat[2];
        I index=pos[right?256*n-1-(i-stat[2]):i];
        assert(index<seen.size() && seen[index]==-1);
        seen[index]=int(right);
    }
    assert(mask==seen);
    std::printf("mask positions %zu, live without and with square %u %u\n",
                std::accumulate(lengths.begin(),lengths.end(),std::size_t(0)),stat[2],stat[3]);
    for(I i=0;i<256*n;++i){
        blockIdx.x=i/256;threadIdx.x=i%256;
        sweep(rows.data(),owner.data(),base.data(),n,stat,out.data(),TABLES,pos.data());
    }
#else
    for(I i=0;i<256*n;++i){
        blockIdx.x=i/256;threadIdx.x=i%256;
        sweep(rows.data(),owner.data(),base.data(),step,stat,out.data(),TABLES);
    }
#endif
    assert(!stat[0]);
    out.resize(stat[1]);std::sort(out.begin(),out.end());
    assert(out==expected && out.size()>=rows.size());
    std::printf("controlled step %u rows %zu blocks %u returned %zu\n",step,rows.size(),n,out.size());
}
int main(){
    setup();arithmetic();rough_tables();powers();
#if !FULL_FAST
    positions(18);
#endif
    positions(450);
    std::puts("all CPU kernel controls passed");
}
