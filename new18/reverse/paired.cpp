#include <sys/mman.h>
// At the upper end, handle A=(k^3 u^2)^2, C=y^6. Assert exact roots.
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
#ifdef NDEBUG
#error keep assertions enabled
#endif
using U=uint64_t;
// Derive each band from the argument-less compilation target.
#ifndef BITS
#define BITS 108
#endif
constexpr int edges[]={208064,233544,262144,289560};
static_assert(BITS>=106 && BITS<=108);
constexpr int M=edges[BITS-105], H=edges[BITS-106], bitcount=33;
constexpr U cap=U(M)*M*M, mask=(U(1)<<bitcount)-1;
constexpr int P[]={5,7,11,13,17,19,23,29,31,37,41,43};
constexpr int L=sizeof(P)/sizeof(int);
struct Test{U inv,maxq;};
vector<Test> primes;
vector<U> Y; U *possible;
vector<U> slots[L];
bool sf[M];
U isqrt(U n){
    U a=sqrt((double)n);while(a*a>n)--a;while((a+1)*(a+1)<=n)++a;return a;
}
bool power(U n){
    assert(n && n<(1ull<<60));
    n>>=__builtin_ctzll(n);
    for(Test p:primes){
        U t=n*p.inv;
        if(t<=p.maxq){
            n=t*p.inv;
            if(n>p.maxq)return false;
            while((t=n*p.inv)<=p.maxq)n=t;
        }
    }
    U s=isqrt(n);if(s*s==n)return true;
    U t=cbrt((double)n);while(t*t*t>n)--t;while((t+1)*(t+1)*(t+1)<=n)++t;
    return t*t*t==n;
}
void setup(){
    fill(begin(sf),end(sf),true);
    for(int p=2;p<=4096;++p){
        bool ok=true;
        for(int d=2;d*d<=p;++d)if(p%d==0)ok=false;
        if(!ok)continue;
        for(int i=p*p;i<M;i+=p*p)sf[i]=false;
        if(p>2){
            U v=p;for(int i=0;i<6;i++)v*=2-p*v;
            assert(p*v==1);
            primes.push_back({v,~U(0)/p});
        }
    }
    for(int y=H|1;y<M;y+=2)if(sf[y] && y%3)Y.push_back(U(y)*y*y);
    int words=(Y.size()+63)/64;
    for(int j=0;j<L;++j){
        int p=P[j], q=p*p;
        slots[j].assign(q*words,0);
        for(int a=0;a<q;a++){
            for(int i=0;i<int(Y.size());++i){
                int b=Y[i]%q;
                bool ok=(a%p || b%p) && ((a-b)%p || a==b) && ((a+b)%p || (a+b)%q==0);
                if(ok)slots[j][a*words+i/64]|=1ull<<(i%64);
            }
        }
    }
    possible=(U*)mmap(nullptr,(mask+1)/8,PROT_READ|PROT_WRITE,MAP_PRIVATE|MAP_ANONYMOUS,-1,0);assert(possible!=MAP_FAILED);madvise(possible,(mask+1)/8,MADV_HUGEPAGE);
    U n=0;
    for(int v=1;v<M;v+=2)if(sf[v]){
        U factor=U(v)*v*v,stop=isqrt((cap-1)/factor);
        for(U z=1;z<=stop;z+=2){
            U h=(factor*z*z>>1)&mask;
            possible[h>>6]|=1ull<<(h&63);++n;
        }
    }
    U used=0;for(U i=0;i<(mask+1)/64;++i)used+=__builtin_popcountll(possible[i]);
    cout<<"Y inputs "<<Y.size()<<" powers "<<n<<" bits "<<used<<endl;
    for(int i=1;i<200000;i+=2){
        int t=i;bool truth=true;
        for(int p=3;p*p<=t;p+=2){
            int e=0;while(t%p==0)t/=p,++e;
            if(e==1)truth=false;
        }
        if(t>1)truth=false;
        assert(power(i)==truth);
        if(truth)assert(possible[i>>7]>>(i>>1&63)&1);
    }
}
struct Result{
    U rows=0,tried=0,pass=0,marked=0,good=0,both=0,primitive=0;
    void add(const Result&q){rows+=q.rows;tried+=q.tried;pass+=q.pass;marked+=q.marked;good+=q.good;both+=q.both;primitive+=q.primitive;}
};
Result scan(int k,U lo,U hi){
    int words=(Y.size()+63)/64;
    U K=U(k)*k*k, stop=min(isqrt((cap-1)/(2*K))+1,hi);
    Result r;
    for(U u=lo|1;u<stop;u+=2){
        U T=K*u*u;
        if(T%3 && T%9!=1 && T%9!=8)continue;
        auto pos=upper_bound(Y.begin(),Y.end(),2*T)-Y.begin();
        if(pos==int(Y.size()))continue;
        r.rows++; r.tried+=Y.size()-pos;
        const U* sets[L];
        #pragma GCC unroll 12
        for(int i=0;i<L;i++)sets[i]=slots[i].data()+(T%(P[i]*P[i]))*words;
        for(int i=pos/64;i<words;++i){
            U bits=i==pos/64?(~U(0)<<(pos%64)):~U(0);
            #pragma GCC unroll 12
            for(int j=0;j<L;j++)bits&=sets[j][i];
            r.pass+=__builtin_popcountll(bits);
            while(bits){
                int p=i*64+__builtin_ctzll(bits);
                bits&=bits-1;
                U N=Y[p];
                U v=((N^T)&2)?N-T:N+T;
                U h=(v>>2)&mask;
                if(!((possible[h>>6]>>(h&63))&1))continue;
                ++r.marked;
                // Both odd parts must be powerful. After this second
                // residue check, classify both using exact arithmetic.
                U w=N+N-v;
                U h2=(w>>(__builtin_ctzll(w)+1))&mask;
                if(!((possible[h2>>6]>>(h2&63))&1))continue;
                if(!power(v))continue;
                ++r.good;
                if(!power((N-T)+(N+T)-v))continue;
                ++r.both;
                if(gcd(N,T)==1){
                    ++r.primitive;
                    #pragma omp critical
                    cout<<"primitive "<<k<<" "<<u<<" "<<N<<" "<<T<<endl;
                }
            }
        }
    }
    return r;
}
int main(){
    setup();
    int high=M;
    U maxu=M*U(M);
    vector<int> cuts={3,5,7,11,21,51,201,1001,10001,M};
    for(int q=1;q<int(cuts.size());q++){
        int low=cuts[q-1],highk=min(cuts[q],high);
        if(low>=highk)break;
        vector<tuple<int,U,U>> jobs;
        for(int k=low|1;k<highk;k+=2)if(sf[k]){
            U upper=min(maxu,isqrt((cap-1)/(2*U(k)*k*k))+1);
            for(U i=1;i<upper;i+=100000)
                jobs.emplace_back(k,i,min(i+100000,upper));
        }
        vector<Result> results(jobs.size());
        #pragma omp parallel for schedule(dynamic,1)
        for(unsigned i=0;i<jobs.size();++i)results[i]=apply(scan,jobs[i]);
        Result a;for(auto&b:results)a.add(b);
        cout<<low<<" "<<highk<<" "<<a.rows<<" "<<a.tried<<" "<<a.pass<<" "<<a.marked<<" "<<a.good<<" "<<a.both<<" "<<a.primitive<<endl;
    }
}
