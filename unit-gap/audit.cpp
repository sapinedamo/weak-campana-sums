// Independent finite audit for positive neighbours of cube-full noncubes, both signs.
// g++ -O3 -march=native -fopenmp -std=c++17 audit.cpp -lgmp -o audit
// OMP_NUM_THREADS=7 ./audit 83      or ./audit 84 83 for the complementary band
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <string>
#include <vector>
#include <gmp.h>
#include <omp.h>
using namespace std;
using u64 = uint64_t;
using U = __uint128_t;
static constexpr U MAXNUM = ~U(0);
U p3(U a){return a*a*a;}
U p4(U a){return a*a*a*a;}
U p5(U a){return a*a*a*a*a;}
string out(U x){string s; do{s=char('0'+x%10)+s;x/=10;}while(x); return s;}
// For 0<=n<2^128 and p odd, p divides n iff (n/p mod 2^128) <= floor((2^128-1)/p).
struct Test{
    U inv,bound;
    Test(unsigned p):inv(1),bound(MAXNUM/p){for(int i=0;i<7;++i)inv*=2-inv*p;assert(inv*p==1);}
    bool divides(U n) const{return n*inv<=bound;}
};
vector<Test> small;
mpz_t P;
void init(int h){
    mpz_init_set_ui(P,1);
    vector<bool> composite(262145);
    int n=0;
    for(unsigned p=2;p5(p)<=(U(1)<<h);p++) if(!composite[p]){
        mpz_mul_ui(P,P,p);n++;if(p>2 && n<=32)small.emplace_back(p);
        if(p<=262144/p)for(unsigned j=p*p;j<=262144;j+=p)composite[j]=true;
    }
}
int root3(U a){
    int r=(int)cbrt((long double)a);
    while(p3(r)>a)--r;
    while(p3(r+1)<=a)++r;
    return r;
}
bool isc(U n){return p3(root3(n))==n;}
bool iss(U n){
    u64 a=(u64)sqrt((long double)n);
    while(U(a)*a>n)--a;
    while(U(a+1)*(a+1)<=n)++a;
    return U(a)*a==n;
}
struct Base{U b;int lo,hi;};
vector<Base> bases;
// Loop over squarefree v,u and the entire interval of z. No coprimality condition on z.
u64 makebases(int h,int l){
    U L=(U(1)<<h)-1,D=(U(1)<<l)-1;
    int lim=1<<((h+3)/4);
    vector<bool> sq(lim+1,true);
    for(int i=2;i<=lim/i;i++)for(int k=i*i;k<=lim;k+=i*i)sq[k]=false;
    u64 count=0;
    for(int v=1;p5(v)<=L;v++)if(sq[v]){
        U V=p5(v),M=L/V;
        for(int u=1;p4(u)<=M;u++)if(sq[u]&&gcd(u,v)==1){
            U b=p4(u)*V;
            int hi=root3(L/b),lo=root3(D/b);
            if(b!=1&&hi>lo)bases.push_back({b,lo,hi});
            count+=hi-lo;
        }
    }
    printf("bits [%d,%d), all cube-full excluding 1=%lu, noncubes=%lu, bases=%lu\n",l,h,count-(l==0),count-root3(L)+root3(D),bases.size());
    return count-root3(L)+root3(D);
}
constexpr int N=1024;
struct Tree{
    mpz_t a[2*N]; U inputs[N];
    int n=0;
    u64 after=0,good=0,hits=0,total=0;
    Tree(){for(auto &z:a)mpz_init(z);}
    ~Tree(){for(auto &z:a)mpz_clear(z);}
    void flush(){
        if(!n)return;
        for(int i=0;i<n;i++)mpz_import(a[N+i],2,-1,8,0,0,&inputs[i]);
        for(int i=n;i<N;i++)mpz_set_ui(a[N+i],1);
        for(int i=N-1;i>0;i--)mpz_mul(a[i],a[2*i],a[2*i+1]);
        mpz_mod(a[1],P,a[1]);
        for(int i=2;i<N;i++)mpz_mod(a[i],a[i/2],a[i]);
        for(int i=0;i<n;i++){
            U j=inputs[i];
            // gcd(J,P mod parent) = gcd(J,P), since J divides parent.
            mpz_ptr g=a[N+i]; mpz_gcd(g,g,a[(N+i)/2]);
            if(mpz_cmp_ui(g,1)==0)good++;
            else{
                if(mpz_sizeinbase(g,2)>44)continue;
                const u64 d=mpz_get_ui(g);
                if(j%(U(d)*d))continue;
                j/=U(d)*d;
                for(u64 b=d;b!=1;){
                    b=gcd((u64)(j%b),b);j/=b;
                }
            }
            if(!iss(j)&&!isc(j))continue;
            hits++;printf("powerful neighbour J=%s\n",out(inputs[i]).c_str());
        }
        n=0;
    }
    void add(U j){
        if((j&3)==2)return;
        for(auto t:small)if(t.divides(j)&&!t.divides(j*t.inv))return;
        after++;
        inputs[n++]=j;
        if(n==N)flush();
    }
};
int main(int argc,char**argv){
    setbuf(stdout,NULL);
    int h=(argc>1?atoi(argv[1]):83),l=(argc>2?atoi(argv[2]):0);
    assert(h>=16&&h<=88&&l>=0&&l<h);
    init(h); auto target=makebases(h,l);
    if(argc>3)return 0;
    printf("primorial bits=%lu, threads=%d\n",mpz_sizeinbase(P,2),omp_get_max_threads());
    u64 after=0,good=0,hits=0,total=0;
    double start=omp_get_wtime();
    #pragma omp parallel reduction(+:total,hits,good,after)
    {
        Tree t;
        #pragma omp for schedule(dynamic,2) nowait
        for(int i=0;i<int(bases.size());i++){
            auto [b,lo,hi]=bases[i];
            for(int k=lo+1;k<=hi;k++){
                U x=b*p3(k);
                t.add(x-1);t.add(x+1);
            }
            t.total+=hi-lo;
        }
        t.flush();total+=t.total;after+=t.after;good+=t.good;hits+=t.hits;
    }
    printf("bits [%d,%d) noncubes tested=%lu signs=%lu after=%lu coprime=%lu hits=%lu seconds=%.3f\n",l,h,total,2*total,after,good,hits,omp_get_wtime()-start);
    assert(total==target&&hits==0);mpz_clear(P);
}
