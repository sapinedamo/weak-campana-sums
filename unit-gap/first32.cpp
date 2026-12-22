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
    vector<bool> composite(200001);
    int n=0;
    for(unsigned p=2;p5(p)<=(U(1)<<h);p++) if(!composite[p]){
        mpz_mul_ui(P,P,p);n++;if(p>2 && n<=32)small.emplace_back(p);
        if(p<=200000/p)for(unsigned j=p*p;j<=200000;j+=p)composite[j]=true;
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
            if(hi>lo)bases.push_back({b,lo+(b==1 && lo==0),hi});
            count+=hi-lo;
        }
    }
    printf("bits [%d,%d), all cube-full excluding 1=%lu, noncubes=%lu, bases=%lu\n",l,h,count-(l==0),count-root3(L)+root3(D),bases.size());
    return count-root3(L)+root3(D);
}
inline bool pass(U x){
    if((x&3)==2)return false;
    for(auto t:small)if(t.divides(x)&&!t.divides(x*t.inv))return false;
    return true;
}
int main(int argc,char**argv){
    int h=atoi(argv[1]); init(h);makebases(h,0);
    u64 su=0,after=0;
    // Dynamic scheduling across independent blocks for each base, including cubes.
    vector<Base> jobs;
    for(auto [b,l,r]:bases)
        for(int i=l;i<r;i+=1000000)jobs.push_back({b,i,min(r,i+1000000)});
    #pragma omp parallel for schedule(dynamic,32) reduction(+:su,after)
    for(int i=0;i<int(jobs.size());++i){
        auto [b,l,r]=jobs[i];
        int c=0;
        for(int j=l+1;j<=r;++j){
            U w=b*p3(j);
            c+=pass(w-1);c+=pass(w+1);
        }
        su+=r-l;after+=c;
    }
    printf("h=%d tested=%lu signed=%lu after32=%lu\n",h,su,2*su,after);
}
