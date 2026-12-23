// g++ -O3 -std=c++17 fourth_check.cpp -o fourth_check
// Deterministic CPU check with an independent root enumeration.
#include <bits/stdc++.h>
using namespace std;
#ifdef NDEBUG
#error Keep assertions
#endif
using U=__uint128_t;
using u=uint64_t;
constexpr int B=27,N=1<<B,L=1<<22;
static_assert(5*22>=4*B && B<32);
u expmod(u b,int e,u p){
    u a=1;
    while(e){if(e&1)a=a*b%p;b=b*b%p;e/=2;}
    return a;
}
bool check(U a){
    u r=sqrtl(a);
    while(U(r)*r>a)--r;
    while(U(r+1)*(r+1)<=a)++r;
    if(U(r)*r==a)return true;
    r=cbrtl(a);
    while(U(r)*r*r>a)--r;
    while(U(r+1)*(r+1)*(r+1)<=a)++r;
    return U(r)*r*r==a;
}
int main(){
    vector<unsigned char> marked(N),comp(L+1);
    unordered_map<int,U> values;
    int count=0;
    for(int p=2;p<=L;++p){
        if(comp[p])continue;
        for(u a=u(p)*p;a<=L;a+=p)comp[a]=1;
        if(p%8!=1)continue;
        ++count;
        u g=2;
        while(expmod(g,(p-1)/2,p)!=p-1)++g;
        u z=expmod(g,(p-1)/8,p),r=z;
        for(int j=0;j<4;++j,r=(r*z%p)*z%p){
            assert(expmod(r,4,p)==p-1);
            for(u x=r;x<N;x+=p){
                if(marked[x])continue;
                U n=(U(x)*x*x*x+1)>>(x&1);
                if(n%(u(p)*p)!=0){marked[x]=1;continue;}
                if(values.count(x))n=values.at(x);
                assert(n%(u(p)*p)==0);
                do{n/=p;}while(n%p==0);
                values[x]=n;
            }
        }
    }
    cout<<"primes "<<count<<endl;
    int t[2]={},w[2]={},hit[2]={};
    for(u x=2;x<N;++x)if(!marked[x]){
        t[x&1]++;
        U n=(U(x)*x*x*x+1)>>(x&1);
        if(values.count(x)){w[x&1]++;n=values.at(x);}
        if(check(n)){cout<<"hit "<<x<<endl;hit[x&1]++;}
    }
    for(int i=0;i<2;++i)cout<<"parity "<<i<<" tested "<<N/2-1<<" retained "<<t[i]<<" stripped "<<w[i]<<" hits "<<hit[i]<<endl;
    assert(!hit[0]&&!hit[1]);
}
