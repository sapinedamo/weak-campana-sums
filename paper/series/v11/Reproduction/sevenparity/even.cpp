// Full m=5 domain, both signs. g++ -O3 -std=c++17 -fopenmp even.cpp -o even
// python3 -B rows.py REPOSITORY_ROOT --emit | ./even
#include <iostream>
#include <vector>
#include <array>
#include <cassert>
#include <cstdint>
#include <algorithm>
#include <numeric>
#include <omp.h>
using namespace std;
using U=__uint128_t;
using u64=uint64_t;
using u32=uint32_t;
constexpr unsigned pp[]={3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127};
constexpr unsigned cp[]={7,13,19,31,37,43,61,67,73,79,97,103,109,127};
struct Segment{u64 i,q,a,b,d,h,l;};
constexpr U inv(U p) {U x=1;for(int i=0;i<7;i++)x*=2-p*x;return x;}
template<unsigned p> inline bool strip(U& x) {
   constexpr U r=inv(p),m=U(-1)/p;
   U y=x*r;
   if(y<=m){ y*=r; if(y>m)return false;x=y;while((y=x*r)<=m)x=y;}
   return true;
}
template<int j=0> inline bool sieve(U& x){
    if constexpr(j==30)return true;
    else return strip<pp[j]>(x)&&sieve<j+1>(x);
}
unsigned char ch2[128][128],ch3[128][128];
u32 power(u32 x,u32 a,u32 p){u32 s=1;while(a--)s=s*x%p;return s;}
template<unsigned p> inline u32 residue(U v){
   constexpr u64 a=(1ull<<32)%p,b=a*a%p,c=b*a%p;
   return (u64(u32(v))+a*u32(v>>32)+b*u32(v>>64)+c*u32(v>>96))%p;
}
template<unsigned k,int j=0> inline unsigned key(U x){
    if constexpr (j==(k==2?19:12))return 0;
    else {constexpr u32 p=k==2?pp[j]:cp[j];return (k==2?ch2:ch3)[p][residue<p>(x)]+k*key<k,j+1>(x);}
}
vector<u32> L2[1<<19],L3[531441];
void setup(){
   for(auto p:pp)for(u32 j=1;j<p;j++){
      ch2[p][j]=(power(j,(p-1)/2,p)==1?0:1);
      if(p%3==1){
         u32 r=power(j,(p-1)/3,p);
         ch3[p][j]=r==1?0:(r<r*r%p?1:2);
      }
   }
   for(u64 z=1;z<(1<<20);z+=2){
       bool ok=true;for(u32 p:pp)if(z%p==0){ok=false;break;}
       if(ok){L2[key<2>(z)].push_back(z);L3[key<3>(z*z)].push_back(z);}
   }
}
template<int k> inline bool exact(U x){
    u64 l=0,r=1ull<<((100+k-1)/k);
    while(l+1<r){u64 m=(l+r)/2;U y=U(m)*m*(k==2?1:m);
       if(y==x)return true;
       if(y<x)l=m;else r=m;
    }
    return false;
}
bool full(U J){
    if(!sieve(J))return false;
    for(u64 z:L2[key<2>(J)]){
        u64 m=z*z*z;
        if(J%m==0&&exact<2>(J/m))return true;
    }
    for(u64 z:L3[key<3>(J)]){
        u64 m=z*z;
        if(J%m==0&&exact<3>(J/m))return true;
    }
    return false;
}
string num(U x){return x<10?string(1,char('0'+x)):num(x/10)+char('0'+x%10);}
int main(){
    setup();
    for(unsigned i=1;i<50000;i+=2){
        unsigned y=i;bool yes=true;
        for(unsigned p=3;p<=y;p+=2)if(y%p==0){
            y/=p;if(y%p)yes=false;while(y%p==0)y/=p;
        }
        assert(yes==full(i));
    }
    vector<Segment> items;Segment t;
    while(cin>>t.i>>t.q>>t.a>>t.b>>t.d>>t.h>>t.l)items.push_back(t);
    u64 total=0,powerful=0,primitive=0,old=0;
    double start=omp_get_wtime();
    #pragma omp parallel for schedule(dynamic,16) reduction(+:total,powerful,primitive,old)
    for(size_t j=0;j<items.size();j++){
       auto [i,q,a,b,d,h,l]=items[j];U C=(U(h)<<64)+l;
       for(u64 x=a;x<=b;x+=d){
           U A=U(32)*q*x*x*x*x;
           total++;
           if(A<=C)continue;
           for(int sign:{-1,1}){
               U J=sign==1?A+C:A-C;
               if(!full(J))continue;
               powerful++;old+=i>=704||C>=(U(1)<<82);
               U r=A,s=C;while(s){U tmp=r%s;r=s;s=tmp;}
               primitive+=r==1;
               #pragma omp critical
               cout<<"found "<<i<<" "<<num(A)<<" "<<sign<<" "<<num(C)<<" "<<num(r)<<endl;
           }
       }
       if(j%20000==0){
           #pragma omp critical
           cerr<<"segment "<<j<<" of "<<items.size()<<" sec "<<omp_get_wtime()-start<<endl;
       }
    }
    cout<<"positions "<<total<<" powerful "<<powerful<<" earlier subdomain "<<old<<" primitive "<<primitive<<endl;
    assert(total==3842266125ull&&old==26&&primitive==0);
}
