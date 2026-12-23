// g++ -O3 -std=c++17 fourth.cpp -o fourth
// Test the odd part of x^4+1. No floating-point decisions.
#include <cassert>
#include <cstdio>
#include <cstdint>
#include <vector>
#include <cmath>
using namespace std;
#ifdef NDEBUG
#error Assertions required
#endif
using U=__uint128_t;
constexpr U square(U k){return k*k;}
constexpr U cube(U k){return k*k*k;}
bool power(U n){
 uint64_t t=sqrtl(n);
 while(square(t)>n)--t;
 while(square(t+1)<=n)++t;
 if(square(t)==n)return true;
 t=cbrtl(n);
 while(cube(t)>n)--t;
 while(cube(t+1)<=n)++t;
 return cube(t)==n;
}
int main(){
 constexpr unsigned L=132000;
 static_assert(square(L)*cube(L)>(U(1)<<84));
 vector<bool> composite(L+1);
 struct test{unsigned p;U i,b;};
 vector<test> list;
 for(unsigned p=2;p<=L;++p)if(!composite[p]){
   for(uint64_t j=uint64_t(p)*p;j<=L;j+=p)composite[j]=true;
   if(p%8!=1)continue;
   U i=1;for(int j=0;j<7;++j)i*=2-i*p;
   assert(i*p==1);list.push_back({p,i,~U(0)/p});
 }
 unsigned tests[2]={},rough[2]={},hits[2]={};
 for(unsigned x=2;x<(1u<<21);++x){
   auto s=x%2;tests[s]++;
   U n=(square(square(x))+1)>>s;
   assert(n&1);bool ok=true;
   for(auto a:list){
     U w=n*a.i;
     if(w>a.b)continue;
     n=w;w=n*a.i;
     if(w>a.b){ok=false;break;}
     do {n=w;w=n*a.i;}while(w<=a.b);
   }
   if(!ok)continue;
   ++rough[s];
   if(power(n)){printf("exception %u\n",x);hits[s]++;}
 }
 printf("primes %zu\n",list.size());
 for(int i=0;i<2;++i)printf("parity %d tested %u remaining %u hits %u\n",i,tests[i],rough[i],hits[i]);
}
