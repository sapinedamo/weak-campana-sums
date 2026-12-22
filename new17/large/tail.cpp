// Exact signed tail verification with periodic bit masks and GMP final checks.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <utility>
#include <gmpxx.h>
using W=uint64_t;
constexpr int block=128;
#ifndef DENOM
#define DENOM 1
#endif
constexpr int denominator=DENOM;
#ifdef EVEN_A
constexpr int step=8,offset=1;
#else
constexpr int step=4,offset=2;
#endif
template<int q> int pow5(int x) {
 int s=x*x%q;
 return s*s%q*x%q;
}
// Each mask uses q consecutive 64-bit words and a repeated suffix.
// The word index is allowed to be negative for the difference.
template<int q> struct Filter {
 alignas(64) W table[q][q+block]{};
 bool any[q]{};
 bool ok[q][q]{};
 Filter(){
  bool square[q]{};
  for(int i=0;i<q;i++)square[i*i%q]=true;
  int p=(q==9 ? 3 : q==25 ? 5 : q==49 ? 7 : q);
  for(int a=0;a<q;a++){
   for(int v=0;v<q;v++){
    int t=pow5<q>(v)*(denominator%q)%q;
    if(v%p==0 && (a%p==0 || q==25 || denominator%p==0))continue;
    if(q!=p && v==0)continue;
    if(q==25 && (a==t || a==2*t%25 || a==13*t%25))continue;
    ok[a][v]=square[(a+t)%q];any[a]|=ok[a][v];
   }
   for(int j=0;j<q*64;j++)if(ok[a][(step*j+offset)%q])table[a][j/64]|=W(1)<<(j%64);
   for(int j=q;j<q+block;j++)table[a][j]=table[a][j-q];
  }
 }
};
template<int q> static const Filter<q> filter{};
// The long band uses m^6 u^5. Elsewhere u includes the fifth root of X/a_A.
template<int q> int residue(int m,int u){
 int a=m%q;
#ifdef PURE
 a=a*a%q; a=a*a%q*a%q;
#endif
 return a*pow5<q>(u%q)%q;
}
struct Job { int m,u,lo,hi; };
struct Count {
 W rows=0, candidates=0, masked=0, checked=0, squares=0, checksum=0;
 Count& operator+=(const Count &c){
  rows+=c.rows;candidates+=c.candidates;masked+=c.masked;checked+=c.checked;squares+=c.squares;checksum+=c.checksum;
  return *this;
 }
};
int floordiv(int a,int b){return a/b-(a%b<0);}
template<int q> const W *start(int id,int m,int u){
 return filter<q>.table[residue<q>(m,u)]+(id%q+q)%q;
}
template<class... T> inline void sieve(W *out, T...ptrs){
 #pragma omp simd
 for(int i=0;i<block;i++)out[i]=(ptrs[i]&...);
}
template<int... Q> void scan(Job r,Count& count,bool control,std::integer_sequence<int,Q...>){
 alignas(64) W bits[block];
 int m=r.m,u=r.u;
 bool maybe=(filter<Q>.any[residue<Q>(m,u)]&&...);
 for(int sign: {1,-1}){
  int lower=(sign==1 ? r.lo : -r.hi),upper=(sign==1 ? r.hi : -r.lo);
  int l=-floordiv(offset-lower,step),h=floordiv(upper-offset,step)+1;
  count.candidates+=h-l;
  if(!maybe&&!control)continue;
  for(int id=floordiv(l,64);id*64<h;id+=block){
   // Intersect 8192 signed progression indices and clip each survivor below.
   sieve(bits,start<Q>(id,m,u)...);
   if(control){
    for(int i=0;i<block*64;i++){
     int v=step*(id*64+i)+offset;
     bool direct=(filter<Q>.ok[residue<Q>(m,u)][(v%Q+Q)%Q] && ...);
     if(direct!=bool((bits[i/64]>>(i%64))&1))std::abort();
    }
   }
   for(int i=0;i<block;i++){
    W a=bits[i];
    while(a){
     int j=64*(id+i)+__builtin_ctzll(a);a&=a-1;
     if(j<l || j>=h)continue;
     ++count.masked;
     int v=step*j+offset;
     count.checksum+=W(v)*W(m)+u;
#define CHECK(q) if(!filter<q>.ok[residue<q>(m,u)][(v%q+q)%q])continue
     CHECK(73);CHECK(79);CHECK(83);CHECK(89);CHECK(97);CHECK(101);CHECK(103);CHECK(107);
     CHECK(109);CHECK(113);CHECK(127);CHECK(131);CHECK(137);CHECK(139);CHECK(149);CHECK(151);
     CHECK(157);CHECK(163);CHECK(167);CHECK(173);CHECK(179);CHECK(181);CHECK(191);CHECK(193);
#undef CHECK
     ++count.checked;
     mpz_class X,U,V;
     #ifdef PURE
     mpz_ui_pow_ui(X.get_mpz_t(),m,6);
#else
     X=m;
#endif
     mpz_ui_pow_ui(U.get_mpz_t(),u,5);
     mpz_ui_pow_ui(V.get_mpz_t(),std::abs(v),5);
     mpz_class J=X*U+denominator*(v>0 ? V : -V);
     if(mpz_perfect_square_p(J.get_mpz_t())){
      std::printf("SQUARE %d %d %d\n",m,u,v);++count.squares;
     }
    }
   }
  }
 }
 ++count.rows;
}
int main(){
 using mods=std::integer_sequence<int,9,25,49,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71>;
 std::vector<Job> jobs;Job item;
 while(std::scanf("%d%d%d%d",&item.m,&item.u,&item.lo,&item.hi)==4)jobs.push_back(item);
 if(!std::feof(stdin))return 2;
 Count total;
 #pragma omp parallel
 {
  Count local;
  #pragma omp for schedule(dynamic,16)
  for(int i=0;i<(int)jobs.size();i++)scan(jobs[i],local,i==0,mods{});
  #pragma omp critical
  total+=local;
 }
 std::printf("windows %llu, signed values %llu, mask survivors %llu, checksum %llu, GMP checks %llu, squares %llu\n",
 (unsigned long long)total.rows,(unsigned long long)total.candidates,(unsigned long long)total.masked,
 (unsigned long long)total.checksum,(unsigned long long)total.checked,(unsigned long long)total.squares);
 return total.squares!=0;
}
