// Square test in the joint branch at three and five. Use GCC with assertions.
// g++ -O3 -march=native -std=c++17 -fopenmp signed_filter.cpp -o signed_filter -lgmpxx -lgmp
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <utility>
#include <vector>
#include <gmpxx.h>
#include <omp.h>
using w64=uint64_t;
using wide=__uint128_t;
constexpr int block=64;
static int step,Y;
int mod(int n,int p){return (n%p+p)%p;}
int divfloor(int a,int b){return a/b-int(a%b<0);}
int fifth(int r,int p){int t=r*r%p;return t*t%p*r%p;}
template<int p> struct table {
  static_assert(p>5 && p<220);
  alignas(64) w64 bits[p][p+block]{};
  bool square[p]{};
  int shift[120]{};
  void init(){
    *this=table<p>{};
    for(int i=0;i<p;i++)square[i*i%p]=true;
    for(int i=0;i<120;i++){
      int t=0;while((step*64*t-i)%p!=0)++t;assert(t<p);shift[i]=t;
    }
    for(int a=0;a<p;a++){
      for(int j=0;j<64*p;j++){
        int v=step*j%p;
        if(square[(a+Y%p*fifth(v,p))%p]&&(a||v))bits[a][j/64]|=w64(1)<<(j%64);
      }
      for(int j=p;j<p+block;j++)bits[a][j]=bits[a][j-p];
    }
  }
  const w64* start(int id,w64 X,int u,int r)const{
    int a=X%p*fifth(u%p,p)%p;
    return bits[a]+mod(id+shift[r],p);
  }
  bool ok(w64 X,int u,int v)const{
    int a=X%p*fifth(u%p,p)%p;
    int b=mod(v,p);
    return (a||b)&&square[(a+Y%p*fifth(b,p))%p];
  }
};
template<int p> static table<p> f{};
template<class... T> inline void sieve(w64 *out,T... ptrs){
 #pragma omp simd
 for(int i=0;i<block;i++)out[i]=(ptrs[i]&...);
}
struct count {w64 rows=0,positions=0,survivors=0,checks=0,squares=0;
  count& operator+=(const count& t){rows+=t.rows;positions+=t.positions;survivors+=t.survivors;checks+=t.checks;squares+=t.squares;return *this;}};
template<int... P,int... Q>
void scan(w64 X,int u,int r,int V0,int V,count& n,bool control,std::integer_sequence<int,P...>,std::integer_sequence<int,Q...>){
  alignas(64) w64 bits[block];
  ++n.rows;
  for(int sign:{-1,1}){
  int m=(sign>0?V0:-V),M=(sign>0?V:-V0);
  int lo=-divfloor(r-m,step),hi=divfloor(M-r,step)+1;
  n.positions+=hi-lo;
  for(int id=divfloor(lo,64);id*64<hi;id+=block){
    sieve(bits,f<P>.start(id,X,u,r)...);
    if(control){
      for(int z=0;z<block*64;z++){
        int v=step*(id*64+z)+r;
        assert(bool(bits[z/64]>>(z%64)&1)==(f<P>.ok(X,u,v)&&...));
      }
    }
    for(int i=0;i<block;i++){
      w64 b=bits[i];
      while(b){
        int k=(id+i)*64+__builtin_ctzll(b);b&=b-1;
        if(k<lo||k>=hi)continue;
        n.survivors++;
        int v=k*step+r;
        if(!(f<Q>.ok(X,u,v)&&...))continue;
        n.checks++;
        mpz_class U,W;
        mpz_ui_pow_ui(U.get_mpz_t(),u,5);
        mpz_ui_pow_ui(W.get_mpz_t(),std::abs(v),5);
        mpz_class J=mpz_class((unsigned long)X)*U+Y*(v<0?-W:W);
        assert(J>0);
        if(mpz_perfect_square_p(J.get_mpz_t())){
          #pragma omp critical
          std::cerr<<"square X="<<X<<" u="<<u<<" w="<<v<<std::endl;
          n.squares++;
        }
      }
    }
  }
}
}
template<int... P> void init_tables(std::integer_sequence<int,P...>){(f<P>.init(),...);}
struct window{char side;w64 x;int y,i,u0,u1,v0,v1;};
int main(){
 static_assert(sizeof(unsigned long)==8);
 using M=std::integer_sequence<int,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83>;
 using N=std::integer_sequence<int,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199,211>;
 std::vector<window> jobs;
 window z;int end=0;
 while(std::cin>>z.side>>z.x>>z.y>>z.i>>z.u0>>z.u1>>z.v0>>z.v1){
   assert(z.u1<(1<<30)&&z.v1<(1<<28)&&z.u0>0&&z.v0>0&&z.v0<=z.v1);
   jobs.push_back(z);end=std::max(end,z.u1);
 }
 assert(std::cin.eof()&&end>0);
 // Squarefreeness of u, with O(end) bits.
 std::vector<bool> ok(end,true);
 for(int i=2;i*i<end;i++)for(int j=0;j<end;j+=i*i)ok[j]=false;
 size_t pos=0;int lastY=-1,lastStep=-1;
 count grand;
 while(pos<jobs.size()){
  size_t lim=pos+1;
  while(lim<jobs.size()&&jobs[lim].side==jobs[pos].side&&jobs[lim].x==jobs[pos].x&&jobs[lim].y==jobs[pos].y)++lim;
  const auto s=jobs[pos].side;
  bool ea=s=='A';
  w64 X=jobs[pos].x;
  int stride=ea?4:8,offset=ea?2:X%8;
  Y=jobs[pos].y;
  step=ea?120:60;
  assert((ea?Y%24==1:Y%3==1)&&X%5&&Y%5);
  if(lastY!=Y||lastStep!=step){init_tables(M{});init_tables(N{});lastY=Y;lastStep=step;}
  int R[5]{};
  for(int r=1;r<step;r++)if(r%3==1&&r%(ea?8:4)==(ea?1:2))R[Y%5*r%5]=r;
  for(int k=1;k<5;k++)assert(R[k]%3==1 && R[k]%(ea?8:4)==(ea?1:2) && Y%5*R[k]%5==k);
  count total;
  for(size_t t=pos;t<lim;t++){
    const window &w=jobs[t];
    int u0=w.u0+mod(offset-w.u0,stride);
    #pragma omp parallel
    {
      count n;
      #pragma omp for schedule(dynamic,128)
      for(int u=u0;u<w.u1;u+=stride){
        if((X%3==0)==(u%3==0)||u%5==0||!ok[u]||std::gcd(w64(u),X)!=1||std::gcd(u,Y)!=1)continue;
        int r=R[5-X%5*(u%5)%5];
        scan(X,u,r,w.v0,w.v1,n, t==pos && u-u0<10*stride, M{},N{});
      }
      #pragma omp critical
      total+=n;
    }
  }
  std::cout<<s<<" "<<X<<" "<<Y<<" "<<(lim-pos)<<" "<<total.rows<<" "<<total.positions<<" "<<total.survivors<<" "<<total.checks<<" "<<total.squares<<std::endl;
  assert(total.squares==0);grand+=total;pos=lim;
 }
 std::cerr<<"Total rows "<<grand.rows<<" signed "<<grand.positions<<" survivors "<<grand.survivors<<" exact "<<grand.checks<<" squares "<<grand.squares<<std::endl;
 return 0;
}
