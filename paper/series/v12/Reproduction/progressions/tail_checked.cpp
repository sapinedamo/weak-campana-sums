// Corrected replay of v6/Reproduction/progress/tail.cpp. When i=2, lo is tested first and u second.
// g++ -std=c++17 -fopenmp -march=native -O3 tail_checked.cpp -o tail_checked
#include <cassert>
#include <cmath>
#include <cstdio>
#include <vector>
#include <algorithm>
#include <numeric>
#include <cstdlib>
#include <cstdint>
#include <omp.h>
using namespace std;
using U=__uint128_t; using L=uint64_t;
U sq(U x){return x*x;} U cb(U x){return x*x*x;}
L isq(U x){ L y=sqrtl(x); while(sq(y)>x)--y;while(sq(y+1)<=x)++y;return y; }
L icb(U x){ L y=cbrtl(x); while(cb(y)>x)--y;while(cb(y+1)<=x)++y;return y; }
struct T {unsigned p; U i,b; T(unsigned p):p(p),i(1),b(~U(0)/p){for(int j=0;j<7;++j)i*=2-i*p;assert(i*p==1);} };
vector<T> t;
int g;
inline bool pass(U n,int l,int h){for(int j=l;j<h;++j){auto &a=t[j];U q=n*a.i;if(q<=a.b&&q*a.i>a.b)return false;}return true;}
// If the stripped n is powerful, n=z^2 w^3 with z or w <=45000.
// Record the quadratic characters of w and the cubic classes of z^2.
bool quads[1<<20], cubics[531441];
struct Char{unsigned p,shift; unsigned char sq[512],cb[512];};
Char tab[20];
void init_chars(){
 int k=0;
 for(int j=0;j<80&&k<12;++j)if(t[j].p%3==1)tab[k++].p=t[j].p;
 for(int j=0;j<80&&k<20;++j)if(t[j].p%3!=1)tab[k++].p=t[j].p;
 assert(k==20);
 for(auto &v:tab){
   unsigned p=v.p; v.shift=(1ull<<48)%p;assert(p<512);
   for(unsigned r=1;r<p;++r)v.sq[r]=1;
   for(unsigned r=1;r<p;++r)v.sq[r*r%p]=0;
   if(p%3==1){
     for(unsigned r=1;r<p;++r)v.cb[r]=3;
     int i=0;
     for(unsigned x=1;x<p;++x)if(v.cb[x]==3){
       for(unsigned r=1;r<p;++r)v.cb[(L(x)*r*r*r)%p]=i;
       i++;
     }
     assert(i==3);
   }
 }
 for(unsigned m=1;m<=45000;++m){
   unsigned q=0,c=0; bool skip=false;
   for(int j=0;j<20;++j){
     auto &v=tab[j]; unsigned p=v.p,r=m%p;
     if(!r){skip=true;break;}
     q=q*2+v.sq[r]; if(j<12)c=c*3+v.cb[(r*r)%p];
   }
   if(!skip){quads[q]=true;cubics[c]=true;}
 }
}
inline bool match(U n){
 L h=n>>48,l=L(n)&((1ull<<48)-1); unsigned q=0,c=0;
 for(int j=0;j<20;++j){
    auto &v=tab[j]; unsigned r=(l+h*v.shift)%v.p;
    assert(r);
    q=q*2+v.sq[r]; if(j<12)c=c*3+v.cb[r];
 }
 return quads[q]||cubics[c];
}
inline bool exact(U n){
 if(g!=4&&(n&3)==2)return false;while(!(n&1))n>>=1;
 for(unsigned i=0;i<t.size();++i){
    if(i==80&&!match(n))return false;
    auto &a=t[i]; U q=n*a.i;if(q>a.b)continue;n=q; q=n*a.i;if(q>a.b){if(g==9&&a.p==3)continue;return false;}
    do{n=q;q=n*a.i;}while(q<=a.b);}
 return sq(isq(n))==n||cb(icb(n))==n;
}
#include <iostream>
#ifdef NDEBUG
#error Keep assertions enabled
#endif
void controls(){
  for(int h:{1,4,9}){
    g=h;
    for(L n=1;n<=20000;n++){
      bool ok=true;L z=n;
      for(L p=2;p*p<=z;p++)if(z%p==0){
        z/=p;if(z%p&&g%p)ok=false;
        while(z%p==0)z/=p;
      }
      if(z>1&&g%z)ok=false;
      assert(exact(n)==ok);
    }
  }
  g=1;
  for(L i=1;i<=5000;i++){
     L a=461*(i%37+1),b=467*(i%41+1);
     U x=sq(a)*cb(b);
     assert(x<(U(1)<<75)&&exact(x));
     assert(exact(sq(b)*cb(a)));
  }
}
int main(){
 vector<bool> mark(32769);
 for(int i=2;i<=32768;i++)if(!mark[i]){
   for(int j=i+i;j<=32768;j+=i)mark[j]=true;
   if(i>2)t.emplace_back(i);
 }
 init_chars();controls();
 int d,H,K;
 while(cin>>d>>g>>H>>K){
   assert(1<=d&&d<=24&&d%g==0&&H>=16&&H<=74&&K>=1);
   int v=d/g,second=(v%4==0||g==4)?1:2;
   U cap=U(1)<<H,top=cap+v-1;
   L maxb=icb(top);
   vector<bool> sf(maxb+1,true);
   for(L j=2;j*j<=maxb;j++)for(L h=j*j;h<=maxb;h+=j*j)sf[h]=false;
   L total=0;
   for(int f:{1,2,3})if((f==1)||(g==4&&f==2)||(g==9&&f==3)){
     const L last=icb(top/f);
     L nb=0,ny=0,n0=0,n1=0,pass=0,hit=0;
     #pragma omp parallel for schedule(dynamic,256) reduction(+:nb,ny,n0,n1,pass,hit)
     for(L b=K/f+1;b<=last;b++){
       if(!sf[b]||gcd(b,L(g*v))>1)continue;
       ++nb;U A=f*cb(b);L ymax=isq(top/A);
       for(L y=1;y<=ymax;y++)if(gcd(y,L(v))==1){
         ++ny;
         U z=A*sq(y);
         for(int i=0;i<=second;i+=second){
           if(z<=i*v)continue;
           U lo=z-i*v,u=lo+v;
           if(u>=cap)continue;
           if(g!=4&&((u&1)==(v&1) || (u&3)==2))continue;
           if(g!=9&&v%3){
              int r=u%9;if(r&&r!=v%9&&r!=9-v%9)continue;
           }
           if(i==0)++n0;else ++n1;
           U n=i==0?u:lo;
           if(!exact(n))continue;
           ++pass;
           if(!exact(i==2?u:lo+2*v))continue;
           ++hit;
           #pragma omp critical
           cout<<"Hit "<<d<<" "<<g<<" "<<i<<" "<<f<<" "<<b<<" "<<y<<endl;
         }
       }
     }
     cout<<"d "<<d<<" g "<<g<<" H "<<H<<" K "<<K<<" f "<<f<<" b "<<nb<<" y "<<ny<<" first "<<n0<<" other "<<n1<<" pass "<<pass<<" hits "<<hit<<endl;
     total+=hit;
   }
   assert(!total||d==24);
 }
 assert(cin.eof());
}
