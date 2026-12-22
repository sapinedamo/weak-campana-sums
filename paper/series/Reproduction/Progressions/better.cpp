// g++ -O3 -march=native -std=c++17 -fopenmp better.cpp -o better
// ./better d h cut   where d=6,7,10 and h<=76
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
int d;
inline bool pass(U n,int l,int h){for(int j=l;j<h;++j){auto &a=t[j];U q=n*a.i;if(q<=a.b&&q*a.i>a.b)return false;}return true;}
// If the stripped n is powerful, n=z^2 w^3 with z or w <=40000.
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
 for(unsigned m=1;m<=40000;++m){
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
 while(!(n&1))n>>=1;
 for(unsigned i=0;i<t.size();++i){
    if(i==80&&!match(n))return false;
    auto &a=t[i]; U q=n*a.i;if(q>a.b)continue;n=q; q=n*a.i;if(q>a.b)return false;
    do{n=q;q=n*a.i;}while(q<=a.b);}
 return sq(isq(n))==n||cb(icb(n))==n;
}
struct Tot { L tests=0, pass1=0, pass2=0, hit=0; };
inline bool short_test(U n,L b){
 while(!(n&1))n>>=1;
 for(auto &a:t){
    if(a.p>=b)break;
    U q=n*a.i;if(q>a.b)continue;n=q; q=n*a.i;if(q>a.b)return false;
    do{n=q;q=n*a.i;}while(q<=a.b);}
 // An odd valuation would put a prime >= b into one of the two smaller coefficients.
 if((n&7)!=1)return false;
 return sq(isq(n))==n;
}
inline void examine(U A,int i, U cap,Tot& T,L b,int j){
 if (A<=d*i || A-d*i>=cap-d) return;
 U lower=A-d*i, x=lower+d;
 if(d==7 && ((x&3)!=0))return;
 if(d!=6){unsigned r=x%9;if(r&&r!=unsigned(d%9)&&r!=unsigned(9-d%9))return;}
 U B=lower+(i==0?d:0),C=lower+(i==2?d:2*d);++T.tests;
 if (b<=2048){
    U F=lower+d*(3-i-j),G=lower+d*j;
    if(!short_test(F,b))return;
    ++T.pass1;
    if(!short_test(G,b))return;
    ++T.pass2;
    ++T.hit;printf("hit x=0x%llx%016llx\n",(unsigned long long)(x>>64),(unsigned long long)x);
    return;
 }
 if (!pass(B,0,20)||!pass(C,0,20)) return;
 ++T.pass1;
 if (!pass(B,20,80)||!pass(C,20,80)) return;
 ++T.pass2;
 if(exact(B)&&exact(C)){
 ++T.hit;
 printf("hit x=0x%llx%016llx\n",(unsigned long long)(x>>64),(unsigned long long)x);
 }}
L inv(L a,L p){L r=1;for(L n=p-2;n;n/=2){if(n&1)r=r*a%p;a=a*a%p;}return r;}
L rootlift(L a,int delta,unsigned p,unsigned i,L M){
 L m=p; L f=inv((2*(a%p)*i)%p,p);
 L y=i;
 for(int j=1;j<=2;j++){U z=U(a)*y*y+(delta<0?L(-delta):M-L(delta));assert(z%m==0);
       L rem=(z/m)%p; y+=m*((p-rem)*f%p);m*=p;}
 assert((U(a)*y*y + (delta<0?L(-delta):M-L(delta)))%M==0);return y;
}
int main(int argc,char **argv){
 assert(argc==4);
 d=atoi(argv[1]);int h=atoi(argv[2]),cut=atoi(argv[3]);
 assert((d==6||d==7||d==10)&&10<=h&&h<=76&&2048<=cut&&cut<=32768);
 U cap=U(1)<<h;L B=icb(cap+d-1), limit=max<L>(max<L>(40000,B),cut);
 vector<bool> sf(limit+1,true),comp(limit+1,false);
 vector<unsigned> primes;
 for(L i=2;i<=limit;++i)if(!comp[i]){for(L k=i*i;k<=limit;k+=i)comp[k]=true;for(L k=i*i;k<=limit;k+=i*i)sf[k]=false;
  if(i>=3&&d%i&&i<=40000&&(sq(i)*cb(i)<=cap+d-1||t.size()<80))t.emplace_back(i);
  if(i>=3&&d%i&&i<=unsigned(cut))primes.push_back(i);
 }
 assert(sq(40000)*cb(40000)>cap+d-1);init_chars();
 vector<vector<unsigned short>> roots; for (unsigned p:primes){
   vector<unsigned short> v(p);for(unsigned j=1;j<=p/2;j++)v[(j*j)%p]=j;roots.emplace_back(move(v));}
 double start=omp_get_wtime();
 for(int stage=0;stage<3;++stage){L first=stage==0?1:stage==1?2049:cut+1,last=stage==0?2048:stage==1?cut:B;
 L n=0,trials=0,ok1=0,ok2=0,hits=0;
 #pragma omp parallel for schedule(dynamic,1) reduction(+:n,trials,ok1,ok2,hits)
 for(L b=first;b<=last;++b){
  if(!sf[b]||gcd(b,L(d))!=1)continue;
  U a=cb(b);L Y=isq((cap+d-1)/a);++n;
  Tot tt;
  if(stage!=2){
    for(int i=0;i<3;++i){
     int j1=d==7?(i!=2?2:0):(i==0?1:0), j2=j1;
     if(d==7){ if(i==2)j2=1; }
     else if((b+24+d*(j1-i))%8==1)j1=j2=(i==2?1:2);
     for(int j=j1;j<=j2;++j){
      assert(i!=j);
      if(d!=7){unsigned rem=(b+24+d*(j-i))%8; assert(rem!=1);if(rem>=b)continue;}
      int delta=d*(i-j);
      for(int k=0;k<int(primes.size())&&primes[k]<b;++k){
       unsigned p=primes[k];if(b%p==0)continue;
       L d0=((delta%int(p))+int(p))%int(p);
       if(d!=7&&p*((p*((b+24+d*(j-i))%8))%8)>=b)continue;
       L t=d0*inv(L(a)%p,p)%p; unsigned s=roots[k][t]; if(!s)continue;
       L M=cb(p), r=rootlift(L(a),delta,p,s,M);
       for (L z:{r,M-r})for(L y=z;y<=Y;y+=M)if((d==10 ? y%2&&y%5 : d==7 ? y%7 : y%2&&y%3))examine(a*sq(y),i,cap,tt,b,j);
      }
     }
    }
  } else for(L y=1;y<=Y;++y)if((d==10 ? y%2&&y%5 : d==7 ? y%7 : y%2&&y%3))for(int i=0;i<3;++i)examine(a*sq(y),i,cap,tt,b,3);
  trials+=tt.tests;ok1+=tt.pass1;ok2+=tt.pass2;hits+=tt.hit;
 }
 printf("d=%d h=%d, b=[%lu,%lu], sf=%lu, tested=%lu, filter1=%lu, filter2=%lu, hits=%lu, seconds=%.3f\n",d,h,first,last,n,trials,ok1,ok2,hits,omp_get_wtime()-start);fflush(stdout);
 }
}
