// Odd endpoint search adapted from v2 Progressions/extra/eleven.cpp.
// Run with assertions on 64-bit Linux.
#ifdef NDEBUG
#error assertions required
#endif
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
// If the stripped n is powerful, n=z^2 w^3 with z or w <=150000.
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
 for(unsigned m=1;m<=150000;++m){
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
int main(int argc,char**argv){
 assert(argc==4);d=atoi(argv[1]);int h=atoi(argv[2]);L cut=atol(argv[3]);
 assert(d>=13&&d<=23&&(d&1)&&h<=85&&h>=6&&cut>=4);
 U cap=U(1)<<h;L B=icb(cap+d-1);
 assert(sq(150000)*cb(150000)>cap+d-1);
 vector<bool> sf(B+1,true),comp(150001,false);
 for(L p=2;p<=150000;++p)if(!comp[p]){
   for(L k=p*p;k<=150000;k+=p)comp[k]=true;
   if(p>2)for(L k=p*p;k<=B;k+=p*p)sf[k]=false;
   if(p>=3&&d%p&&(sq(p)*cb(p)<=cap+d-1||t.size()<80))t.emplace_back(p);
 }
 init_chars();
 L coeff=0,raw=0,admit=0,sift=0,other=0,hit=0;
 double start=omp_get_wtime();
 const int l=d%3?18:6;
 // For b and y odd there is only one centre congruent to 0 mod 4.
 // Use a period divisible by four for the coefficient b.
 int R[36][18]{};int count[36]={};
 for(int b=1;b<2*l;b+=2){
   int delta=((b+d)%4==0?d:-d);
   for(int y=1;y<l;y+=2){
     int r=(b*b*b*y*y+delta+90)%9;
     if(d%3?(r==0||r==d%9||r==9-d%9):(y%3!=0))
        R[b][count[b]++]=y;
   }
 }
 #pragma omp parallel for schedule(dynamic,4096) reduction(+:coeff,raw,admit,sift,other,hit)
 for(L b=(cut+1)|1;b<=B;b+=2){
   if(!sf[b]||gcd(b,L(d))!=1)continue;
   U a=cb(b);L Y=isq((cap+d-1)/a);++coeff;raw+=(Y+1)/2;
   int delta=((b+d)%4==0?d:-d),i=b%(2*l);
   for(int j=0;j<count[i];++j)for(L y=R[i][j];y<=Y;y+=l){
     U X=a*sq(y),x=X+delta;
     if(x<=unsigned(d)||x>=cap||y%unsigned(d)==0)continue;
     if(d%3==0&&y%(d/3)==0)continue;
     ++admit;
     U Z=x+delta;
     if(!pass(x,0,20)||!pass(Z,0,20)||!pass(x,20,80)||!pass(Z,20,80))continue;
     ++sift;
     if(!exact(Z))continue;
     ++other;
     if(!exact(x))continue;
     ++hit;printf("hit %d %lu %lu %d\n",d,b,y,delta);
   }
 }
 printf("%d %d %lu %lu %lu %lu %lu %lu %lu %lu %.3f\n",d,h,cut,B,coeff,raw,admit,sift,other,hit,omp_get_wtime()-start);
 return hit!=0;
}
