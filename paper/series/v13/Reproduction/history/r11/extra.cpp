// Exhaustive bounded check for weak sums. GCC C++17, OpenMP, GMP.
// Compile: g++ -std=c++17 -O3 -march=native -fopenmp box.cpp -lgmp -o box
// Example: OMP_NUM_THREADS=4 ./box 1 low
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <numeric>
#include <string>
#include <vector>
#include <gmp.h>
#include <omp.h>
using namespace std;
using W = uint64_t;
using U = __uint128_t;
using I = uint32_t;
string dec(U n){if(n<10)return string(1,char(48+n)); return dec(n/10)+char(48+n%10);}
struct Div{
  I p;
  U inv,lim;
  explicit Div(I v):p(v),inv(v),lim(~U(0)/v){
    for(int j=0;j<7;++j)inv*=2-inv*v;
    assert(v==2 || inv*v==1);
  }
  inline bool strip(U &n) const{
    U x=n*inv;
    if(x>lim)return true;
    x*=inv;
    if(x>lim)return false;
    n=x;
    while((x=n*inv)<=lim)n=x;
    return true;
  }
};
vector<Div> primes;
struct Item{U x; W mask;};
vector<Item>A,C;
int k,l,B,job; I skip0=0;
U LIM;
I last;
constexpr I MOD=64*9*5*7*13;
unsigned char flag[MOD];
constexpr I MOD2=19*31*37*7;
unsigned char flag2[MOD2];
void makeFlags(I m,unsigned char*f){
  for(W i=0;i<m;i++){
    f[i*i%m]|=1;
    f[i*i*i%m]|=2;
  }
}
// Keep all entries, including the unit. Ascending prime index enforces uniqueness.
void gen(U x,W mask,I i,int r,vector<Item>&L){
  L.push_back({x,mask});
  for(;i<primes.size();i++){
    I p=primes[i].p; U y=x;
    for(int a=0;a<r;a++)if((y*=p)>=LIM)return;
    for(;y<LIM;y*=p)gen(y,mask|(i<64?W(1)<<i:0),i+1,r,L);
  }
}
void prepare(int r, vector<Item>&L){
  gen(1,0,0,r,L);
  sort(L.begin(),L.end(),[](auto x,auto y){return x.x<y.x;});
  for(size_t i=1;i<L.size();i++)assert(L[i-1].x<L[i].x);
  assert(L.size()<100000000);
}
struct Stats{
 W low=0,high=0,root=0,hits=0;
 void add(const Stats&s){low+=s.low;high+=s.high;root+=s.root;hits+=s.hits;}
};
bool coprime(U a,U c){while(c){U r=a%c;a=c;c=r;}return a==1;}
// Keep both signs. g=1 uses N=A+C, g=0 uses N=|A-C|.
inline void inspect(const Item &a,const Item &c,bool g,I stop,Stats&s){
  if(a.mask&c.mask||a.x==c.x)return;
  U n=g?a.x+c.x:(a.x>c.x?a.x-c.x:c.x-a.x);
  if(!(n&1)){
    if(n&2)return;
    if(!W(n))n>>=64;
    n>>=__builtin_ctzll(W(n));
  }
  for(I i=1;i<=stop;++i)if(!primes[i].strip(n))return;
  unsigned f=flag[n%MOD];
  if(!f || !(f&flag2[n%MOD2]))return;
  ++s.root;
  mpz_t m,t;
  mpz_init(m);mpz_init(t);
  mpz_import(m,1,1,sizeof n,0,0,&n);
  bool good=mpz_perfect_square_p(m)||mpz_root(t,m,3);
  mpz_clear(m);mpz_clear(t);
  if(!good||!coprime(a.x,c.x))return;
  ++s.hits;
  #pragma omp critical
  cout<<"match "<<dec(a.x)<<" "<<(g?"+":"-")<<" "<<dec(c.x)<<" J="<<dec(g?a.x+c.x:(a.x>c.x?a.x-c.x:c.x-a.x))<<" cutoff="<<primes[stop].p<<endl;
}
// If N=2^a 3^b 5^c z^e, then +/-N is an e-th power mod each entry of the
// corresponding list below. Test this property at initialization.
const I moduli[]={4,9,25,49,121,169,289,361,241,409,601,769,1009,1129,1201,643,997,1597,2287};
constexpr int m0=8,m1=15,m2=19;
constexpr int nw=12,block=nw*64;
struct Filter{
  I m;
  vector<I> good;
  vector<unsigned short> ap,am,cc;
  Filter(int i):m(moduli[i]){
    if(i<m0){
      I p=primes[i].p;assert(m==p*p);
      for(I x=0;x<m;x++)if(x==0||x%p)good.push_back(x);
    }else{
      int e=i<m1?2:3;
      vector<bool> ok(m);
      for(W x=0;x<m;x++)ok[(e==2?x*x:x*x*x)%m]=1;
      for(I x:{0u,1u,2u,3u,5u,m-1})assert(ok[x]);
      for(I x=0;x<m;x++)if(ok[x])good.push_back(x);
    }
    for(auto&a:A){I r=a.x%m;ap.push_back(r);am.push_back(r?m-r:0);}
    for(auto&c:C)cc.push_back(c.x%m);
  }
};
Stats sieve_low(){
 vector<Filter> f;
 for(int i=0;i<m2;i++)f.emplace_back(i);
 Stats all;
 #pragma omp parallel
 {
 Stats s;
 vector<vector<W>> bits(m2);
 for(int i=0;i<m2;i++)bits[i].resize(nw*f[i].m);
 #pragma omp for schedule(dynamic,1)
 for(I start=0;start<C.size();start+=block){
   I len=min(I(block),I(C.size())-start); int nwords=(len+63)/64;
   for(int i=0;i<m2;i++){
     auto&F=f[i];auto&b=bits[i];I m=F.m;
     fill(b.begin(),b.end(),W(0));
     for(I j=0;j<len;j++){
       I c=F.cc[start+j];W bit=W(1)<<(j&63);I offset=j>>6;
       if(i<m0&&c%primes[i].p==0) {
         for(I r=0;r<m;r++)if(r%primes[i].p)b[r*nw+offset]|=bit;
       }else for(I y:F.good){I r=c+y;if(r>=m)r-=m;b[r*nw+offset]|=bit;}
     }
   }
   for(I a=(0);a<A.size();a++){
     for(int g=0;g<((job==2||job==3)?1:2);g++){
       const W *z[m2];
       for(int i=0;i<m2;i++)z[i]=bits[i].data()+nw*(g?f[i].am[a]:f[i].ap[a]);
       alignas(64) W ok[nw];
       for(int h=0;h<nw;h++){
         W u=~W(0),v=u,w=u;
         for(int i=0;i<m0;i++)u&=z[i][h];
         for(int i=m0;i<m1;i++)v&=z[i][h];
         for(int i=m1;i<m2;i++)w&=z[i][h];
         ok[h]=u&(v|w);
       }
       for(int h=0;h<nwords;h++)for(W t=ok[h];t;t&=t-1){
          I c=start+64*h+__builtin_ctzll(t);
          if(job==10||job==14){if(A[a].x>=C[c].x)continue;}
          else if(job>0){
            if(A[a].x<=C[c].x)break;
            if((job==2||job==3)&&A[a].x>=6*C[c].x)continue;
          }
          ++s.low;inspect(A[a],C[c],g,2,s);
       }
     }
   }
 }
 #pragma omp critical
 all.add(s);
 }
 return all;
}
int main(int argc,char**argv){
 if(argc!=3)return 1;
 job=atoi(argv[1]);assert(9<=job && job<=15);
 k=4;l=job==9||job>=13?7:6;
 int heights[]={0,0,0,0,0,0,0,0,0,91,88,86,85,90,85,92};
 B=heights[job];
 cout<<"job="<<job<<" ";
 assert(k>=2&&l>=k&&l<=12&&B>=8&&B<=95&&(B-1)/k<24);
 LIM=U(1)<<B;
 I mx=1u<<max({8,(B+k-1)/k,(B+5)/5});
 assert(mx<=(1u<<24));
 FILE* fp=fopen("primes.txt","r");assert(fp);
 I i=0,prev=1;
 while(fscanf(fp,"%u",&i)==1){
   assert(i>prev);prev=i;
   if(i>mx)break;
   primes.emplace_back(i);
   if(U(i)*i*i*i*i<2*LIM) last=primes.size()-1;
 }
 assert(fclose(fp)==0 && last>3);
 makeFlags(MOD,flag);makeFlags(MOD2,flag2);
 double t0=omp_get_wtime();
 auto cmp=[](const Item&a,const Item&b){return a.x<b.x;};
 auto crop=[&](auto& v,U x){v.erase(v.begin(),lower_bound(v.begin(),v.end(),Item{x,0},cmp));};
 auto odd=[&](auto& v, int r,int min2,int max2,int b){
    LIM=U(1)<<b;
    for(int j=min2;j<=max2;++j) gen(U(1)<<j,j?1:0,1,r,v);
    sort(v.begin(),v.end(),cmp);
    for(size_t i=1;i<v.size();i++)assert(v[i-1].x<v[i].x);
 };
 if(job==9||job==11){
    odd(A,k,0,0,B);crop(A,U(1)<<(job==9?85:83));
    odd(C,l,9,9,job==9?84:78);
 }else if(job==10){
    odd(A,k,4,85,86);
    for(U y=1;y*y*y*y*y*y<(U(1)<<88);y+=2){
       U x=y*y*y*y*y*y;
       if(x>=(U(1)<<86))C.push_back({x,0});
    }
 }else if(job==14){
    prepare(4,A);odd(C,7,7,84,85);crop(C,U(1)<<83);
 }else{
    int bound=job==12?8:job==13?6:4;
    odd(A,k,bound,job==15?4:B-1,B);crop(A,U(1)<<(job==12?83:85));
    odd(C,l,0,0,job==12?80:job==13?85:86);
 }
 assert(A.size()<100000000 && A.size()>0 && C.size()>0);
 cout<<"k="<<k<<" l="<<l<<" b="<<B<<" #A="<<A.size()<<" #C="<<C.size()<<" pmax="<<primes[last].p<<" high_primes="<<(last<3?0:last-2)<<endl;
 if(string(argv[2])=="low"){
   auto s=sieve_low();
   cout<<"low="<<s.low<<" low_roots="<<s.root<<" low_hits="<<s.hits<<" secs="<<omp_get_wtime()-t0<<endl;
   assert(s.hits==((k==4&&l==5)?2:0));return 0;
 }
 FILE *fd=fopen(argv[2],"wb");assert(fd);
 for(W v:{W(A.size()), W(C.size()),W(last-2)})fwrite(&v,8,1,fd);
 for(auto *vec:{&A,&C})for(auto item:*vec){fwrite(&item.x,16,1,fd);fwrite(&item.mask,8,1,fd);}
 for(int i=3;i<=last;i++)fwrite(&primes[i].p,4,1,fd);
 assert(!ferror(fd));assert(fclose(fd)==0);
}
