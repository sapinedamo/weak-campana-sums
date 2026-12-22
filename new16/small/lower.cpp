#include <bits/stdc++.h>
#include <gmp.h>
using namespace std;
using U=unsigned __int128;
// g++ -O3 -std=c++17 -fopenmp -march=native lower.cpp -lgmp -o lower
const int M=1<<22;
constexpr U lim=U(1)<<97;
bool sieve[M]; vector<int> primes;
struct Item { U x; int score; unsigned mask; int layer; unsigned short r9,r25; };

inline int bits(U y) {unsigned long x=y>>64; if(x)return 127-__builtin_clzl(x);return 63-__builtin_clzl((unsigned long)y);}
int frac(U y){int r=bits(y);U z=r>=32?(y>>(r-32)):(y<<(32-r)); for(int i=0;i<6;i++){z=z*z>>32; int c=z>=(U(1)<<33);z>>=c;r=2*r+c;}return r;}
struct test_prime {
    U iv,threshold,p;
    unsigned long long magic,rem;
    unsigned char sq[128]={},cu[128]={};
    inline unsigned long long small(unsigned long long z)const{
        unsigned long long h=(U(z)*magic)>>64;
        return z-h*(unsigned long long)p;
    }
    inline int reduce(U z)const{
        unsigned h=small(small((unsigned long long)z)+(z>>64)*rem);
        return h>=p?h-(int)p:h;
    }
    test_prime(int q):p(q) {
        magic=(U(1)<<64)/q;rem=(U(1)<<64)%q;
        iv=1;
        for(int i=0;i<7;i++)iv*=2-p*iv;
        threshold=(~U(0))/p;
        assert(p*iv==1);
        for(int i=1;i<q;i++){
            sq[i]=1;
            if(q%3==1)cu[i]=1;
        }
        for(int i=1;i<q;i++){
            sq[(i*i)%q]=0;
            cu[(i*i*i)%q]=0;
        }
        if(q%3==1) {
            int a=1;while(!cu[a])a++;
            for(int i=1;i<q;i++)if(cu[i]&&!cu[i*a%q])cu[i]=2;
            // A character is used only to identify matching cube cosets.
        }
    }
};
vector<test_prime> trial;
using keys=vector<vector<unsigned>>;
keys sv(1<<21),su(531441);
pair<int,int> key(U z){
    int a=0,b=0,na=0,nb=0;
    for(const auto& t:trial){
        int j=t.reduce(z);
        if(na<21){a=2*a+t.sq[j];na++;}
        if(nb<12&&t.p%3==1){b=3*b+t.cu[j];nb++;}
        if(na==21&&nb==12)break;
    }
    return {a,b};
}
bool power(U z,int n){
    mpz_t a,r;
    mpz_inits(a,r,nullptr);
    mpz_import(a,1,1,sizeof(U),0,0,&z);
    int yes=mpz_root(r,a,n);
    mpz_clears(a,r,nullptr);
    return yes!=0;
}
bool original(U z){
    assert(z>0&&(z&3)!=2);
    while(!(z&1))z>>=1;

    for(const auto& t:trial){
        U y=z*t.iv;
        if(y>t.threshold)continue;
        y*=t.iv;
        if(y>t.threshold)return false;
        do{z=y;y*=t.iv;}while(y<=t.threshold);
    }
    if(z==1)return true;
    assert(z<(U(1)<<107));
    auto [a,b]=key(z);
    for(U v:sv[a]){
        U d=v*v*v;if(d>z)break;
        if(z%d==0&&power(z/d,2))return true;
    }
    for(U u:su[b]){
        U d=u*u;if(d>z)break;
        if(z%d==0&&power(z/d,3))return true;
    }
    return false;
}
U gcd128(U x,U y){while(y){U r=x%y;x=y;y=r;}return x;}
string dec(U x){if(x<10)return string(1,'0'+int(x));return dec(x/10)+char('0'+int(x%10));}



using W=unsigned long long;
constexpr W mask=(1ULL<<21)-1;
static unsigned char pres[1<<18], prec[66431];
template<W M> struct Pack{
    W val[M];
    void init(){
      int na=0,nb=0;
      for(const auto&t:trial){
        int p=t.p;
        if(M%p==0){
          for(int i=0;i<M;i++){
            int j=i%p;
            if(!j)val[i]=(1ULL<<63)+(W(na)<<48);
            else if(!(val[i]>>63)){
              if(na<21)val[i]+=W(t.sq[j])<<(20-na);
              if(nb<12 && p%3==1){
                W z=W(t.cu[j])<<21;
                for(int k=0;k<11-nb;k++)z*=3;
                val[i]+=z;
              }
            }
          }
        }
        na++; if(p%3==1)nb++;
      }
    }
    inline W get(W lo,W hi)const {return val[(lo+hi*((1ULL<<51)%M))%M];}
};
static Pack<1155> a0;
static Pack<4199> a1;
static Pack<667> a2;
static Pack<1147> a3;
static Pack<1763> a4;
static Pack<2491> a5;
static Pack<3599> a6;
static Pack<4757> a7;
static Pack<5767> a8;
static Pack<7387> a9;
static Pack<9797> a10;
static Pack<11021> a11;
static Pack<12317> a12;
static Pack<127> a13;
inline W probe(U z){
  W lo=W(z)&((1ULL<<51)-1),hi=W(z>>51),r=0;
  r+=a0.get(lo,hi);if(r>>63)return r;
  r+=a1.get(lo,hi);if(r>>63)return r;
  r+=a2.get(lo,hi);if(r>>63)return r;
  r+=a3.get(lo,hi);if(r>>63)return r;
  r+=a4.get(lo,hi);if(r>>63)return r;
  r+=a5.get(lo,hi);if(r>>63)return r;
  r+=a6.get(lo,hi);if(r>>63)return r;
  r+=a7.get(lo,hi);if(r>>63)return r;
  r+=a8.get(lo,hi);if(r>>63)return r;
  r+=a9.get(lo,hi);if(r>>63)return r;
  r+=a10.get(lo,hi);if(r>>63)return r;
  r+=a11.get(lo,hi);if(r>>63)return r;
  r+=a12.get(lo,hi);if(r>>63)return r;
  r+=a13.get(lo,hi);if(r>>63)return r;
  return r;
}
inline bool powerful(U z){
  assert(z>0&& !(z&3));
  if(!W(z))z>>=64;
  z>>=__builtin_ctzll(W(z));
  assert(z<lim);
  W k=probe(z);
  // Bits 48 to 55 identify a known divisor. Reject an exact first order.
  if(k>>63){
    const auto &t=trial[(k>>48)&255];
    if(z*t.iv*t.iv>t.threshold)return false;
    return original(4*z);
  }
  unsigned a=k&mask,b=k>>21;
  if(pres[a>>3]&(1<<(a&7))){
    for(U v:sv[a]){
      U d=v*v*v;if(d>z)break;
      if(z%d==0&&power(z/d,2))return true;
    }
  }
  if(prec[b>>3]&(1<<(b&7))){
    for(U u:su[b]){
      U d=u*u;if(d>z)break;
      if(z%d==0&&power(z/d,3))return true;
    }
  }
  return false;
}
const int cap=2724727*64;
int H,UH,K;
U minA,maxA;
const int qlog=12723;
constexpr int BITS=4,NM=1<<BITS;
int prices[4096][6];
vector<Item> lists[6];
int rate(int p,int e){
  if(e%p==0)return 7286;
  if(e==5)return 0;
  if(e==6)return 2242;
  if(e==7)return 3587;
  if(e==8)return 4457;
  if(e==9)return 5053;
  if(e==10)return 5478;
  return 5793;
}
void gen(U x,int index,int charge,unsigned mask,int n){
    if(6*x>minA){
       int score=qlog*frac(x)+charge;
       int base=score+qlog*frac(x>=minA?x/6:minA);
       if(base+prices[mask&4095][K-n]<cap)lists[n].push_back({x,score,mask,frac(x)/16,(unsigned short)(x%9),(unsigned short)(x%25)});
    }
    for(int i=index;i<(int)primes.size();i++){
       U p=primes[i],y=x;
       for(int j=0;j<5;j++)if((y*=p)>=maxA)return;
       unsigned pm=mask|(i<32?1u<<i:0);
       for(int e=5;y<maxA;e++,y*=p){
         if(n+(e>5)>K)break;
         int d=charge+rate(p,e)*e*frac(p);
         if(d+qlog*(2*H-3)*64<cap)gen(y,i+1,d,pm,n+(e>5));
       }
    }
}
int main(int argc,char**argv){
 assert(argc==5 || argc==6);
 H=atoi(argv[1]);assert(H>=90&&atoi(argv[2])<=99&&atoi(argv[3])==3);U HHH=U(1)<<H; minA=HHH;
 UH=atoi(argv[2]);maxA=U(1)<<UH;
 K=atoi(argv[3]);int stride=atoi(argv[4]); assert(stride==1);
 assert(H>=90&&H<UH&&UH<=106&&K>=1&&K<=4&&stride==1);
 for(int p=2;p<M;p++)if(!sieve[p]){
 primes.push_back(p);
 if(p>2&&p<=127)trial.emplace_back(p);
 for(int j=2*p;j<M;j+=p)sieve[j]=true;
 }
 int n=0;
 a0.init();a1.init();a2.init();a3.init();a4.init();a5.init();a6.init();a7.init();a8.init();a9.init();a10.init();a11.init();a12.init();a13.init();
 for(U a=1;a<(1<<22);a+=2){
     if(a*a*a*a*a>=lim)break;
     bool ok=true;
     for(const auto& t:trial)if(a%t.p==0)ok=false;
     if(!ok)continue;
     auto [v,w]=key(a);
     assert(probe(a)==(W(v)+(W(w)<<21)));
     pres[v>>3]|=1<<(v&7);
     unsigned k=key(a*a).second;prec[k>>3]|=1<<(k&7);
     sv[v].push_back(a);
     su[key(a*a).second].push_back(a);
     n++;
 }
 assert(powerful(4)&&powerful(4*49)&&powerful(4*U(131)*131*131*137*137));
 assert(!powerful(4*U(131)*137*137));
 mt19937_64 random(9819);
 for(int j=0;j<10000;j++){
   U q=(((U(random())<<64)+random())%(lim-1))+1;
   bool ok=1;for(auto&t:trial)if(q%t.p==0)ok=false;
   if(ok){
      auto [v,w]=key(q);assert(probe(q)==(W(v)+(W(w)<<21)));
   }else assert(probe(q)>>63);
   assert(original(q*4)==powerful(q*4));
 }
 cout<<"Small factors "<<n<<endl;


 for(int mask=0;mask<4096;mask++){
   vector<int> q;
   for(int i=1;i<17;i++)if(!(mask>>i&1)){
      int p=primes[i];
      int val=(p==3?3587*7:2242*6)*frac(p);
      q.push_back(val);
   }
   sort(q.begin(),q.end());assert(q.size()>=5);
   for(int m=1;m<=5;m++)prices[mask][m]=prices[mask][m-1]+q[m-1];
 }

 bool bad[25][25]={};
 for(int j=1;j<25;j++)if(j%5)for(int k:{6,11,12,16,21,23,24})bad[j*k%25][j]=1;
 gen(1,1,0,0,0);
 for(int n=argc==6 ? atoi(argv[5]) : 0;n<=K;n++){
   using V=vector<Item>;
   static V group[2][NM][500];
   for(auto&x:group)for(auto&y:x)for(auto&z:y)z.clear();
   for(auto&c:lists[K-n])group[(c.x&3)>>1][(c.mask>>1)&(NM-1)][c.layer].push_back(c);
   for(auto&x:group)for(auto&y:x)for(auto&z:y)sort(z.begin(),z.end(),[](const Item&a,const Item&b){return a.score<b.score;});
   unsigned long long tested=0,scores=0,kept=0,hits=0,primitive=0;
   auto&v=lists[n];
   sort(v.begin(),v.end(),[](const Item&a,const Item&b){return a.x<b.x;});
   #pragma omp parallel for schedule(dynamic,32) reduction(+:tested,scores,kept,hits,primitive)
   for(size_t i=0;i<v.size();i+=stride){
     auto&a=v[i];if(a.x<minA)continue;
     auto &bank=group[(a.x&3)>>1];
     int complement=(NM-1)&~(a.mask>>1);
     U lo=a.x/6;
     int low=frac(lo)/16;
     for(int mask=complement;;mask=(mask-1)&complement){
       for(int lev=low;lev<=a.layer;lev++){
         auto&w=bank[mask][lev];
         for(auto&c:w){
           if(a.score+c.score>=cap)break;
           scores++;
           if(a.mask&c.mask||c.x<=lo||c.x>=a.x)continue;
           int score=a.score+c.score;
           if(score>=2706964*64&&a.x<=5*c.x)continue;
           if(score>=2696922*64&&2*a.x<=9*c.x)continue;
           if(score>=2685891*64&&a.x<=4*c.x)continue;
           if(score>=2659859*64&&a.x<=3*c.x)continue;
           if(score>=2625424*64&&a.x<=2*c.x)continue;
           if(score>=2602656*64&&2*a.x<=3*c.x)continue;
           kept++;
           U z=a.x-c.x;
           if((a.r9!=c.r9)&&((9+a.r9-c.r9)%3==0))continue;
           int u=a.r25,v=c.r25;
           if(u==v && z%125==0)continue;
           if(bad[u][v])continue;
           tested++;
           if(powerful(z)){
              hits++;
              if(gcd128(a.x,c.x)==1){
                 primitive++;
                 #pragma omp critical
                 cout<<"Candidate "<<dec(a.x)<<" "<<dec(c.x)<<" "<<dec(z)<<endl;
              }
           }
         }
       }
       if(!mask)break;
     }
   }
   cout<<"r "<<K<<" h "<<H<<" upper "<<UH<<" A "<<n<<" size "<<v.size()<<" C "<<K-n<<" size "<<lists[K-n].size()<<" stride "<<stride<<" score "<<scores<<" joined "<<kept<<" tested "<<tested<<" powerful "<<hits<<" primitive "<<primitive<<endl;
   assert(!primitive);
 }
 return 0;
}
