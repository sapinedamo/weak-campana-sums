#include <bits/stdc++.h>
#include <gmp.h>
using namespace std;
using U=unsigned __int128;
// Compile with g++ -O3 -std=c++17 -fopenmp run.cpp -lgmp -o run
const int M=1<<22;
#ifdef LARGE_BOUND
constexpr U lim=U(1)<<100;
#else
constexpr U lim=U(1)<<98;
#endif
bool sieve[M]; vector<int> primes;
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
    assert(z<lim);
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
            if(!j)val[i]=(1ULL<<63);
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
    inline W get(W lo,W hi)const {return val[(lo+hi*((1ULL<<50)%M))%M];}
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
  W lo=W(z)&((1ULL<<50)-1),hi=W(z>>50),r=0;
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
  if(k>>63)return original(4*z);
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
int main(){
#ifdef NDEBUG
#error Assertions must be enabled
#endif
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
 int a,b,c;cin>>a>>b>>c;
 assert(a>0&&a<b&&b<(1<<23)&&c<40000);
 vector<char> valid(b,1);
 for(int p:primes){
   if((long long)p*p>=b)break;
   for(int j=p*p;j<b;j+=p*p)valid[j]=0;
 }

 vector<vector<int>> ys(c);
 for(int p:primes) {
   if(p>=c)break;
   if(p<5)continue;
   for(int y=p;y<c;y+=2*p)if(valid[y]&&y%3)ys[p].push_back(y);
 }
 long long ntested=0,hits=0;
 #pragma omp parallel for reduction(+:ntested,hits) schedule(dynamic,1024)
 for(int x=a;x<b;x++){
   if(x%2==0||!valid[x]||(x%9!=2&&x%9!=7))continue;
   U A=U(32)*x*x*x*x;
   for(int p:primes){
     if(p>=c||p>x)break;
     if(p<5||x%p)continue;
     for(int y:ys[p]){
       if(std::gcd(x,y)!=p&&std::gcd(x,y)%p==0){
          int f=std::gcd(x,y);bool earlier=false;
          for(int r:primes){if(r>=p)break;if(f%r==0){earlier=true;break;}}
          if(earlier)continue;
       }
       ntested++;U C=U(y)*y*y*y*y*y;
       if(original(4*(A+C))){
          hits++;
          #pragma omp critical
          cout<<"hit "<<x<<" "<<y<<" "<<std::gcd(x,y)<<endl;
       }
     }
   }
 }
 cout<<"Nonprimitive pairs "<<ntested<<" hits "<<hits<<endl;
 assert(hits==1);
}
