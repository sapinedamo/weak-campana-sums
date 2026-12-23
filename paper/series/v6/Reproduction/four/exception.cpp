// Adapted from paper/series/v5/Reproduction/even/five_exception.cpp.
// This version encodes A-C (positive), with A and minus C as the two inputs.
#include <bits/stdc++.h>
#include <gmp.h>
using namespace std;
using U=unsigned __int128;

const int M=1<<24;
#ifndef TOP
#define TOP 120
#endif
constexpr U lim=U(1)<<TOP;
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
        assert(z<lim);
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
static unsigned char pres[1<<18],prec[66431], vmap[4][1<<18], umap[597872];
static unsigned vquick[1<<21],uquick[4782969];
inline void add_index(unsigned &cell,unsigned v){cell=cell?~0U:v;}
struct Inv{
    U iv2,threshold;
    Inv(){}
    Inv(test_prime &t):iv2(t.iv*t.iv),threshold((~U(0))/(t.p*t.p)){}
};
static Inv squares[30];
template<W M> struct Pack{
    W val[2*M];
    void init(int group){
      int na=0,nb=0;
      for(const auto&t:trial){
        int p=t.p;
        if(M%p==0){
          for(int i=0;i<M;i++){
            int j=i%p;
            if(!j)val[i]=(1ULL<<(45+group));
            else if(!(val[i]>>45)){
              if(na<21)val[i]+=W(t.sq[j])<<(20-na);
              if((nb==12||nb==13)&&p%3==1)val[i]+=(W(t.cu[j])*(nb==12?1:3))<<41;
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
      copy(val,val+M,val+M);
    }
    inline W *start(U z){return val+reduce(z);}
    inline W *negative(U z){return val+M-reduce(z);}
    inline unsigned reduce(U z){return z%M;}
};
static Pack<385> a0;
static Pack<4199> a1;
static Pack<667> a2;
static Pack<1147> a3;
static Pack<1763> a4;
static Pack<2491> a5;
static Pack<3599> a6;
static Pack<4757> a7;
static Pack<5767> a8;
static Pack<97> a9;
static Pack<103> a10;
static Pack<83> a11;
static Pack<109> a12;
static Pack<127> a13;
struct Pieces {
    unsigned short offset[14];
    void init(U z){
        offset[0]=a0.reduce(z);
        offset[1]=a1.reduce(z);
        offset[2]=a2.reduce(z);
        offset[3]=a3.reduce(z);
        offset[4]=a4.reduce(z);
        offset[5]=a5.reduce(z);
        offset[6]=a6.reduce(z);
        offset[7]=a7.reduce(z);
        offset[8]=a8.reduce(z);
        offset[9]=a9.reduce(z);
        offset[10]=a10.reduce(z);
        offset[11]=a11.reduce(z);
        offset[12]=a12.reduce(z);
        offset[13]=a13.reduce(z);
    }
};
struct Cursor {
    W *values[14];
    void init(U z){
        values[0]=a0.start(z);
        values[1]=a1.start(z);
        values[2]=a2.start(z);
        values[3]=a3.start(z);
        values[4]=a4.start(z);
        values[5]=a5.start(z);
        values[6]=a6.start(z);
        values[7]=a7.start(z);
        values[8]=a8.start(z);
        values[9]=a9.start(z);
        values[10]=a10.start(z);
        values[11]=a11.start(z);
        values[12]=a12.start(z);
        values[13]=a13.start(z);
    }
    void negate(U z){
        values[0]=a0.negative(z);
        values[1]=a1.negative(z);
        values[2]=a2.negative(z);
        values[3]=a3.negative(z);
        values[4]=a4.negative(z);
        values[5]=a5.negative(z);
        values[6]=a6.negative(z);
        values[7]=a7.negative(z);
        values[8]=a8.negative(z);
        values[9]=a9.negative(z);
        values[10]=a10.negative(z);
        values[11]=a11.negative(z);
        values[12]=a12.negative(z);
        values[13]=a13.negative(z);
    }
    inline W get(const Pieces &x)const {
        return values[0][x.offset[0]]+
               values[1][x.offset[1]]+
               values[2][x.offset[2]]+
               values[3][x.offset[3]]+
               values[4][x.offset[4]]+
               values[5][x.offset[5]]+
               values[6][x.offset[6]]+
               values[7][x.offset[7]]+
               values[8][x.offset[8]]+
               values[9][x.offset[9]]+
               values[10][x.offset[10]]+
               values[11][x.offset[11]]+
               values[12][x.offset[12]]+values[13][x.offset[13]];
    }
};
inline W probe(U z){
    Cursor c;c.init(z);
    Pieces x{};return c.get(x);
}
constexpr W low41=(1ULL<<41)-1;
constexpr unsigned char lowp[]={0,3,6,8,10,12,14,16,18,21,22,20,23,24};
constexpr unsigned char np[]={3,3,2,2,2,2,2,2,2,1,1,1,1,1};
inline bool fallback(U J,W flags){
   int h=__builtin_ctzll(flags),k=lowp[h];
   for(int i=k;i<k+np[h];i++)if(J*squares[i].iv2<=squares[i].threshold)return original(4*J);
   return false;
}
inline bool plausible(U z,unsigned h,unsigned b,int hflag,int bflag){
   if(hflag){
      auto v=vquick[h];
      if(v==~0U||z%v==0)return original(4*z);
   }
   if(bflag){
      auto u=uquick[b];
      if(u==~0U||z%u==0)return original(4*z);
   }
   return false;
}
inline bool finish(U z,W k){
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

inline bool powerful(U z){
  assert(z>0&& !(z&3));
  if(!W(z))z>>=64;
  z>>=__builtin_ctzll(W(z));
  assert(z<lim);
  W k=probe(z);
  if(k>>45)return original(4*z);
  k&=low41;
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

struct Cell{int i,q,d,t,r,h,a,b;};
struct Tot{long long na=0,nc=0,oriented=0,test=0,good=0,prim=0;};
int main(){
#ifdef NDEBUG
#error Assertions must be enabled
#endif
for(int p=2;p<M;p++)if(!sieve[p]){
 primes.push_back(p);
 if(p>=5&&(p<=83||p==97||p==103||p==109||p==127))trial.emplace_back(p);
 for(int j=2*p;j<M;j+=p)sieve[j]=true;
 }
 int n=0;
 a0.init(0);a1.init(1);a2.init(2);a3.init(3);a4.init(4);a5.init(5);a6.init(6);a7.init(7);a8.init(8);a9.init(9);a10.init(10);a11.init(11);a12.init(12);a13.init(13);
 assert(trial.size()==25);
 for(int i=0;i<trial.size();i++)squares[i]=Inv(trial[i]);
 int used[25]={};int zgroup[14]={385,4199,667,1147,1763,2491,3599,4757,5767,97,103,83,109,127};
 for(int i=0;i<14;i++)for(int j=lowp[i];j<lowp[i]+np[i];j++){
    assert(zgroup[i]%trial[j].p==0);used[j]++;
 }
 for(int j:used)assert(j==1);
 for(U a=1;a<(1<<24);a+=2){
     if(a*a*a*a*a>=lim)break;
     bool ok=true;
     for(const auto& t:trial)if(a%t.p==0)ok=false;
     if(!ok)continue;
     auto [v,w]=key(a);
     assert((probe(a)&low41)==(W(v)+(W(w)<<21)));
     pres[v>>3]|=1<<(v&7);
     unsigned k=key(a*a).second;prec[k>>3]|=1<<(k&7);
     vmap[(W(a)&7)>>1][v>>3]|=1<<(v&7);
     auto extra=probe(a*a)>>41;
     unsigned ku=k+extra*531441;
     assert(ku<4782969);
     add_index(vquick[v],unsigned(a));
     add_index(uquick[ku],unsigned(a));
     umap[ku>>3]|=1<<(ku&7);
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
      auto [v,w]=key(q);assert((probe(q)&low41)==(W(v)+(W(w)<<21)));
   }else assert(probe(q)>>45);
   assert(original(q*4)==powerful(q*4));
   W pk=probe(q);
   if((q&1)&&pk>>45)assert(fallback(q,pk>>45)==original(q*4));
   U A=q/2,C=q-A;Cursor aa;Pieces cc;
   aa.init(A);cc.init(C);
   assert(aa.get(cc)==probe(q));
   aa.negate(A);cc.init(q+A);
   assert(aa.get(cc)==probe(q));
 }

 cout<<"Small factors "<<n<<endl;

 // Independent controls against the defining prime-exponent condition.
 int hits=0;
 for(unsigned j=1;j<100000;j+=2){
    unsigned f=j;
    bool oracle=true;
    for(unsigned p=3;p*p<=f;p+=2){
       int e=0;
       while(f%p==0){f/=p;++e;}
       if(e==1)oracle=false;
    }
    if(f>1)oracle=false;
    assert(oracle==powerful(U(4)*j));hits+=oracle;
 }
 auto full=[](U z,W v){
   if(v>>45)return fallback(z,v>>45);
   int k=v&mask,b=((v&low41)>>21)+(v>>41)*531441;
   int hf=(vmap[(W(z)&7)>>1][k>>3]>>(k&7))&1,bf=(umap[b>>3]>>(b&7))&1;
   return (hf|bf)&&plausible(z,k,b,hf,bf);
 };
 for(int j=0;j<20000;j++){
    U b=(random()%16000000)|1, d=(random()%16000000)|1;
    while(b%131==0)b+=2;
    while(d%131==0)d+=2;
    U z=b*b*d*d*d;
    while(z>=(lim/131)){if(b>d)b=(b/2)|1;else d=(d/2)|1;z=b*b*d*d*d;}
    while(b%131==0)b-=2; while(d%131==0)d-=2; z=b*b*d*d*d;
    assert(full(z,probe(z)));
    assert(!full(131*z,probe(131*z)));
    U q=(((U(random())<<64)+random())%(lim-1))|1;
    assert(q<lim && full(q,probe(q))==original(q));
 }
 cout<<"Controls 50000 odd ("<<hits<<" powerful), 20000 constructed hits, 20000 first orders at 131 and 20000 random comparisons"<<endl;
 const unsigned cap=1u<<30;
 vector<bool> sf(cap,true);
 for(int p:primes){
   if(p*p>=cap)break;
   for(unsigned j=p*p;j<cap;j+=p*p)sf[j]=false;
 }
 struct Job{int k,h,i,j,x,X,y,Y,tag,p,e;};
 vector<Job> jobs;Job w;
 while(cin>>w.k>>w.h>>w.i>>w.j>>w.x>>w.X>>w.y>>w.Y>>w.tag>>w.p>>w.e){
   assert(w.k==1||w.k==2);
   assert(w.x>0&&w.x<w.X&&w.X<cap&&w.y>0&&w.y<w.Y&&w.Y<cap);
   assert(w.tag>=1&&w.tag<=3&&w.e>=0&&w.e<=8&&w.p>0);
   assert((w.k==1)==(TOP==113));
   jobs.push_back(w);
 }
 assert(cin.eof()&&!jobs.empty());
 unsigned long long cnt=0,checked=0,good=0,bad=0;
 #pragma omp parallel for ordered schedule(dynamic,1) reduction(+:cnt,checked,good,bad)
 for(size_t s=0;s<jobs.size();s++){
   auto [k,h,id,jd,x0,x1,y0,y1,tag,p,e]=jobs[s];
   U fx=k==1?32:1,fy=k==2?128:1;
   if(tag==1)fx*=243;
   for(int i=0;i<e;i++)fy*=p;
   vector<U>C; vector<Pieces> parts;
   for(int y=y0|1;y<y1;y+=2)if(y%3&&gcd(y,p)==1&&sf[y]){
     U t=U(y)*y,c=fy*t*t*t;
     C.push_back(c);
     Pieces v;v.init(c);
     for(int i=0;i<14;i++)v.offset[i]=(zgroup[i]-v.offset[i])%zgroup[i];
     parts.push_back(v);
   }
   assert(C.empty()||fx*U(x0)*x0*x0*x0>C.back());
   int xs=0; W found=0,primitive=0,tests=0;
   bool nine=tag==3&&fx%3==fy%3;
   for(int x=x0|1;x<x1;x+=2)if(sf[x]&&gcd(x,p)==1&&((tag==2)?x%3==0:x%3!=0)){
      U t=U(x)*x,A=fx*t*t;
      if(nine&&A%9!=fy%9)continue;
      assert(A<lim);xs++;
      Cursor cur;cur.init(A);
      for(size_t j=0;j<C.size();j++){
          U z=A-C[j];
          W v=cur.get(parts[j]);
          bool result=full(z,v);
          if((j==0&&(xs&31)==1)||((j+xs)%8192==0)){
            tests++;
            assert((z&1)&&(!nine||!(z%9))&&v==probe(z));
            assert(result==original(z));
          }
          if(result){
            assert(original(z));
            found++;
            if(gcd128(A,C[j])==1)primitive++;
          }
      }
   }
   W count=W(xs)*C.size();cnt+=count;good+=found;bad+=primitive;checked+=tests;
   #pragma omp ordered
   cout<<k<<" "<<h<<" "<<tag<<" "<<p<<" "<<e<<" "<<xs<<" "<<C.size()<<" "<<count<<" "<<found<<" "<<primitive<<" "<<tests<<endl;
 }
 cout<<"total "<<jobs.size()<<" "<<cnt<<" "<<good<<" "<<bad<<" "<<checked<<endl;
 assert(!bad);
}
