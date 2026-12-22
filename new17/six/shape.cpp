#include <bits/stdc++.h>
#ifndef COEFF
#define COEFF 5
#endif
static_assert(COEFF==1||COEFF==5||COEFF==13);
#include <gmp.h>
using namespace std;
using U=unsigned __int128;
// See replay.sh for compilation flags and input ranges.
const int M=1<<22;
#ifndef TOP
#define TOP 107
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
    inline unsigned reduce(U z){return ((W(z)&((1ULL<<60)-1))+W(z>>60)*((1ULL<<60)%M))%M;}
    inline W get(W lo,W hi)const {return val[(lo+hi*((1ULL<<60)%M))%M];}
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
int main(int argc,char** argv){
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
 for(U a=1;a<(1<<22);a+=2){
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
#ifdef CONTROL
 // No character or root code is used to construct this trial-division oracle.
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
 // Exercise both smaller-factor lists with controlled positive and negative examples.
 for(int j=0;j<20000;j++){
   U b=(random()%900000)|1, d=(random()%900000)|1;
   if(j&1)b*=13;else d*=5;
   while(b%131==0)b+=2;
   while(d%131==0)d+=2;
   U z=b*b*d*d*d;
   while(z>=lim){if(b>d)b=(b/2)|1;else d=(d/2)|1;z=b*b*d*d*d;}
   assert(powerful(4*z));
   W code=probe(z);
   if(code>>45)assert(fallback(z,code>>45));
   else {
      int h=code&mask,b=((code&low41)>>21)+(code>>41)*531441;
      int hf=(vmap[(W(z)&7)>>1][h>>3]>>(h&7))&1,bf=(umap[b>>3]>>(b&7))&1;
      assert(plausible(z,h,b,hf,bf));
   }
   while(z*131>=lim||b%131==0||d%131==0){
     if(b%131==0||(d%131!=0&&b>d))b=(b/2)|1;else d=(d/2)|1;
     z=b*b*d*d*d;
   }
   assert(!powerful(4*z*131));
 }
 cout<<"Trial division 50000 odd inputs, powerful "<<hits<<endl;
 cout<<"Constructed 20000 powerful and 20000 exact first orders at 131"<<endl;
 return 0;
#endif
 assert(lim==(U(1)<<107));
 vector<Cell> jobs;
 map<int,vector<U>> values;
 char type;
 int num=0;
 while(cin>>type){
    if(type=='A'){
       Cell g;cin>>g.i>>g.q>>g.d>>g.t>>g.r>>g.h>>g.a>>g.b;
       assert(g.q%4==1&&g.r>0&&g.h<=65536&&g.r<g.h);
       jobs.push_back(g);
    }else{
       assert(type=='C');
       int j;U y;unsigned z;cin>>j>>z;y=z;
       assert(z%2==1&&z%3&&z%COEFF==0);
       values[j].push_back(COEFF*y*y*y*y*y*y);
       ++num;
    }
 }
 assert(!jobs.empty()&&cin.eof());
 cout<<"C "<<num<<" jobs "<<jobs.size()<<endl;
 constexpr int maxX=1<<28;
 vector<bool> sf(maxX,true);
 for(int p:primes){
     if(p*p>=maxX)break;
     for(int r=p*p;r<maxX;r+=p*p)sf[r]=false;
 }
 vector<Tot> ledger(jobs.size());
 #pragma omp parallel for schedule(dynamic,1)
 for(int k=0;k<jobs.size();k++){
    auto [i,q,d,t,r,h,a,b]=jobs[k];
    if(argc==3&&(i<atoi(argv[1])||i>=atoi(argv[2])))continue;
    Tot T;
    const auto &vals=as_const(values).at(i);
    assert(is_sorted(vals.begin(),vals.end())&&b<maxX);
    T.nc=vals.size();
    constexpr int ps[]={3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,97,103,109,127};
    constexpr int count=sizeof(ps)/sizeof(int);
    const int sz=(vals.size()+63)/64;
    assert(sz>0&&sz<=16);
    vector<vector<W>> masks(count);
    for(int s=0;s<count;s++){
       int p=ps[s],m=p*p;
       auto &v=masks[s];v.resize(m*sz);
       for(int j=0;j<vals.size();j++){
           int z=vals[j]%m;
           for(int u=z%p;u<m;u+=p)if(z%p==0||u!=z)
               v[u*sz+j/64]|=W(1)<<(j%64);
       }
    }
    vector<Pieces> parts(vals.size());
    for(int j=0;j<vals.size();j++)parts[j].init(vals[j]>>2);
    int lo=0,hi=0;
    for(int x=(((a+d-1)/d)|1)*d;x<=b;x+=2*d){
       if(!sf[x]||(COEFF!=1 && x%COEFF==0)||(x%3==0)!=t)continue;
       ++T.na;
       U y=U(x)*x,A=y*y*q;
       assert((A&3)==1&&A<(U(1)<<110));
       while(lo<vals.size()&&h*vals[lo]<=(A<<16))++lo;
       while(hi<vals.size()&&r*vals[hi]<(A<<16))++hi;
       assert(lo<=hi);
       T.oriented+=hi-lo;
       if(lo==hi)continue;
       W bad[16]={};
       for(int u=0;u<count;u++){
           unsigned m=ps[u]*ps[u];
           auto v=masks[u].data()+(A%m)*sz;
           for(int j=0;j<sz;j++)bad[j]|=v[j];
       }
       Cursor c;c.negate(A>>2);
       for(int j=lo/64;j<=(hi-1)/64;j++){
          W bits=~bad[j];
          if(j==lo/64)bits&=~W(0)<<(lo%64);
          if(j==(hi-1)/64)bits&=~W(0)>>(63-((hi-1)%64));
          while(bits){
             int k=64*j+__builtin_ctzll(bits);bits&=bits-1;
             ++T.test;
             U C=vals[k],J=C-A;
             if(q%8!=COEFF%8){
                U z=J>>2;
                W v=c.get(parts[k]);
#ifdef CROSS
                assert((z&1)&&v==probe(z));
#endif
                if(v>>45){
                   if(!fallback(z,v>>45))continue;
                }else{
                   int k=v&mask,b=((v&low41)>>21)+(v>>41)*531441;
                   int hf=(vmap[(W(z)&7)>>1][k>>3]>>(k&7))&1,bf=(umap[b>>3]>>(b&7))&1;
                   if(!(hf|bf)||!plausible(z,k,b,hf,bf))continue;
                }
             }else if(!powerful(J))continue;
             assert(original(J));
             ++T.good;
             if(gcd128(A,C)==1)++T.prim;
          }
       }
    }
    ledger[k]=T;
#ifdef TRACE
    #pragma omp critical
    cerr<<"job "<<k<<" "<<T.oriented<<" "<<T.test<<" "<<T.prim<<endl;
#endif
 }
 long long cnts[4]={};
 for(int k=0;k<jobs.size();k++){
    auto [i,q,d,t,r,h,a,b]=jobs[k];
    if(argc==3&&(i<atoi(argv[1])||i>=atoi(argv[2])))continue;
    auto T=ledger[k];
    cout<<i<<" "<<q<<" "<<t<<" "<<T.na<<" "<<T.nc<<" "<<T.oriented<<" "<<T.test<<" "<<T.good<<" "<<T.prim<<"\n";
    cnts[0]+=T.oriented;cnts[1]+=T.test;cnts[2]+=T.good;cnts[3]+=T.prim;
 }
 cout<<"Total "<<cnts[0]<<" "<<cnts[1]<<" "<<cnts[2]<<" "<<cnts[3]<<endl;
 assert(!cnts[3]);
}
