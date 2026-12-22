// Independent enumeration for C>A and 97 <= log2 C < 106.
// g++ -O3 -std=c++17 -march=native domains.cpp -lgmp -lcrypto -o domains
// Run in a directory with list.txt and forced.txt from projection.py --emit.
// ./domains [first-band [last-band]] . Default bands 97..105 inclusive.
#include <bits/stdc++.h>
#include <openssl/evp.h>
#include <gmp.h>
using namespace std;
using W=uint64_t;
using V=__uint128_t;
#ifdef NDEBUG
#error Assertions required.
#endif
static constexpr V B=V(1)<<106;
static constexpr int M=1<<22; // M^5 > B
struct Sha {
  EVP_MD_CTX* h=EVP_MD_CTX_new();
  Sha(){assert(EVP_DigestInit_ex(h,EVP_sha256(),nullptr));}
  template<class T> void append(const vector<T>& x){
    if(!x.empty())assert(EVP_DigestUpdate(h,x.data(),x.size()*sizeof(T)));
  }
  string finish(){
    unsigned char bytes[32];unsigned n;assert(EVP_DigestFinal_ex(h,bytes,&n));assert(n==32);
    ostringstream s; for(auto b:bytes) s<<hex<<setw(2)<<setfill('0')<<int(b);
    return s.str();
  }
  ~Sha(){EVP_MD_CTX_free(h);}
};
vector<V> read(const string& name){
  ifstream f(name);assert(f.good());vector<V> out;string s;
  while(f>>s){
    V z=0;for(char c:s){assert(isdigit(c)); z=10*z+c-'0';assert(z<V(1)<<110);}
    out.push_back(z);
  }
  assert(is_sorted(out.begin(),out.end()) && adjacent_find(out.begin(),out.end())==out.end());
  return out;
}
bool square(V x){
  W s=sqrtl((long double)x);
  while(V(s)*s>x)--s;
  while(V(s+1)*(s+1)<=x)++s;
  return V(s)*s==x;
}
int lg(int p){
  mpz_t z;mpz_init(z);mpz_ui_pow_ui(z,p,1024);
  int result=mpz_sizeinbase(z,2)-1;mpz_clear(z);
  return result;
}
struct Prime{int p,c[3]; V f;};
vector<Prime> primes;
void init(){
  vector<bool> composite(M);
  for(int p=2;p<M;++p)if(!composite[p]){
    for(W j=W(p)*p;j<M;j+=p)composite[j]=true;
    if(p==2)continue;
    V f=V(p)*p*p*p*p;
    if(f>=B)break;
    Prime x{p,{0,0,0},f};
    W l=lg(p); int rates[]={63130,91090,107140},over3[]={1400000,2521000,2378000};
    for(int i=0;i<3;i++){
      int e=5+i;
      x.c[i]=p==3?over3[i]:int(l*e*(e%p?rates[i]:156560)/1024);
    }
    primes.push_back(x);
  }
}
struct Core{V b; int cost;};
vector<Core> cores;
void extend(int j,V b,int cost){
  // The next prime must be smaller than the last. Work only with b<B,
  // independently of any real inequality and without a charge cutoff.
  cores.push_back({b,cost});
  V cap=(B-1)/b;
  for(int i=0;i<j;++i){
    auto &x=primes[i];
    if(x.f>cap)break;
    V a=b*x.f;
    for(int k=0;k<3 && a<B;++k,a*=x.p)
       extend(i,a,cost+x.c[k]);
  }
}
int logs[10001];
int cut(int H,int c){
  auto test=[&](int t)->bool{
    return 36509LL*H*1024+1024LL*c+1036509LL*(logs[t]-logs[10000]-1) > 3795100LL*1024;
  };
  int l=0,r=10000;
  while(r-l>1){int m=(l+r)/2; if(test(m))r=m;else l=m;}
  assert(r==10000||test(r)); assert(r==1||!test(r-1));
  return r;
}
void process(int H,int r,int s,const vector<V>& C){
  if(C.empty())return;
  Sha a_sha,c_sha,t_sha;
  vector<W> lo,hi;
  vector<int32_t> ts;
  for(V c:C){lo.push_back(W(c));hi.push_back(W(c>>64));}
  c_sha.append(lo);c_sha.append(hi);lo.clear();hi.clear();
  W n=0,raw=0,tight=0;
  V z=C.back();
  for(auto [b,p]:cores){
    if(b>z)break;
    if((b&3)!=r || (s && b==1))continue;
    int t=cut(H,p);
    if(10000*b>=z*t)continue;
    int u=b%3?cut(H,p+523000):t;
    for(W j=1;;j+=2){
      V a=b*j*j*j*j;
      if(a*10000>=t*z)break;
      int k=j%3?t:u;
      if(a*10000>=k*z)continue;
      lo.push_back(W(a));hi.push_back(W(a>>64));ts.push_back(k); ++n;
      if(lo.size()>=1<<20){
        a_sha.append(lo);t_sha.append(ts);lo.clear();ts.clear();
      }
      V q=a*10000/k;
      raw+=a<C.front()?C.size():C.end()-upper_bound(C.begin(),C.end(),a);
      tight+=q<C.front()?C.size():C.end()-upper_bound(C.begin(),C.end(),q);
    }
  }
  a_sha.append(lo);a_sha.append(hi);t_sha.append(ts);
  assert(n==hi.size() && tight<=raw && raw<=n*C.size());
  cout<<H<<" "<<r<<" "<<s<<" "<<C.size()<<" "<<n<<" "<<n*C.size()<<" "<<raw<<" "<<tight
      <<" "<<a_sha.finish()<<" "<<c_sha.finish()<<" "<<t_sha.finish()<<endl;
}
int main(int argc,char**argv){
  int first=argc>1?atoi(argv[1]):97, last=argc>2?atoi(argv[2]):105;
  W one=1;assert(*reinterpret_cast<unsigned char*>(&one)==1);
  auto L=read("list.txt"), F=read("forced.txt");
  assert(L.size()==157675 && F.size()==2205 && includes(L.begin(),L.end(),F.begin(),F.end()));
  map<tuple<int,int,int>,vector<V>> groups;
  W count=0,nsq=0;
  for(auto c:L)if(c>=V(1)<<97 && c<B && !binary_search(F.begin(),F.end(),c)){
    int h=127-__builtin_clzll(W(c>>64)); int r=c%4,s=square(c);
    assert((V(1)<<h)<=c && c<V(2)<<h && r%2);
    groups[{h,r,s}].push_back(c);
    ++count;nsq+=s;
  }
  assert(count==66836 && nsq==47760 && groups.size()==27);
  init();extend(primes.size(),1,0);
  sort(cores.begin(),cores.end(),[](auto&x,auto&y){return x.b<y.b;});
  for(size_t i=1;i<cores.size();++i)assert(cores[i].b>cores[i-1].b);
  for(int i=1;i<=10000;++i)logs[i]=lg(i);
  for(auto& [g,C]:groups){
    auto [h,r,s]=g;if(h<first||h>last)continue;
    process(h,r,s,C);
  }
  return 0;
}
