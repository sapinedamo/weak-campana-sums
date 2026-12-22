// CPU replay of group H=105,r=3,s=0, using the existing CPU character test.
// Compile with -DTOP=104 -I../reverse . Include V3 files band.cpp and shape.cpp there.
#define main domains_main
#include "domains.cpp"
#undef main
#include <omp.h>
namespace old {
#include "band.cpp"
}
static_assert(old::lim==B/4);
constexpr int countC=367;
constexpr int words=(countC+63)/64;
constexpr int ps[]={3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,97,103,109,127};
constexpr int np=sizeof(ps)/sizeof(int);
using Bits=array<W,words>;
vector<Bits> bad[np];
template<int i>
inline const Bits& lookup(V a){
    constexpr W d=W(ps[i])*ps[i];
    constexpr W t=(1ull<<32)%d;
    constexpr W u=(t*t)%d;
    constexpr W v=(t*u)%d;
    W r=uint32_t(a)+t*uint32_t(a>>32)+u*uint32_t(a>>64)+v*uint32_t(a>>96);
    return bad[i][r%d];
}
template<int... i>
inline Bits screen(V a,integer_sequence<int,i...>){
    const Bits* r[]={&lookup<i>(a)...};
    Bits out;
    for(int k=0;k<words;++k)
        out[k]=~((*r[i])[k]|...);
    out[words-1]&=(W(1)<<(countC%64))-1;
    return out;
}
string dec(V n){
    if(n<10)return string(1,'0'+n);
    return dec(n/10)+dec(n%10);
}
int main(){
    auto L=read("list.txt"), F=read("forced.txt");
    vector<V> C;
    for(auto c:L)if(c>=B/2 && c<B && c%4==3 && !binary_search(F.begin(),F.end(),c))
      C.push_back(c);
    assert(C.size()==countC);
    old::prepare(0,nullptr);old::tables();old::controls();
    old::Pieces piece[countC];
    for(int j=0;j<countC;j++)piece[j].init(C[j]>>2);
    for(int i=0;i<np;++i){
      int p=ps[i],d=p*p;
      bad[i].resize(d);
      for(int j=0;j<countC;++j){
        int k=C[j]%d;
        for(int u=k%p;u<d;u+=p)
          if(u!=k || (p<=47 && u%p==0))
            bad[i][u][j/64]|=W(1)<<(j%64);
      }
    }
    init();extend(primes.size(),1,0);
    sort(cores.begin(),cores.end(),[](auto&x,auto&y){return x.b<y.b;});
    for(int i=1;i<=10000;++i)logs[i]=lg(i);
    V z=C.back();
    W n=0,tight=0,tests=0,good=0,primitive=0;
    ostringstream rep;rep<<"[";
    for(auto [b,p]:cores){
      if(b>z)break;
      if((b&3)!=3)continue;
      int t=cut(105,p);
      if(10000*b>=z*t)continue;
      int u=b%3?cut(105,p+523000):t;
      for(W j=1;;j+=2){
        V a=b*j*j*j*j;
        if(a*10000>=t*z)break;
        int k=j%3?t:u;
        if(a*10000>=k*z)continue;
        ++n;
        int start=upper_bound(C.begin(),C.end(),a*10000/k)-C.begin();
        tight+=countC-start;
        Bits mask=screen(a,make_integer_sequence<int,np>{});
        mask[start/64]&=(~W(0))<<(start%64);
        old::Cursor h;h.negate(a>>2);
        for(int t=start/64;t<words;++t)
          for(W m=mask[t];m;m&=m-1){
            int i=64*t+__builtin_ctzll(m);
            V c=C[i],d=c-a;
            ++tests;
            if(!old::quick(d>>2,h.get(piece[i])))continue;
            assert(d%4==0 && a*10000<k*c && old::original(d));
            V g=old::gcd128(a,c);
            if(g==1)++primitive;
            if(good++)rep<<", ";
            rep<<"("<<dec(a)<<", "<<dec(c)<<", "<<dec(g)<<")";
          }
        if(n%5000000==0)cout<<"rows "<<n<<" checked "<<tests<<" powerful "<<good<<endl;
      }
    }
    rep<<"]";string repr=rep.str();
    Sha sh;sh.append(vector<char>(repr.begin(),repr.end()));
    cout<<"105 3 0 "<<countC<<" "<<n<<" "<<n*countC<<" "<<tight<<" "<<tests<<" "<<good<<" "<<primitive<<" "<<sh.finish()<<endl;
    assert(n==46875889 && tight==15867758678ULL && primitive==0);
}
