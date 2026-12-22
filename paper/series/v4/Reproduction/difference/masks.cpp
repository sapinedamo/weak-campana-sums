// g++ -O3 -std=c++17 -march=native -mprefer-vector-width=512 masks.cpp -lgmp -lcrypto -o masks
// Independent count of the GPU screen before testing 10000 A < T C.
#define main domains_main
#include "domains.cpp"
#undef main
constexpr int testprimes[]={3,5,7,11,13,17,19,23,29,31,37,41,43,47};
constexpr int np=sizeof(testprimes)/sizeof(int);
W* tables[np];
int words;
template<int i>
inline const W* lookup(V a){
    constexpr W d=W(testprimes[i])*testprimes[i];
    constexpr W t=(1ull<<32)%d;
    constexpr W u=(t*t)%d;
    constexpr W v=(t*u)%d;
    W r=uint32_t(a)+t*uint32_t(a>>32)+u*uint32_t(a>>64)+v*uint32_t(a>>96);
    return tables[i]+(r%d)*words;
}
template<int... i>
inline W screen(V a,integer_sequence<int,i...>){
    const W* r[]={lookup<i>(a)...};
    W total=0;
    for(int k=0;k<words;++k)
        total+=__builtin_popcountll((r[i][k]&...));
    return total;
}
void count_masks(int H,int r,int s,const vector<V>& C){
    words=8*((C.size()+511)/512);
    for(int i=0;i<np;i++){
        int p=testprimes[i], d=p*p;
        tables[i]=(W*)aligned_alloc(64,words*8*d);assert(tables[i]);
        memset(tables[i],0,words*8*d);
        for(int j=0;j<(int)C.size();++j){
            int y=C[j]%d;
            for(int a=0;a<d;a++){
                if(a%p==0&&y%p==0)continue;
                if((a-y)%p==0&&a!=y)continue;
                tables[i][a*words+j/64]|=W(1)<<(j%64);
            }
        }
    }
    W n=0,total=0;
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
            ++n;
            total+=screen(a,make_integer_sequence<int,np>{});
        }
    }
    for(auto q:tables)free(q);
    cout<<H<<" "<<r<<" "<<s<<" "<<C.size()<<" "<<n<<" "<<n*C.size()<<" "<<total<<endl;
}
int main(int argc,char**argv){
  int first=argc>1?atoi(argv[1]):97, last=argc>2?atoi(argv[2]):105;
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
  for(int i=1;i<=10000;++i)logs[i]=lg(i);
  for(auto& [g,C]:groups){
    auto [h,r,s]=g;if(h<first||h>last)continue;
    count_masks(h,r,s,C);
  }
}
