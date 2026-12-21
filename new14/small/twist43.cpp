#include <bits/stdc++.h>
#include <gmp.h>
using namespace std;
using U=unsigned __int128;
// One multiplier when the difference is divisible by 25. Run with g++ -O3 -fopenmp -std=c++17 twist43.cpp -lgmp -o twist43
const int M=1<<22;
constexpr U lim=U(1)<<107;
bool sieve[M]; vector<int> primes;
struct Item { U x; int score; unsigned mask; bool changed; };
vector<Item> lists[2];
inline int bits(U y) {unsigned long x=y>>64; if(x)return 127-__builtin_clzl(x);return 63-__builtin_clzl((unsigned long)y);}
int frac(U y){int r=bits(y);U z=r>=32?(y>>(r-32)):(y<<(32-r)); for(int i=0;i<6;i++){z=z*z>>32; int c=z>=(U(1)<<33);z>>=c;r=2*r+c;}return r;}
struct test_prime {
    U iv,threshold,p;
    int sq[128]={},cu[128]={};
    test_prime(int q):p(q) {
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
        int j=int(z%t.p);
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
bool powerful(U z){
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
int main(){
 for(int p=2;p<M;p++)if(!sieve[p]){
 primes.push_back(p);
 if(p>2&&p<=127)trial.emplace_back(p);
 for(int j=2*p;j<M;j+=p)sieve[j]=true;
 }
 int n=0;
 for(U a=1;a<(1<<22);a+=2){
     if(a*a*a*a*a>=lim)break;
     bool ok=true;
     for(const auto& t:trial)if(a%t.p==0)ok=false;
     if(!ok)continue;
     sv[key(a).first].push_back(a);
     su[key(a*a).second].push_back(a);
     n++;
 }
 cout<<"Small factors "<<n<<endl;

 static bool repeated[M];static unsigned pmask[M];
 for(size_t i=0;i<primes.size();i++){
   int p=primes[i];
   if(i<32)for(int a=p;a<M;a+=p)pmask[a]|=1u<<i;
   if((long long)p*p<M)for(int a=p*p;a<M;a+=p*p)repeated[a]=true;
 }
 constexpr U minA=U(3)<<104;
 assert(powerful(49)&&powerful(14884)&&powerful(U(131)*131*137*137*137));
 assert(!powerful(17)&&!powerful(U(131)*137*137*137));
 int id=0;
 for(auto [p,e]:vector<pair<int,int>>{{43,6}}){
   int k=1;
   for(int j=5;j<e;j++)k*=p;
   int cost=(e==6?2254:3599)*e*frac(p);
   for(int j=0;j<2;j++){
      lists[j].clear();
      for(U x=1;;x+=2){
        U z=x*x*x*x*x*(j?k:1); if(z>=(U(1)<<106))break;
        if(6*z<=minA)continue;
        assert(x<M);
        if(x%5==0 || repeated[x] || ((x%p==0)!=bool(j)))continue;
        lists[j].push_back({z,12644*frac(z)+(j?cost:0),pmask[x],bool(j)});
      }
   }
   for(int j:{0,1}){
      auto &v=lists[j]; vector<Item> bucket[100];
      for(auto&c:lists[1-j])bucket[c.x%100].push_back(c);
      unsigned long long pairs=0,hits=0,primitive=0;
      #pragma omp parallel for schedule(dynamic,64) reduction(+:pairs,hits,primitive)
      for(size_t i=0;i<v.size();i++){
         auto& a=v[i];
         if(a.x<minA)continue;
         U start=a.x/6+1;auto &w=bucket[a.x%100];
         auto c=lower_bound(w.begin(),w.end(),start,[](auto&z,U x){return z.x<x;});
         for(;c!=w.end()&&c->x<a.x&&a.score+c->score<2711437*64;c++){
            if(a.mask&c->mask)continue;
            U z=a.x-c->x;
            assert(z%100==0);if(z%125==0)continue;
            pairs++;
            if(powerful(z)){
               hits++;
               if(gcd128(a.x,c->x)==1){
                  primitive++;
                  #pragma omp critical
                  cout<<"candidate "<<dec(a.x)<<" "<<dec(c->x)<<" "<<dec(z)<<endl;
               }
            }
         }
      }
      cout<<++id<<" p "<<p<<" e "<<e<<" k "<<k<<" side "<<j<<" A "<<v.size()<<" C "<<lists[1-j].size()<<" tested "<<pairs<<" powerful "<<hits<<" primitive "<<primitive<<endl;
      assert(primitive==0);
   }
 }
}
