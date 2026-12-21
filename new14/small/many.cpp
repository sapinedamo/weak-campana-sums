#include <bits/stdc++.h>
#include <gmp.h>
using namespace std;
using U=unsigned __int128;
// At least five odd prime orders above five on both inputs combined. Run with g++ -O3 -fopenmp -std=c++17 many.cpp -lgmp -o many
const int M=1<<22;
constexpr U lim=U(1)<<107;
bool sieve[M]; vector<int> primes;
struct Item { U x; int score; unsigned mask; int lower; };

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

constexpr int cap=2711437*64;
constexpr int qlog=12644;
vector<Item> boxes[7][7];
int prices[4096][7];
int top;
void generate(U x,int index,int charge,unsigned mask,int n){
    assert(n<=5);
    if(x*600>100*(U(1)<<90)){
       int score=qlog*frac(x)+charge;
       int base=score+qlog*frac(x>=U(1)<<90?100*x/600:U(1)<<90);
       for(int m=max(0,top-n);m<=5;m++){
           if(base+prices[mask&4095][m]<cap)boxes[n][m].push_back({x,score,mask,base});
       }
    }
    for(int i=index;i<(int)primes.size();i++){
       U p=primes[i],y=x;
       for(int j=0;j<5;j++)if((y*=p)>=(U(1)<<101))return;
       unsigned pm=mask|(i<32?1u<<i:0);
       for(int e=5;y<(U(1)<<101);e++,y*=p){
         int rate=e==5?0:e==6?(p==3?6800:2254):3599;
         int d=charge+rate*e*frac(p);
         if(d+qlog*177*64<cap)generate(y,i+1,d,pm,n+(e>5));
       }
    }
}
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

 top=5;
 for(int mask=0;mask<4096;mask++){
   vector<int> q;
   for(int i=1;i<17;i++)if(!(mask>>i&1)){
      int p=primes[i];
      int val=(p==3?3599*7:2254*6)*frac(p);
      q.push_back(val);
   }
   sort(q.begin(),q.end());assert(q.size()>=5);
   for(int m=1;m<=5;m++)prices[mask][m]=prices[mask][m-1]+q[m-1];
 }
 generate(1,1,0,0,0);
 for(int n=1;n<=5;n++)for(int m=0;m<=n;m++)if(n+m>=top){
   auto &v=boxes[n][m]; auto&w=boxes[m][n];

   auto lessScore=[](auto &a,auto &b){return a.x<b.x;};
   sort(v.begin(),v.end(),lessScore);sort(w.begin(),w.end(),lessScore);
   unsigned long long pairs=0,hits=0,primitive=0;
   #pragma omp parallel for schedule(dynamic,64) reduction(+:pairs,hits,primitive)
   for(size_t i=0;i<v.size();i++){
      auto&a=v[i];
      for(int s=0;s<=(m!=n);s++){
       if(s==0 && a.x<U(1)<<90) continue;
       U left=s?582*a.x/100+1:a.x/6+1, right=s?6*a.x:(100*a.x+581)/582;
       if(s)left=max(left,U(1)<<90);
       auto iter=lower_bound(w.begin(),w.end(),left,[](auto &z,U k){return z.x<k;});
       for(;iter!=w.end()&&iter->x<right;++iter){
         auto &c=*iter;
         if(a.score+c.score>=cap)continue;
         if(a.mask&c.mask)continue;
         if((a.x&3)!=(c.x&3))continue;
         if(n==m&&a.x<=c.x)continue;
         U x=max(a.x,c.x),y=min(a.x,c.x);
         if(100*x<=582*y||x>=6*y||x<(U(1)<<90))continue;
         pairs++;
         if(powerful(x-y)){
            hits++;
            if(gcd128(x,y)==1){
               primitive++;
               #pragma omp critical
               cout<<"Candidate "<<dec(x)<<" "<<dec(y)<<" "<<dec(x-y)<<endl;
            }
         }
      }
   }
   }
   cout<<n<<"+"<<m<<" X "<<v.size()<<" Y "<<w.size()<<" tested "<<pairs<<" powerful "<<hits<<" primitive "<<primitive<<endl;
   assert(!primitive);
 }
}
