#include <bits/stdc++.h>
#include <gmp.h>
using namespace std;
using U=unsigned __int128;
const int M=1<<20;

bool sieve[M]; vector<int> primes;
struct Item { U x; int score; unsigned mask; };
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
keys sv(1<<18),su(531441);
pair<int,int> key(U z){
    int a=0,b=0,na=0,nb=0;
    for(const auto& t:trial){
        int j=int(z%t.p);
        if(na<18){a=2*a+t.sq[j];na++;}
        if(nb<12&&t.p%3==1){b=3*b+t.cu[j];nb++;}
        if(na==18&&nb==12)break;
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
    assert(z>0 && (z&1));

    for(const auto& t:trial){
        U y=z*t.iv;
        if(y>t.threshold)continue;
        y*=t.iv;
        if(y>t.threshold)return false;
        do{z=y;y*=t.iv;}while(y<=t.threshold);
    }
    if(z==1)return true;
    assert(z<(U(1)<<100));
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
 for(U a=1;a<(1<<20);a+=2){
     bool ok=true;
     for(const auto& t:trial)if(a%t.p==0)ok=false;
     if(!ok)continue;
     sv[key(a).first].push_back(a);
     su[key(a*a).second].push_back(a);
     n++;
 }
 cout<<"Small factors "<<n<<endl;

 auto make=[&](int l,int h,int pw){
    vector<Item> out;
    for(int z=l;z<=h;z+=2){
       if(pw==6&&z%3==0)continue;
       U v=pw==4?32:1;
       for(int i=0;i<pw;i++)v*=z;
       unsigned mask=0;
       for(int i=1;i<32;i++)if(z%primes[i]==0)mask|=1u<<i;
       out.push_back({v,z,mask});
    }
    return out;
 };
 auto X=make(7692001,8935999,4);
 auto Y=make(90985,94673,6);
 long long pairs=0,good=0,hits=0;
 #pragma omp parallel for num_threads(4) schedule(dynamic,1) reduction(+:pairs,good,hits)
 for(unsigned i=0;i<Y.size();i++){
    auto y=Y[i];
    for(auto x:X){
       if(100000*x.x<=19755*y.x)continue;
       if(100000*x.x>=28337*y.x)break;
       if(x.mask&y.mask)continue;
       pairs++;
       U J=y.x-x.x;
       if(powerful(J)){
          good++;
          if(gcd128(x.x,y.x)==1){
            hits++;
            #pragma omp critical
            cout<<x.score<<" "<<y.score<<" "<<dec(J)<<endl;
          }
       }
    }
 }
 cout<<"Bases "<<X.size()<<" "<<Y.size()<<endl;
 cout<<"Tests "<<pairs<<" powerful "<<good<<" coprime "<<hits<<endl;
 assert(!hits);
}
