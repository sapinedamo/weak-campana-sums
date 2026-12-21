// See README.md for replay. Reads arrays from cusp.txt on standard input.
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
#ifdef NDEBUG
#error Enable assertions
#endif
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




 int y0,q0,a0,b0,d0;
 long long tot=0,good=0,hits=0;
 int controls=0;
 for(U n=1;n<5000;n+=2){
   U r=n;
   bool ok=true;
   for(U i=3;i*i<=r;i+=2){
      int e=0;
      while(r%i==0)r/=i,e++;
      if(e==1)ok=false;
   }
   if(r>1)ok=false;
   assert(ok==powerful(n));controls+=ok;
 }
 assert(powerful(U(131)*131));
 assert(powerful(U(131)*131*131));
 assert(!powerful(U(131)*131*137));
 cout<<"control "<<controls<<endl;
 while(cin >>y0>>q0>>a0>>b0>>d0){
    U y=y0,c=5*y*y*y*y*y*y;
    for(U x=a0;x<=b0;x+=2*d0){
        U a=32*x*x*x*x*q0;
        assert(a<c && 1000*a>992*c && c+a<(U(1)<<100));
        tot++;
        if(powerful(a+c)){
           good++;
           cout<<"good "<<q0<<" "<<y0<<" "<<dec(x)<<endl;
           if(gcd128(a,c)==1)hits++;
        }
    }
 }
 cout<<"positions "<<tot<<" powerful "<<good<<" primitive "<<hits<<endl;
 assert(tot==193877 && !hits);
}
