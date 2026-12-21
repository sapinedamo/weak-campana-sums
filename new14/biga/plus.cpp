// See README.md for replay. Reads arrays from missing.py on standard input.
#include <bits/stdc++.h>
#include <gmp.h>
using namespace std;
using U=unsigned __int128;
const int M=1<<19;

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
    assert(z<(U(1)<<95));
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
 for(U a=1;a<(1<<19);a+=2){
     bool ok=true;
     for(const auto& t:trial)if(a%t.p==0)ok=false;
     if(!ok)continue;
     sv[key(a).first].push_back(a);
     su[key(a*a).second].push_back(a);
     n++;
 }
 cout<<"Small factors "<<n<<endl;




 unsigned n1,n2,m;
 long long count[2]={},yes[2]={},good[2]={},hits=0;
 while(fread(&n1,4,1,stdin)==1){
     assert(fread(&n2,4,1,stdin)==1);
     assert(fread(&m,4,1,stdin)==1 && (m==12||m==13));
     vector<U> C(n2);assert(fread(C.data(),16,n2,stdin)==n2);
     for(int i=0;i<n1;i++){
        unsigned z[2];assert(fread(z,4,2,stdin)==2);
        U x=z[0],A=x*x*x*x*z[1];
        for(U v:C){
           count[m-12]++;
           if(A<=v)continue;
           yes[m-12]++;
           for(U J:{A-v,A+v}){
              if(!powerful(J))continue;
              good[m-12]++;
              hits+=gcd128(A,v)==1;
           }
        }
     }
 }
 assert(feof(stdin));
 for(int i=0;i<2;i++)cout<<12+i<<" "<<count[i]<<" "<<yes[i]<<" "<<good[i]<<endl;
 cout<<"total "<<count[0]+count[1]<<" primitive "<<hits<<endl;
 assert(!hits && count[0]+count[1]==40198285);
}
