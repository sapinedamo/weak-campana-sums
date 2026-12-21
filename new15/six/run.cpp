// See README.md for replay. Reads arrays from budget.py on standard input.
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
    assert(z<(U(1)<<96));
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
struct Cell{int m,e,i,q,t,l,a,b;};
int thr[2][761][761],lg[50010];
U H[761];
struct CC {U v; int score; bool pure;};
vector<CC> cs[761];
void generate(U n,int i,int s,bool pure){
    if(n>=H[640]){int j=upper_bound(H+640,H+761,n)-H-1;cs[j].push_back({n,s,pure});}
    for(int z=i;z<(int)primes.size();z++){
        int p=primes[z];U v=n;
        if(p>50000)break;
        if(n>(H[760]-1)/(U(p)*p*p*p*p*p))break;
        v*=U(p)*p*p*p*p*p;
        for(int e=6;v<H[760];e++,v*=p){
            int score=p==3?1087:e==6?0:((e==7?48:79)*lg[p]*e/128);
            generate(v,z+1,s+score,pure&&e==6&&p!=3);
        }
    }
}
struct Tot{long long na=0,nc=0,oriented=0,test=0,good=0,prim=0;};
int main(){
#ifdef NDEBUG
#error Assertions must be enabled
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
 int ctrl=0;
 for(int z=1;z<5000;z+=2){
    int k=z;bool good=true;
    for(int p=3;p*p<=k;p+=2){
        int e=0;
        while(k%p==0){k/=p;e++;}
        if(e==1)good=false;
    }
    if(k>1)good=false;
    assert(powerful(z)==good);ctrl+=good;
 }
 assert(powerful(U(131)*131*137*137*137));
 assert(!powerful(U(131)*131*137));
 cout<<"rough "<<n<<" control "<<ctrl<<endl;
 vector<Cell>jobs;
 char type;int np=1;
 while(cin>>type){
   if(type=='P'){int e,i,j,t;cin>>e>>i>>j>>t;thr[e][i][j]=t;}
   if(type=='L'){int p,t;cin>>p>>t;assert(p==primes[np++]);lg[p]=t;}
   if(type=='C'){int j;uint64_t a,b;cin>>j>>a>>b;H[j]=(U(a)<<64)+b;}
   if(type=='A'){Cell g;cin>>g.m>>g.e>>g.i>>g.q>>g.t>>g.l>>g.a>>g.b;jobs.push_back(g);}
 }
 assert(primes[np]>=50000&&H[760]==(U(1)<<95));
 generate(1,1,0,true);
 long long cnt=0;
 for(int j=640;j<760;j++)cnt+=cs[j].size();
 cout<<"C "<<cnt<<" jobs "<<jobs.size()<<endl;
 vector<Tot>ledger(jobs.size());
 vector<bool>sf;
 int maxX=1<<22;
 sf.assign(maxX,true);
 for(int p:primes){
    if(p*p>=maxX)break;
    for(int j=p*p;j<maxX;j+=p*p)sf[j]=false;
 }
 #pragma omp parallel for schedule(dynamic,1)
 for(int k=0;k<(int)jobs.size();k++){
    auto [m,e,i,q,t,l,a,b]=jobs[k];auto &T=ledger[k];
    vector<U> vals;
    for(int j=640;j<=i;j++){
      if(1000*H[j+1]<=l*H[i]||thr[e][i][j]==0)continue;
      for(auto [z,s,pure]:cs[j]){
        if(s>=thr[e][i][j]||1000*z<=l*H[i])continue;
        if(e&&pure&&j>=688&&j<728&&H[i+1]<=(U(37)<<85))continue;
        vals.push_back(z);
      }
    }
    T.nc=vals.size();
    assert(b<maxX);
    sort(vals.begin(),vals.end());
    for(int x=a|1;x<=b;x+=2){
      if(!sf[x]||x%q!=0||(t!=2&&(x%3==0)!=t))continue;
      U y=U(x)*x;U A=(y*y*q)<<m;
      assert(A>=H[i]&&A<H[i+1]);
      T.na++;
      auto st=upper_bound(vals.begin(),vals.end(),A*l/1000);
      auto ed=lower_bound(vals.begin(),vals.end(),A);
      T.oriented+=ed-st;
      for(auto j=st;j<ed;j++){
          U J=e?A+*j:A-*j;
          if(!powerful(J))continue;
          T.good++;if(gcd128(A,*j)==1)T.prim++;
      }
    }
 }
 long long cnts[2][2][3]={};
 for(int k=0;k<(int)jobs.size();k++){
    auto [m,e,i,q,t,l,a,b]=jobs[k];auto &T=ledger[k];
    cout<<m<<" "<<e<<" "<<i<<" "<<q<<" "<<t<<" "<<T.na<<" "<<T.nc<<" "<<T.oriented<<" "<<T.good<<" "<<T.prim<<"\n";
    auto &g=cnts[m-10][e];g[0]+=T.oriented;g[1]+=T.good;g[2]+=T.prim;
 }
 for(int i=0;i<2;i++)for(int j=0;j<2;j++){
     auto &z=cnts[i][j];cout<<"Total "<<10+i<<" "<<j<<" "<<z[0]<<" "<<z[1]<<" "<<z[2]<<endl;
     assert(!z[2]);
 }
}
