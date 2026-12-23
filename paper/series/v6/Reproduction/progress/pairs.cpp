// g++ -std=c++17 -O3 -march=native -fopenmp pairs.cpp -o pairs
// Input d, g, H, K. Require gcd(x,d)=g. Enumerate pairs of squarefree kernels <= K.
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
#ifdef NDEBUG
#error Keep assertions enabled
#endif
using U=unsigned __int128;
using L=uint64_t;
U sq(L x){return U(x)*x;}
L isq(U n) {
 L x=sqrtl(n);
 while (sq(x)>n)--x;
 while (sq(x+1)<=n)++x;
 return x;
}
bool isc(U z){
 L y=cbrtl(z);while(sq(y)*y>z)--y;while(sq(y+1)*(y+1)<=z)++y;
 return sq(y)*y==z;
}
vector<unsigned> primes;
bool powerful(U n,int g){
 assert(n>0&&n<(U(1)<<90));
 for(auto p:primes){
  if(n%p)continue;
  n/=p;
  if(n%p && g%p)return false;
  while(n%p==0)n/=p;
 }
 return sq(isq(n))==n || isc(n);
}
struct count_t{
 L pairs=0,near=0,convergents=0,cases=0,hits=0;
};
struct Search{
 int d,g,H,K,v,delta; bool adjacent;
 U cap;
 void check(L A,L B,L s,L t,count_t& c){
    if(!s||!t||s>=(1ull<<45)||t>=(1ull<<45))return;
    if(t%(A/gcd(A,L(g)))||s%(B/gcd(B,L(g))))return;
    U lo=sq(t)*A;
    if(lo+delta!=sq(s)*B||lo+v>=cap)return;
    if(gcd(s,t)>1||gcd(L(lo%v),L(v))!=1)return;
    ++c.cases;
    U u=lo+v;
    if(powerful(lo,g)&&powerful(u,g)&&powerful(u+v,g)){
       ++c.hits;
       #pragma omp critical
       cout<<"HIT "<<d<<" "<<g<<" "<<A<<" "<<B<<" "<<s<<" "<<t<<endl;
    }
 }
 void searchpair(L A,L B,count_t& c){
    ++c.pairs;
    const L D=A*B,m=isq(D);
    if(D==m*m){
       assert(A==B&&A==1);
       for(int h=1;h<=delta;h++)if(delta%h==0&&(h+delta/h)%2==0&&h<delta/h)
           check(A,B,(delta/h+h)/2,(delta/h-h)/2,c);
       return;
    }
    const bool near=D<L(delta*delta); c.near+=near;
    // Continued fractions of sqrt(D)/B. prev = p_{k-1}/q_{k-1}.
    const L tmax=isq((cap-v-1)/A);
    L P=0,Q=B,a=m/Q;
    L p0=1,q0=0,p=a,q=1;
    while(q<=tmax){
       ++c.convergents;
       L R=a*Q-P;assert(R<=m);
       P=R;Q=(D-P*P)/Q;assert(Q);
       a=(m+P)/Q;
       L qnext=a*q+q0,pnext=a*p+p0;
       if(!near)check(A,B,p,q,c);
       else {
          // q <= t < qnext; t = i q + j q0 with |j| < 1+delta/(2 sqrt(D)).
          int L0=1+delta/(2*m);
          for(int j=-L0;j<=L0;++j){
             int64_t n=int64_t(q0)*j;
             int64_t minI=(int64_t(q)-n)/int64_t(q)-1;
             int64_t maxI=(int64_t(min(qnext-1,tmax))-n)/int64_t(q)+1;
             for(int64_t i=minI;i<=maxI;i++){
                int64_t t=i*int64_t(q)+n,s=i*int64_t(p)+j*int64_t(p0);
                if(t<int64_t(q)||t>=int64_t(qnext)||t>int64_t(tmax)||s<=0)continue;
                check(A,B,L(s),L(t),c);
             }
          }
       }
       q0=q;p0=p;q=qnext;p=pnext;
    }
 }
 void run(){
    v=d/g; adjacent=(v%4==0||g==4);delta=adjacent?v:2*v;
    assert(1<=d&&d<=24&&d%g==0&&H>=16&&H<=89&&K<=262144);
    cap=U(1)<<H;
    vector<bool> sf(K+1,true);
    for(auto p:primes){
       if(L(p)*p>K)break;
       for(int j=p*p;j<=K;j+=p*p)sf[j]=false;
    }
    vector<int> vals,leg(K+1);
    for(int b=1;b<=K;++b)if(sf[b]&&gcd(b,v)==1&&(g==4||(b&1))){
       int s=0;
       for(int p:primes){
         if(p>v)break;
         if(p==2||v%p)continue;
         bool ok=false;
         for(int h=1;h<p;++h)if((h*h-b)%p==0)ok=true;
         s=2*s+ok;
       }
       leg[b]=s;vals.push_back(b);
    }
    L pairs=0,near=0,conv=0,cases=0,hits=0;
    #pragma omp parallel for schedule(dynamic,16) reduction(+:pairs,near,conv,cases,hits)
    for(unsigned k=0;k<vals.size();++k){
       L A=vals[k];
       if((v&1)&&g!=4&&(A+v)%4)continue;
       count_t ct;
       for(L B:vals){
          if(g!=4&&((A+delta)&7)!=(B&7))continue;
          if(leg[A]!=leg[B]||gcd(A,B)>1)continue;
          searchpair(A,B,ct);
       }
       pairs+=ct.pairs;near+=ct.near;conv+=ct.convergents;cases+=ct.cases;hits+=ct.hits;
    }
    cout<<"d "<<d<<" g "<<g<<" H "<<H<<" K "<<K<<" pairs "<<pairs<<" near "<<near<<" convergents "<<conv<<" cases "<<cases<<" hits "<<hits<<endl;
    assert(d==24?hits>0:hits==0);
 }
};
int main(){
 vector<bool> mark(262145);
 for(int i=2;i<=262144;++i)if(!mark[i]){
  primes.push_back(i);for(int j=2*i;j<=262144;j+=i)mark[j]=true;
 }
 Search a;
 while(cin>>a.d>>a.g>>a.H>>a.K)a.run();
 assert(cin.eof());
}
