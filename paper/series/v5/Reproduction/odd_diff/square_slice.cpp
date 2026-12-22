// C++17, g++ -O3 -march=native -fopenmp, no NDEBUG. Output x^2-y^3 and x^2+y^3 checked separately.
#include <bits/stdc++.h>
using namespace std;
using U=uint64_t; using V=__uint128_t;
V sq(U n){return V(n)*n;}
V cu(U n){return sq(n)*n;}
U root(V n){
 U q=std::sqrt((long double)n);
 while(sq(q)>n)--q;
 while(sq(q+1)<=n)++q;
 return q;
}
U cb(V n){
 U q=std::cbrt((long double)n);
 while(cu(q)>n)--q;
 while(cu(q+1)<=n)++q;
 return q;
}
vector<unsigned> primes;
bool oddpower(V z) {
 while(!(z&1))z>>=1;
 for(unsigned p:primes){
  if(z%p)continue;
  z/=p;
  if(z%p)return false;
  do {z/=p;}while(z%p==0);
  if(z==1)return true;
 }
 return sq(root(z))==z || cu(cb(z))==z;
}
const U WIDTH=23, MASK=(1ULL<<WIDTH)-1;
vector<uint16_t> f(1<<WIDTH),g(1<<WIDTH),l(1<<WIDTH),h(1<<WIDTH);
template<bool write>inline bool test(U z){ // z is x^2 +- y^3 mod 2^64, ord_2=1
 U i=(z>>2)&MASK, j=(z>>30)&MASK;
 unsigned a=1u<<((z>>25)&15),b=1u<<((z>>53)&15);
 U w=z*0xc2b2ae3d27d4eb4fULL;
 U k=(w>>9)&MASK, m=(w>>41)&MASK;
 unsigned c=1u<<((w>>5)&15),d=1u<<((w>>37)&15);
 if(write){f[i]|=a;g[j]|=b;l[k]|=c;h[m]|=d;return true;}
 return (f[i]&a)&&(g[j]&b)&&(l[k]&c)&&(h[m]&d);
}
int main(int argc,char**argv){
#ifdef NDEBUG
#error Assertions required
#endif
 assert(argc==5);
 U first=stoull(argv[1]),last=stoull(argv[2]),Y=stoull(argv[3]),Z=stoull(argv[4]);
 assert(1<=Y && Y<=Z && first<=last&&last<(U(1)<<37)&&Z<(U(1)<<24)&&sq(first)>cu(Z));
 for(unsigned p=3;p<=32768;p+=2){bool ok=true;for(unsigned j=3;j*j<=p;j+=2)if(p%j==0)ok=false;if(ok)primes.push_back(p);}
 auto sf=[](U n){vector<char> a(n+1,1);for(U p=2;p*p<=n;p++)if(a[p])for(U j=p*p;j<=n;j+=p*p)a[j]=0;return a;};
 auto fy=sf(Z),fd=sf(cb((sq(last)+cu(Z))/2));
 U ny=0,nt=0,nw=0,nh=0,ng=0;
 for(U X=first;X<=last;X+=16000000){
   U B=min(last,X+15999999);
   for(int s:{-1,1})for(int cl:{0,1}){
  V L=(s>0?sq(X)+cu(Y):sq(X)-cu(Z))/2;
  V H=(s>0?sq(B)+cu(Z):sq(B)-cu(Y))/2;
  fill(f.begin(),f.end(),0); fill(g.begin(),g.end(),0);fill(l.begin(),l.end(),0);fill(h.begin(),h.end(),0);
  U num=0;
  for(U d=1,D=cb(H);d<=D;d+=2)if(fd[d] && (cl==0 || d%3==1)){
   V m=cu(d);U lo=root((L-1)/m)+1,hi=root(H/m);
   U step=(cl==0 && d%3!=0)?6:2;
   U start=lo|1;
   if(step==6)while(start%3)start+=2;
   for(U r=start;r<=hi;r+=step){
    V z=m*sq(r);
    if(z%9!=cl)continue;
    test<true>(U(z)*2);++num;
   }
  }
  vector<U> Ys[3];
  for(U y=(Y|1);y<=Z;y+=2)if(fy[y]&&y%3){
   V c=cu(y);
   if(((1+s*U(c))&3)!=2 || ((1+9+s*int(c%9))%9)!=2*cl)continue;
   ++ny;
   int b=int((c%27)*(c%27)%27);
   for(int j=0;j<3;j++)if((27+1+18*j-b)%27!=18)Ys[j].push_back(y);
  }
  U trials=0,pass=0,tested=0,ok=0;
  for(int j=0;j<3;j++)if(!Ys[j].empty()){
   auto &ys=Ys[j];vector<U> vs; for(U y:ys)vs.push_back(s*U(cu(y)));
   vector<U> xs;
   for(U x=(X|1);x<=B;x+=2)if((x%27)*(x%27)%27==1+9*j) xs.push_back(x);
   trials+=xs.size()*vs.size();
   #pragma omp parallel for schedule(static) reduction(+:pass,tested,ok)
   for(size_t i=0;i<xs.size();i++){
    U x=xs[i],a=x*x;
    for(size_t k=0;k<vs.size();k++){
      U z=a+vs[k];if(!test<false>(z))continue;
      ++pass;
      U y=ys[k];
      if(gcd(x,y)>1)continue;
      ++tested;
      V m=sq(x),n=cu(y);
      if(oddpower(m-n)&&oddpower(m+n)){
       ++ok;
       #pragma omp critical
       cout<<"HIT "<<x<<" "<<y<<endl;
      }
    }
   }
  }
  cout<<"x="<<X<<" sign="<<s<<" mod9="<<cl<<" marks="<<num<<" trials="<<trials<<" passed="<<pass<<" coprime="<<tested<<" powerful="<<ok<<endl;
  nt+=trials;nw+=num;nh+=pass;ng+=ok;
 }
 }
 cout<<"total "<<ny<<" "<<nt<<" "<<nw<<" "<<nh<<" "<<ng<<endl;
}
