// Independent reduced-centre enumeration for Paper IV. No spectral input.
// g++ -O3 -std=c++17 -fopenmp small.cpp -o small
#include <bits/stdc++.h>
using U=uint64_t;
U root(U a){
 U v=std::sqrt((double)a);
 while((v+1)*(v+1)<=a) ++v;
 while(v*v>a) --v;
 return v;
}
U cube(U a){return a*a*a;}
std::vector<unsigned> primes;
bool powerful(U n,int omit){
 // Trial division through 8192 leaves at most four prime factors.
 for(unsigned p:primes){
  if(n==1) return true;
  if(n%p) continue;
  n/=p;
  if(n%p && p!=(unsigned)omit) return false;
  while(n%p==0) n/=p;
 }
 U r=root(n);
 if(r*r==n) return true;
 U t=std::cbrt((double)n);
 while(cube(t)>n) --t;
 while(cube(t+1)<=n) ++t;
 return cube(t)==n;
}
void run(int q,int j,int H){
 U v=1, upper=(U(1)<<H)-1;
 for(int t=0;t<j;t++) v*=q;
 int omit=(j==0?q:0);
 unsigned ub=1;
 while(cube(ub+1)<=upper) ++ub;
 std::vector<char> sf(ub+1,1);
 for(U i=2;i*i<=ub;++i) for(U b=i*i;b<=ub;b+=i*i) sf[b]=0;
 U count=0,hits=0;
 // At the omitted prime put the parity into the multiplier.
 #pragma omp parallel for schedule(dynamic,1) reduction(+:count,hits)
 for(int b=1;b<=(int)ub;++b){
  if(!sf[b] || b%q==0) continue;
  for(int e=0;e<=(omit!=0);++e){
   U c=cube(b)*(e?q:1);
   U lo=root(v/c)+1,hi=root(upper/c);
   for(U r=lo;r<=hi;++r){
    if(j && r%q==0) continue;
    U u=c*r*r;
    if(q!=2 && (u&1)) continue;
    ++count;
    if(powerful(u-v,omit) && powerful(u+v,omit)) ++hits;
   }
  }
 }
 std::cout<<q<<" "<<j<<" "<<H<<" "<<count<<" "<<hits<<std::endl;
 assert(hits==0);
}
int main(){
 for(int p=2;p<=8192;p++){
  bool prime=true;
  for(int f=2;f*f<=p;++f) if(p%f==0){prime=false;break;}
  if(prime) primes.push_back(p);
 }
 for(int j=0;j<=13;j++) run(2,j,j?47:40);
 int H[]={45,54,52,51,49,48,46,46,47,49,50,52,54};
 for(int j=0;j<=12;j++) run(3,j,H[j]);
 run(5,1,60);
}
