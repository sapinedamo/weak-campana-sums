// A finite character sieve for the small nontrivial squarefree parts.
#include <bits/stdc++.h>
using namespace std;
using U=uint64_t;using I=__int128;
int N;
constexpr int K=15;
struct alignas(64) Mask { U bits[8]; };
struct Table {
 int p; vector<Mask> w;
 Table(int p,int f):p(p),w(p*p){
   int allowed[128]={};
   for(int i=0;i<p;i++)allowed[f*i*i%p]=1;
   for(int d=0;d<p;d++)for(int a=0;a<p;a++){
     Mask &r=w[d*p+a];for(int j=0;j<512;j++){
       int x=(a+j)%p,y=d-x,t=x*y,z=d*d,v=(z*z-5*t*(z-t))%p;
       if((x||d)&&allowed[(v+p)%p])r.bits[j/64]|=U(1)<<(j%64);
     }
   }
 }
};
int mul(int a,int b,int p){return int(1LL*a*b%p);}
int inv(int a,int p){for(int b=1;b<p;b++)if(a*b%p==1)return b;abort();}
struct Entry{int d,r,F;};
void run(int q,vector<int> &D){
 int Q=q*q*q;
 vector<int> coeff;
 if(q==1)coeff.push_back(0);
 else for(int x=0;x<Q;x++){
   int z=mul(x,Q+1-x,Q);
   if((1-5LL*mul(z,1+Q-z,Q))%Q==0)coeff.push_back(x);
 }
 assert(coeff.size()==(q==1?1:4));
 vector<Table> tab[2];
 for(int p:{7,13,17,19,23,29,37,43,47,53,59,67,73,79,83}){
   tab[0].emplace_back(p,q);
   tab[1].emplace_back(p,5*q);
 }
 U total=0,survive=0,sq=0;
 #pragma omp parallel for reduction(+:total,survive,sq) schedule(dynamic,4)
 for(int h=0;h<(int)D.size();h++)for(int t:coeff){
   int d=D[h],F=d%5?1:5;
   if(q>1&&d%q==0)continue;
   int lo=d/2+1,first=lo+(mul(t,d,Q)+Q-lo%Q)%Q;
   if(first>=N)continue;
   int len=(N-1-first)/Q+1;
   total+=len;
   Mask const* db[K];int offset[K],step[K],p[K];
   for(int k=0;k<K;k++){
     Table &T=tab[F==5][k];int m=p[k]=T.p;
     int u=inv(Q%m,m);db[k]=&T.w[mul(d,u,m)*m];offset[k]=mul(first,u,m);step[k]=512%m;
   }
   for(int i=0;i<len;i+=512){
     Mask z=db[0][offset[0]];
     for(int k=1;k<K;k++){
       Mask const&r=db[k][offset[k]];
       for(int j=0;j<8;j++)z.bits[j]&=r.bits[j];
     }
     for(int k=0;k<K;k++){offset[k]+=step[k];if(offset[k]>=p[k])offset[k]-=p[k];}
     for(int j=0;j<8;j++)for(U r=z.bits[j];r;r&=r-1){
       int t=i+j*64+__builtin_ctzll(r);if(t>=len)continue;
       int x=first+t*Q;if(x==d)continue;
       survive++;
       I z=I(d)*d,v=I(x)*(d-x),D4=z*z-5*v*(z-v);
       assert(D4>0&&D4%(Q*F)==0);
       I a=D4/(Q*F);
       U root=sqrtl((long double)a);
       while(I(root)*root>a)root--;
       while(I(root+1)*(root+1)<=a)root++;
       if(I(root)*root==a&&gcd(x,d)==1){
         #pragma omp critical
         cout<<"solution "<<q<<" "<<d<<" "<<x<<endl;
         sq++;
       }
     }
   }
 }
 cout<<"q "<<q<<" progression_positions "<<total<<" retained "<<survive<<" primitive_squares "<<sq<<endl;
 assert(sq==0);
}
int main(int argc,char**argv){
 int B=argc>1?stoi(argv[1]):29;assert(B>=7&&B<=29);N=1<<B;
 vector<int> d;
 for(int f:{1,5})for(int b=1;1LL*f*b*b*b<2*N-1;b++)
   for(int a=1;1LL*f*b*b*b*a*a<2*N-1;a++)d.push_back(f*b*b*b*a*a);
 sort(d.begin(),d.end());d.erase(unique(d.begin(),d.end()),d.end());
 cout<<"B "<<B<<" d "<<d.size()<<endl;
 for(int q:{11,31,41,61,71,101,131,151,181,191})run(q,d);
}
