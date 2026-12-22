// CPU count independent of the bit mask program. g++ -O3 -std=c++17 independent.cpp -o count
#include <bits/stdc++.h>
using namespace std;
using U=uint64_t;
struct Job{char s; U X,Y; int id,u,v,l,h;};
int f(int x){int v=x%25;return (v*v*v*v*v)%25;}
int main(){
#ifdef NDEBUG
#error assertions required
#endif
 vector<Job> jobs; Job a;int M=0;
 while(cin>>a.s>>a.X>>a.Y>>a.id>>a.u>>a.v>>a.l>>a.h){
   M=max(M,a.v);jobs.push_back(a);
 }
 assert(cin.eof()&&M>0&&M<(1<<30));
 // Build the Mobius squarefree predicate without using the search code.
 vector<bool> reject(M);
 for(int n=2;n*n<M;++n)if(!reject[n])for(int t=n*n;t<M;t+=n*n)reject[t]=true;
 for(int t=5;t<M;t+=5)reject[t]=true;
 size_t j=0;
 while(j<jobs.size()){
  size_t k=j;auto [s,X,Y,id,u,v,l,h]=jobs[j];
  assert(X*Y/X==Y&&X%2&&Y%2);
  int d=s=='A'?4:8,t=s=='A'?2:int(X%8);
  int b=s=='A'?8:4,r=s=='A'?int(Y%8):2;
  int q=b*(Y%5?5:1)*(Y%3?3:1);
  vector<int> rows[15];
  for(int i=0;i<15;i++)if(i%5){
    int A=X%25*f(i)%25;
    for(int z=r;z<q;z+=b){
      if((X%3*i+Y%3*z)%3!=1)continue;
      if(Y%5 && z%5==0)continue;
      int B=Y%25*f(z)%25;
      bool square=false,omit=false;
      for(int h=1;h<25;++h)if(h%5 && ((A+B+625-h*h)%25==0))square=true;
      for(int h:{1,2,13})if(A==(B*h)%25)omit=true;
      if(square&&(!omit||X%5==0||Y%5==0))rows[i].push_back(z);
    }
  }
  U R=0,P=0;
  while(k<jobs.size() && jobs[k].s==s && jobs[k].X==X && jobs[k].Y==Y){
   auto w=jobs[k++];
   U cnt[15]{};
   int i=w.u+(t-w.u%d+d)%d;
   U m=X*Y;
   for(;i<w.v;i+=d)if(!reject[i]&&!rows[i%15].empty()&&gcd(U(i),m)==1)++cnt[i%15];
   for(int z=0;z<15;z++)if(cnt[z])for(int b0:rows[z]){
    R+=cnt[z];
    for(int res:{b0,(q-b0)%q}){
      int first=w.l+(res+q-w.l%q)%q;
      if(first<=w.h)P+=cnt[z]*(1+(w.h-first)/q);
    }
   }
  }
  cout<<s<<" "<<X<<" "<<Y<<" "<<(k-j)<<" "<<R<<" "<<P<<"\n";
  j=k;
 }
}
