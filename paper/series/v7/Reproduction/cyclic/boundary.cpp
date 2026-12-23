// Independent exhaustive verifier for the exceptional 6-full box.
// GNU C++17, 64-bit Linux, OpenMP. All arithmetic decisions are integral.
#include <bits/stdc++.h>
using namespace std;
using U=unsigned __int128;
using W=unsigned long long;
U cutoff;
int cutoff_bits,rule;
vector<int> primes;
vector<U> a,c;
vector<W> support,csupport;
U gcd128(U x,U y){while(y){U z=x%y;x=y;y=z;}return x;}
void generate(U x,int from){
 a.push_back(x);
 for(int j=from;j<(int)primes.size();++j){
  int p=primes[j],k=rule==0?min(p,6):rule;
  U z=1;
  for(int i=0;i<k&&z<cutoff;i++)z*=p;
  if(z>=cutoff)break;
  if(z>(cutoff-1)/x)break;
  for(U y=z*x;y<cutoff;y*=p,++k)if(rule||k>=6||k%p==0)generate(y,j+1);
 }
}
struct Div {
 U inv,lim;
 Div(int p):inv(1),lim(~U(0)/p){
  for(int i=0;i<7;i++)inv*=2-inv*p;
  assert(inv*p==1);
 }
};
vector<Div> divs;
constexpr int M=64*9*5*7*13;
char powers[M];
bool power(U x){
 if(!powers[x%M])return false;
 // Integer bisection suffices above the modular filter.
 for(int e:{2,3}){
  W l=0,h=W(1)<<((cutoff_bits+e)/e);
  while(l+1<h){W t=(l+h)/2;U z=U(t)*t;if(e==3)z*=t;
   if(z==x)return true;
   if(z>x)h=t;else l=t;
  }
 }
 return false;
}
bool test(U x,int last){
 assert(x&&x<2*cutoff);
 if(!(x&1)){if(x&2)return false;do{x>>=1;}while(!(x&1));}
 for(int i=1;i<=last;i++){
  const auto &d=divs[i]; U z=x*d.inv;
  if(z>d.lim)continue;
  z*=d.inv;if(z>d.lim)return false;
  do{x=z;z*=d.inv;}while(z<=d.lim);
 }
 return power(x);
}
constexpr int B=512;
const int mods[]={241,409,601,769,1009,1129,1201,643,997,1597,2287};
struct Filter {
 int m;vector<unsigned short> r,t;
 vector<char> ok;
 vector<array<W,B/64>> bits;
 Filter(int m,int e):m(m),ok(m),bits(m){
  for(U x:a)r.push_back(x%m);
  for(U x:c)t.push_back(x%m);
  for(int i=0;i<m;i++)ok[(e==2?1LL*i*i:1LL*i*i*i)%m]=1;
  for(int f:{m-1,2,3,5})assert(ok[f]);
 }
 void fill_block(int start,int stop){
  for(int c=0;c<m;c++){
   auto &row=bits[c];row.fill(0);
   for(int j=start;j<stop;j++)if(ok[(c+m-t[j])%m])row[(j-start)/64]|=W(1)<<(j%64);
  }
 }
};
using Record=tuple<U,U,int>;
set<Record> found;
void save(U x,U y,int sign){
 #pragma omp critical
 found.emplace(x,y,sign);
}
int main(int argc,char** argv){
 assert(argc==4);
 int left=stoi(argv[1]),right=stoi(argv[2]);cutoff_bits=stoi(argv[3]);
 assert(0<=left&&left<=right&&right<=10&&left<=6&&cutoff_bits>=56&&cutoff_bits<=88);
 bool symmetric=left==right;
 cutoff=U(1)<<cutoff_bits;
 int last=0;
 for(int p=2;U(p)*p*p*p*p<2*cutoff || (left==4 && U(p)*p*p*p<cutoff);p++){
  bool prime=true;
  for(auto q:primes){if(q*q>p)break;if(p%q==0){prime=false;break;}}
  if(prime){primes.push_back(p);if(U(p)*p*p*p*p<2*cutoff)last=primes.size();}
 }
 divs.emplace_back(1);
 for(auto p:primes)if(p>2)divs.emplace_back(p);
 for(W i=0;i<M;i++)powers[i*i%M]=powers[i*i*i%M]=1;
 rule=right;generate(1,0);sort(a.begin(),a.end());c.swap(a);
 rule=left;generate(1,0);sort(a.begin(),a.end());
 assert(adjacent_find(a.begin(),a.end())==a.end());
 for(U x:a){W mask=0;for(int i=0;i<64;i++)if(x%primes[i]==0)mask|=W(1)<<i;support.push_back(mask);}
 for(U x:c){W mask=0;for(int i=0;i<64;i++)if(x%primes[i]==0)mask|=W(1)<<i;csupport.push_back(mask);}
 int n=a.size(),nc=c.size();
 cout<<"rules "<<left<<" "<<right<<" bits "<<cutoff_bits<<" inputs "<<n<<" "<<nc<<" primes_from_7 "<<last-3<<endl;
 W trial=0,hits=0;
 #pragma omp parallel reduction(+:trial,hits)
 {
  vector<Filter> f;for(int i=0;i<11;i++)f.emplace_back(mods[i],i<7?2:3);
  #pragma omp for schedule(dynamic)
  for(int start=0;start<nc;start+=B){
   int stop=min(nc,start+B);
   for(auto& s:f)s.fill_block(start,stop);
   for(int i=(symmetric?start+1:0);i<n;i++)for(int sign:{1,-1}){
    array<W,B/64> sq,cu;sq.fill(~W(0));cu.fill(~W(0));
    for(int h=0;h<11;h++){
     auto &s=f[h];int k=s.r[i];if(sign<0&&k)k=s.m-k;
     auto &dst=h<7?sq:cu;
     for(int t=0;t<B/64;t++)dst[t]&=s.bits[k][t];
    }
    for(int t=0;t<B/64;t++){
     W z=sq[t]|cu[t];while(z){
      int j=start+t*64+__builtin_ctzll(z);z&=z-1;
      if((symmetric?j>=i:a[i]==c[j])||(support[i]&csupport[j]))continue;
      ++trial;U x=sign>0?max(a[i],c[j])-min(a[i],c[j]):a[i]+c[j];
      if(test(x,2)&&gcd128(a[i],c[j])==1){++hits;save(a[i],c[j],-sign);}
     }
    }
   }
  }
 }
 cout<<"first_tested "<<trial<<" hits "<<hits<<endl;
 hits=0;
 W matches=0,passes=0;
 #pragma omp parallel reduction(+:matches,passes,hits)
 {
  vector<int> head(1<<18),prior(nc);vector<W> res(nc);
  #pragma omp for schedule(dynamic)
  for(int k=3;k<last;++k){
   fill(head.begin(),head.end(),-1);
   W m=W(primes[k])*primes[k],inv=1;
   for(int s=0;s<6;s++)inv*=2-m*inv;
   assert(m*inv==1);
   // Inverse scaling by 2^64 preserves the two signed equalities.
   auto rem=[&](U x)->W{
      W u=-W(x)*inv;
      W r=(x+U(u)*m)>>64;
      return r>=m?(r-m>=m?r%m:r-m):r;
   };
   for(int j=0;j<nc;j++){
    W r=res[j]=rem(c[j]);if(!r)continue;
    int key=min(r,m-r)&((1<<18)-1);prior[j]=head[key];head[key]=j;
   }
   for(int i=0;i<n;++i){
    W r=symmetric?res[i]:rem(a[i]);if(!r)continue;
    int key=min(r,m-r)&((1<<18)-1);
    for(int j=head[key];j>=0;j=prior[j]){
     if(symmetric?j>=i:a[i]==c[j])continue;
     if(r!=res[j]&&r+res[j]!=m)continue;
     ++matches;if(support[i]&csupport[j])continue;
     ++passes;
     U x=r==res[j]?max(a[i],c[j])-min(a[i],c[j]):a[i]+c[j];
     assert(x%m==0);
     if(test(x,k)&&gcd128(a[i],c[j])==1){++hits;save(a[i],c[j],r==res[j]?-1:1);}
    }
   }
  }
 }
 cout<<"second_matches "<<matches<<" second_tested "<<passes<<" hits "<<hits<<endl;
 cout<<"distinct "<<found.size()<<endl;
 for(auto [x,y,s]:found){
  assert(x<(U(1)<<64)&&y<(U(1)<<64));
  cout<<W(x)<<" "<<s<<" "<<W(y)<<"\n";
 }
}
