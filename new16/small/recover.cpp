// Independent parametrization to recover every nonprimitive powerful pair.
// Compile with g++ -O3 -march=native -std=c++17 recover.cpp -lgmp -o recover
#define main three_pass
#include "three.cpp"
#undef main
struct Data{
  Item z;
  vector<int> big;
};
vector<int> pf;
vector<Data> xs[5];
vector<pair<int,int>> factors;
void extend(U x,int i,int m,int score){
 if(i==(int)factors.size()){
    if(6*x<=minA)return;
    int s1=qlog*frac(x)+score;
    unsigned mask=0;
    vector<int>b;
    for(auto t:factors){
        int p=t.first;
        if(p>131)b.push_back(p);
        else mask|=(1u<<(lower_bound(primes.begin(),primes.end(),p)-primes.begin()));
    }
    if(b.empty())return;
    if(s1+qlog*frac(x>=minA?x/6:minA)+prices[mask&4095][3-m]>=cap)return;
    xs[m].push_back({{x,s1,mask,0},b});
    return;
 }
 auto [p,k]=factors[i];
 for(int j=0;j<5 && x<maxA;++j,x*=p){
    int e=k*5+j;
    if(m+(e>5)>3)break;
    extend(x,i+1,m+(e>5),score+rate(p,e)*e*frac(p));
 }
}
int main(){
 H=90;minA=U(1)<<H;UH=103;maxA=U(1)<<UH;K=3;
 pf.resize(1<<21);
 for(int p=2;p<(1<<21);p++)if(!pf[p]){
    primes.push_back(p);
    if(p>2&&p<=127)trial.emplace_back(p);
    for(int j=p;j<(1<<21);j+=p)pf[j]=p;
 }
 assert(primes[31]==131);
 for(U a=1;a*a*a*a*a<lim;a+=2){
     bool ok=true;
     for(const auto& t:trial)if(a%t.p==0)ok=false;
     if(!ok)continue;
     sv[key(a).first].push_back(a);
     su[key(a*a).second].push_back(a);
 }
 for(int mask=0;mask<4096;mask++){
   vector<int> q;
   for(int i=1;i<17;i++)if(!(mask>>i&1)){
      int p=primes[i];
      q.push_back((p==3?3587*7:2242*6)*frac(p));
   }
   sort(q.begin(),q.end());
   for(int m=1;m<=4;m++)prices[mask][m]=prices[mask][m-1]+q[m-1];
 }
 for(int t=137;t<(1<<21);t+=2){
    if(pf[t]<=131)continue;
    int x=t;factors.clear();
    while(x>1){
       int p=pf[x],j=0;
       while(x%p==0){x/=p;j++;}
       factors.push_back({p,j});
    }
    U y=t;extend(y*y*y*y*y,0,0,0);
 }
 bool bad[25][25]={};
 for(int j=1;j<25;j++)if(j%5)for(int k:{6,11,12,16,21,23,24})bad[j*k%25][j]=1;
 for(int n=0;n<=3;n++){
   int hits=0;
   unsigned long long tests=0;
   vector<vector<Item>> groups(1<<21);
   for(auto&c:xs[3-n])for(int p:c.big)groups[p].push_back(c.z);
   for(int p:primes)sort(groups[p].begin(),groups[p].end(),[](auto&a,auto&b){return a.score<b.score;});
   for(auto &entry:xs[n]){
     auto &a=entry.z;if(a.x<minA)continue;
     for(int p:entry.big){
       for(auto&c:groups[p]){
          int s0=a.score+c.score;
          if(s0>=cap)break;
          if(a.mask&c.mask||a.x<=c.x||6*c.x<=a.x)continue;
          U J=a.x-c.x;
          if(J%4)continue;
          U h=a.x<(U(1)<<94)?(U(1)<<90):a.x<(U(1)<<99)?(U(1)<<94):(U(1)<<99);
          if(c.score+qlog*frac(c.x>=h?c.x/6:h)+prices[c.mask&4095][n]>=cap)continue;
          if(s0>=2706964*64&&a.x<=5*c.x)continue;
          if(s0>=2696922*64&&2*a.x<=9*c.x)continue;
          if(s0>=2685891*64&&a.x<=4*c.x)continue;
          if(s0>=2659859*64&&a.x<=3*c.x)continue;
          if(s0>=2625424*64&&a.x<=2*c.x)continue;
          if(s0>=2602656*64&&2*a.x<=3*c.x)continue;
          if(J%3==0&&J%9!=0)continue;
          if(J%125==0 || bad[a.x%25][c.x%25])continue;
          tests++;
          if(original(J)){
             U g=gcd128(a.x,c.x);assert(g>1);
             if(g%p==0){
                bool first=true;
                for(int q:entry.big)if(q<p&&g%q==0)first=false;
                if(!first)continue;
                cout<<"pair "<<n<<" "<<dec(a.x)<<" "<<dec(c.x)<<" "<<dec(J)<<" "<<dec(g)<<" "<<p<<endl;
                ++hits;
             }
          }
       }
     }
   }
   cout<<"replay "<<n<<" "<<xs[n].size()<<" "<<tests<<" "<<hits<<endl;
 }
}
