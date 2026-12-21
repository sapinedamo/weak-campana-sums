// g++ -O3 -std=c++17 recount.cpp -lgmp -lcrypto -o recount && ./recount
#include <bits/stdc++.h>
#include <openssl/evp.h>
#include <gmp.h>
using namespace std;
using U=uint64_t; using W=unsigned __int128;
const int M=2100000;
int sp[M+1],lg[M+1],cost[M+1][3];
struct Entry{U q,m;int lo,hi,mid;};
struct SHA {
 EVP_MD_CTX* x=EVP_MD_CTX_new();
 SHA(){assert(EVP_DigestInit_ex(x,EVP_sha256(),nullptr));}
 template<typename V> void add(V*a,int n){assert(EVP_DigestUpdate(x,a,n*sizeof(V)));}
 void finish(){unsigned char z[32];unsigned n;assert(EVP_DigestFinal_ex(x,z,&n));for(auto y:z)printf("%02x",y);EVP_MD_CTX_free(x);}
};
W fourth(U x){W a=(W)x*x;return a*a;}
W sixth(U x){return fourth(x)*x*x;}
int root4(W t){
  U v=sqrtl(sqrtl((long double)t));
  while(fourth(v)>t)--v;
  while(fourth(v+1)<=t)++v;
  return v;
}
void run(int H,int K,int budget,int t){
 vector<unsigned> Y;
 for(int y=290000;y<351000;y++){
    if(y%2==0||y%3==0)continue;
    int d=y;
    while(d>1){int p=sp[d];d/=p;if(d%p==0)break;}
    if(d!=1)continue;
    mpz_t n;mpz_init(n);mpz_ui_pow_ui(n,y,48);
    int b=mpz_sizeinbase(n,2)-1;mpz_clear(n);
    if(H<=b&&b<K)Y.push_back(y);
 }
 W s=sixth(Y.front()),z=sixth(Y.back());
 vector<int> thresholds;
 for(int i=1;i<=10000;i++){
   long long v=36509LL*H*128+1036509LL*(lg[i]-lg[10000]-1)-3795100LL*1024;
   thresholds.push_back((-v+102400000000LL)/1024-100000000);
 }
 auto limit=[&](int c){return 1+int(upper_bound(thresholds.begin(),thresholds.end(),c,greater<int>())-thresholds.begin());};
 vector<Entry> rows;U largest=0;
 for(int m=3;m<=M;m+=2){
    int d=m; int p[12],k=0;
    while(d>1){int a=sp[d];d/=a;if(d%a==0)break;p[k++]=a;}
    if(d!=1)continue;
    auto enumerate=[&](auto&& f,int i,U q,int c)->void{
        if(c>=budget)return;
        if(i<k){int a=p[i];for(int r=0;r<3;r++){q*=a;f(f,i+1,q,c+cost[a][r]);}return;}
        if(q%4!=1)return;
        int T=limit(c);
        if(T<=t||q>((W(T)<<111)-1)/10000/fourth(m))return;
        assert(T<10000);
        int hi=root4(z*T/10000/q),lo=root4(s*t/10000/q),mid=root4(z*limit(c+523000)/10000/q);
        assert(hi<(1<<28)&&fourth(hi)*q<s);
        rows.push_back({q,U(m),lo,hi,mid});
        largest=max(largest,q);
    };
    enumerate(enumerate,0,1,0);
 }
 sort(rows.begin(),rows.end(),[](auto a,auto b){return a.q<b.q;});
 SHA hash;hash.add(Y.data(),Y.size());
 U cnt=0,total=0,prior=0;
 vector<unsigned> X;X.reserve(50000000);vector<U> Q;Q.reserve(2000000);
 for(auto [q,m,lo,hi,mid]:rows){
    assert(q>prior); prior=q;
    for(U r=1;r<18;r+=2){
      U x=m*r,k=18*m;
      if(q%3==1 && x%3 && (q%9)*(fourth(x%9)%9)%9!=1)continue;
      if(x<U(lo))x+=((lo-x+k-1)/k)*k;
      U top=q%3&&x%3==0?mid:hi;
      if(x>top)continue;
      cnt++;
      for(;x<=top;x+=k){
          Q.push_back(q);X.push_back(x);total++;
          if(Q.size()>1000000){hash.add(Q.data(),Q.size());Q.clear();}
      }
    }
 }
 hash.add(Q.data(),Q.size());hash.add(X.data(),X.size());
 cout<<H<<" "<<K<<" "<<Y.size()<<" "<<Y.front()<<" "<<Y.back()<<" "<<rows.size()<<" "<<cnt<<" "<<total<<" "<<total*Y.size()<<" "<<largest<<" ";
 hash.finish();cout<<endl;
}
int main(){
 mpz_t n;mpz_init(n);
 for(int i=2;i<=M;i++){
    if(!sp[i])for(int j=i;j<=M;j+=i)if(!sp[j])sp[j]=i;
    if(sp[i]==i||i<=10000){
      mpz_ui_pow_ui(n,i,1024);lg[i]=mpz_sizeinbase(n,2)-1;
      int v[]={63130,91090,107140},w[]={1400000,2521000,2378000};
      for(int k=0;k<3;k++)cost[i][k]=i==3?w[k]:(5LL+k)*lg[i]*((5+k)%i?v[k]:156560)/1024;
    }
 }
 mpz_clear(n);
 run(880,884,5663000,195);run(879,880,6266000,131);run(878,879,7007000,80);
 run(877,878,7972000,42);run(876,877,9372000,16);
}

