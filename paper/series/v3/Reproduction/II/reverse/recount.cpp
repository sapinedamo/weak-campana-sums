// Independent fourth-full count and exact SHA-256 replay of both GPU input arrays.
// Linux x86-64, g++ -O3 -std=c++17 recount.cpp -lcrypto -o recount
#include <bits/stdc++.h>
#include <openssl/sha.h>
using namespace std;
using U=uint64_t;
using Z=unsigned __int128;
#ifdef NDEBUG
#error Assertions required.
#endif
static const int B=1<<20;
static bool comp[B];
static vector<int> primes;
static Z limit;
static vector<Z> coeffs;
void cores(int j,Z x){
  coeffs.push_back(x);
  // Generate by decreasing largest prime, opposite to the production order.
  for(int i=0;i<j;++i){
    Z p=primes[i], v=p*p*p*p*p;
    if(v>(limit-1)/x)break;
    Z y=x*v;
    for(int e=5;e<=7 && y<limit;++e,y*=p)cores(i,y);
  }
}
string digest(vector<Z> const &v){
 vector<U> w(2*v.size());
 for(size_t i=0;i<v.size();i++){w[i]=U(v[i]);w[i+v.size()]=U(v[i]>>64);}
 unsigned char hash[32];
 SHA256((const unsigned char*)w.data(),8*w.size(),hash);
 stringstream s;
 for(auto c:hash)s<<hex<<setfill('0')<<setw(2)<<int(c);
 return s.str();
}
vector<Z> read(const string& name){
 ifstream f(name);
 string s;vector<Z> a;
 while(f>>s){Z x=0;for(char c:s)x=x*10+c-'0'; a.push_back(x);}
 assert(is_sorted(a.begin(),a.end())&&adjacent_find(a.begin(),a.end())==a.end());
 return a;
}
int main(int argc,char**argv){
 U one=1;assert(*reinterpret_cast<unsigned char*>(&one)==1);
 vector<Z> cc=read("list.txt"),ff=read("forced.txt");
 assert(cc.size()==157675 && ff.size()==2205);
 for(int p=2;p<B;++p)if(!comp[p]){
   if(p!=2)primes.push_back(p);
   for(int j=2*p;j<B;j+=p)comp[j]=true;
 }
 for(int H=(argc<2?87:atoi(argv[1]));H<=(argc<3?96:atoi(argv[2]));++H){
   limit=Z(1)<<(H+1); coeffs.clear();cores(primes.size(),1);sort(coeffs.begin(),coeffs.end());
   for(int r:{1,3}){
     vector<Z> a,c; U remaining=0,sq=0;
     for(auto v:cc)if(v>=limit/2 && v<limit && v%4==r){
       c.push_back(v);
       if(!binary_search(ff.begin(),ff.end(),v)){
        ++remaining;
        U y=sqrt((double)v);
        while(Z(y)*y>v)--y;
        while(Z(y+1)*(y+1)<=v)++y;
        sq+=Z(y)*y==v;
       }
     }
     for(Z b:coeffs)if(b%4==r)
       for(Z j=1;;j+=2){
          Z z=b*j*j*j*j;
          if(z>=limit)break;
          a.push_back(z);
       }
     auto ha=digest(a);
     sort(a.begin(),a.end());assert(adjacent_find(a.begin(),a.end())==a.end());
     U live=0;for(auto v:c)live+=lower_bound(a.begin(),a.end(),v)-a.begin();
     cout<<H<<" "<<r<<" "<<c.size()<<" "<<a.size()<<" "<<a.size()*c.size()<<" "<<live<<" "<<remaining<<" "<<sq<<" "<<ha<<" "<<digest(c)<<endl;
   }
 }
}
