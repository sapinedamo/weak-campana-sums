// Independent progression sieve, with integer roots checked by GMP.
#include <gmpxx.h>
#include <vector>
#include <cassert>
#include <iostream>
#ifdef NDEBUG
#error Use assertions
#endif
using namespace std;
int main(){
 constexpr long N=1<<21;
 vector<mpz_class> w(N);
 for(long i=2;i<N;i++){
  mpz_ui_pow_ui(w[i].get_mpz_t(),i,4);w[i]+=1;w[i]>>=(i&1);
 }
 int n[2]={},count[2]={},ex[2]={};
 for(long p=17;p<=132000;p+=8){
  bool prime=true;for(long z=3;z*z<=p;z+=2)if(p%z==0){prime=false;break;}
  if(!prime)continue;
  int roots=0;
  for(long r=1;r<p;r++){
    long t=r*r%p;
    if((t*t+1)%p)continue;
    ++roots;
    for(long j=r;j<N;j+=p){
      if(!w[j])continue;
      assert(w[j]%p==0);
      w[j]/=p;
      if(w[j]%p!=0)w[j]=0;
      else do{w[j]/=p;}while(w[j]%p==0);
    }
  }
  assert(roots==4);
 }
 for(long i=2;i<N;i++){
   int s=i%2;
   n[s]++;if(!w[i])continue;
   count[s]++;mpz_class a;
   if(mpz_root(a.get_mpz_t(),w[i].get_mpz_t(),2)||mpz_root(a.get_mpz_t(),w[i].get_mpz_t(),3))ex[s]++;
 }
 for(int s=0;s<2;s++)cout<<"parity "<<s<<" tested "<<n[s]<<" remaining "<<count[s]<<" hits "<<ex[s]<<endl;
}
