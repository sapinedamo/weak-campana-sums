// g++ -I /path/to/repository/new16/six -O3 -std=c++17 -fopenmp m15.cpp -lgmp -o m15
// Run with OMP_NUM_THREADS=2 ./m15
// We reuse the published exact powerful-number oracle and run its controls.
// The entire band is searched with no factor-pattern assumptions on A or C.
#define CONTROL
#define main prepare_tables_and_test
#include "run.cpp"
#undef main
using ll=long long;
constexpr U upper15=U(1)<<86;
struct Entry15{U value;bool selected;};
void enumerate15(int e, U x, int i, bool selected, vector<Entry15>& out){
  if(e==6||x>=U(1)<<83)out.push_back({x,selected});
  for(int j=i;j<(int)primes.size();++j){
    U p=primes[j],m=x;
    int k=0;
    for(;k<e&&m<upper15;k++)m*=p;
    if(m>=upper15)break;
    for(;m<upper15;m*=p,k++)
      enumerate15(e,m,j+1,selected&&p!=3&&k%4==0,out);
  }
}
int main(){
  if(prepare_tables_and_test())return 1;
  assert(primes.back()>(1<<18));
  vector<Entry15>A,C;
  enumerate15(4,U(1)<<15,1,true,A);
  enumerate15(6,1,1,false,C);
  for(auto *l:{&A,&C}){
    sort(l->begin(),l->end(),[](auto a,auto b){return a.value<b.value;});
    for(size_t i=1;i<l->size();++i)assert((*l)[i-1].value<(*l)[i].value);
  }
  cout<<"A "<<A.size()<<" C "<<C.size()<<endl;
  ll na=0,npairs=0,spairs=0,good=0,sgood=0,hits=0;
  #pragma omp parallel for schedule(dynamic,256) reduction(+:na,npairs,spairs,good,sgood,hits)
  for(size_t i=0;i<A.size();i++){
    auto [x,s]=A[i];
    int h=x>=U(1)<<85?85:x>=U(1)<<84?84:83;
    int pct=90+2*(h-83);
    auto b=upper_bound(C.begin(),C.end(),x*pct/100,[](U l,Entry15 r){return l<r.value;});
    na+=s;
    for(;b<C.end()&&b->value<x;++b){
      U y=b->value;
      ++npairs;spairs+=s;
      if(powerful(4*(x-y))){
        assert(original(x-y));
        ++good;sgood+=s;
        hits+=(gcd128(x,y)==1);
      }
    }
  }
  cout<<"pure roots with 3 absent "<<na<<" tests "<<spairs<<" powerful "<<sgood<<endl;
  cout<<"all fourth-full m=15 tests "<<npairs<<" powerful "<<good<<" primitive "<<hits<<endl;
  assert(na==29788&&spairs==30447086&&sgood==3&&!hits);
}
