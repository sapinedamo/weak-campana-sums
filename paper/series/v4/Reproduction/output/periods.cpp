// Verify the entire periodic part of the square sieve, including the 64-word padding.
// Build and run as in README.md. This code is independent of table::ok() through 83.
#define main entrypoint_for_scan
#include "scan.cpp"
#undef main
using namespace std;
static U n_mask=0, n_scalar=0, n_shift=0, n_pad=0;
template<int p,bool bit>
void verify(){
  auto &tb=f<p>;
  bool is_square[p]{};
  int y=Y%p;
  int value[p];
  for(int k=0;k<p;k++){
    is_square[k*k%p]=true;
    int v=y;
    for(int n=0;n<5;n++)v=(v*k)%p;
    value[k]=v;
  }
  for(int k=0;k<p;k++)assert(tb.square[k]==is_square[k]);
  // A shared divisor is identical to both summands vanishing modulo p.
  bool accept[p][p];
  for(int a=0;a<p;a++)for(int k=0;k<p;k++)
    accept[a][k]=is_square[(a+value[k])%p] && (a!=0 || value[k]!=0);
  if constexpr(bit){
    for(int r=0;r<step;r++){
      assert(0<=tb.shift[r]&&tb.shift[r]<p);
      assert((step*64*tb.shift[r]-r)%p==0);
      ++n_shift;
    }
    for(int a=0;a<p;a++){
      for(int j=0;j<p;j++){
        auto word=tb.bits[a][j];
        for(int k=0;k<64;k++){
          assert(bool((word>>k)&1)==accept[a][(step*(64*j+k))%p]);
          ++n_mask;
        }
      }
      for(int j=p;j<p+block;j++){
        assert(tb.bits[a][j]==tb.bits[a][j%p]);
        ++n_pad;
      }
    }
  }else{
    for(int a=0;a<p;a++)for(int k=0;k<p;k++){
      assert(tb.ok(a,1,k)==accept[a][k]);
      assert(tb.ok(a,1,k-p)==accept[a][k]);
      n_scalar+=2;
    }
  }
}
template<bool bit,int...P> void verify_all(integer_sequence<int,P...>){(verify<P,bit>(),...);}
int main(int argc,char **argv){
  assert(argc==2);
  int mode=stoi(argv[1]);
  assert(mode==3 || mode==5);
  set<pair<U,int>> used;
  window z;
  while(cin>>z.side>>z.x>>z.y>>z.i>>z.u0>>z.u1>>z.v0>>z.v1){
    int b=(z.side=='A'?8:4);
    if(mode==5){
      used.emplace(z.y,b*5*(z.y%3?3:1));
      if(z.y%3)used.emplace(z.y,b*5*27);
    }else used.emplace(z.y,b*27*(z.y%5?5:1));
  }
  assert(cin.eof()&&used.size());
  for(auto [factor,stride]:used){
    Y=factor;step=stride;
    init_tables(M{});init_tables(N{});
    verify_all<true>(M{});verify_all<false>(N{});
  }
  cout<<mode<<" "<<used.size()<<" coefficient/stride pairs "<<n_mask<<" bits "<<n_pad
      <<" padding words "<<n_shift<<" shifts "<<n_scalar<<" scalar calls"<<endl;
}
