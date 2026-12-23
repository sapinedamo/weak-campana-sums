// Signed upper-branch check. Compile on 64-bit Linux with assertions.
// g++ -O3 -march=native -mprefer-vector-width=512 -std=c++17 -fopenmp scan.cpp -o scan -lgmpxx -lgmp
#include <bits/stdc++.h>
#include <gmpxx.h>
#include <omp.h>
#ifdef NDEBUG
#error Keep assertions enabled
#endif
using namespace std;
using U=uint64_t;
constexpr int block=64;
static int step;
static U Y;
inline int mod(int n,int p){return (n%p+p)%p;}
inline int divfloor(int a,int b){return a/b-int(a%b<0);}
inline int fifth(int r,int p){int t=r*r%p;return t*t%p*r%p;}
template<int p> struct table {
 alignas(64) U bits[p][p+block]{};
 bool square[p]{};
 int shift[1080]{},yp;
 void init(){
    memset(bits,0,sizeof(bits));
    for(int i=0;i<p;i++)square[i*i%p]=true;
    yp=Y%p;
    for(int i=0;i<step;i++){
      int t=0;while((step*64*t-i)%p!=0)++t;assert(t<p);shift[i]=t;
    }
    for(int a=0;a<p;a++){
      for(int j=0;j<64*p;j++){
        int v=step*j%p;
        if(square[(a+yp*fifth(v,p))%p]&&(a||(yp&&v)))bits[a][j/64]|=U(1)<<(j%64);
      }
      for(int j=p;j<p+block;j++)bits[a][j]=bits[a][j-p];
    }
 }
 const U* row(U X,int u,int r)const{
    int a=X%p*fifth(u%p,p)%p;
    return bits[a]+shift[r];
 }
 bool ok(U X,int u,int v) const{
    int a=X%p*fifth(u%p,p)%p;
    int b=mod(v,p);
    return (a||(yp&&b))&&square[(a+yp*fifth(b,p))%p];
 }
};
template<int p> static table<p> f{};
struct Counters {U rows=0,positions=0,survivors=0,checks=0,squares=0;
 Counters& operator+=(const Counters& a){rows+=a.rows;positions+=a.positions;survivors+=a.survivors;checks+=a.checks;squares+=a.squares;return *this;}};
template<int...P,int...Q>
void scan(U X,int u,int r,int V0,int V,Counters& n,bool control,integer_sequence<int,P...> ps,integer_sequence<int,Q...>){
  alignas(64) U bits[block];
  ++n.rows;
  array<const U*,sizeof...(P)> mat{(f<P>.row(X,u,r)-f<P>.shift[r])...};
  array<int,sizeof...(P)> adjust{f<P>.shift[r]...};
  for(int sign:{-1,1}){
    int m=sign>0?V0:-V,M=sign>0?V:-V0;
    int lo=-divfloor(r-m,step),hi=divfloor(M-r,step)+1;
    n.positions+=hi-lo;
    for(int id=divfloor(lo,64);id*64<hi;id+=block){
      array<const U*,sizeof...(P)> start;
      int j=0; ((start[j]=mat[j]+mod(id+adjust[j],P),j++),...);
      U flag=0;
      #pragma omp simd reduction(|:flag)
      for(int i=0;i<block;i++){
        U part=~U(0);
        #pragma GCC unroll 24
        for(int k=0;k<sizeof...(P);k++)part&=start[k][i];
        bits[i]=part;flag|=part;
      }
      if(control)for(int z=0;z<block*64;z++){
        int v=step*(id*64+z)+r;
        assert(bool(bits[z/64]>>(z%64)&1)==(f<P>.ok(X,u,v)&&...));
      }
      if(!flag)continue;
      for(int i=0;i<block;i++){
        U b=bits[i];
        while(b){
          int k=(id+i)*64+__builtin_ctzll(b);b&=b-1;
          if(k<lo||k>=hi)continue;
          n.survivors++;
          int v=k*step+r;
          if(!(f<Q>.ok(X,u,v)&&...))continue;
          n.checks++;
          mpz_class powu,powv;
          mpz_ui_pow_ui(powu.get_mpz_t(),u,5);
          mpz_ui_pow_ui(powv.get_mpz_t(),std::abs(v),5);
          mpz_class J=mpz_class((unsigned long)X)*powu+mpz_class((unsigned long)Y)*(v<0?-powv:powv);
          assert(J>0);
          if(mpz_perfect_square_p(J.get_mpz_t())){
            #pragma omp critical
            cerr<<"square X="<<X<<" Y="<<Y<<" u="<<u<<" w="<<v<<endl;
            ++n.squares;
          }
        }
      }
    }
  }
}
template<int...P>void init_tables(integer_sequence<int,P...>){(f<P>.init(),...);}
struct window{char side;U x,y;int i,u0,u1,v0,v1;};
using M=integer_sequence<int,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83>;
using N=integer_sequence<int,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199,211,223,227,229,233,239,241,251>;
void rules(bool ea,U X,bool special,int *res){
 int dy=ea?8:4;
 int tm=special?27:(Y%3?3:1);
 step=5*dy*tm;
 for(int j=0;j<135;j++){
   res[j]=-1;
   if(j%3==0||j%5==0)continue;
   int a=X%27*fifth(j%27,27)%27;
   if(special&&Y%3==0)continue;
   if(Y%3==0&&a%3!=1)continue;
   for(int r=0;r<step;r++){
     if(r%dy!=(ea?Y%8:2)||(X%5*(j%5)+Y%5*(r%5))%5)continue;
     int c=(a+Y%27*fifth(r%27,27))%27;
     if(special?c==9:c%3==1){assert(res[j]==-1);res[j]=r;}
   }
   assert(res[j]!=-1);
 }
}
int main(){
 static_assert(sizeof(unsigned long)==8);
 vector<window> jobs;
 int end=0;window z;
 while(cin>>z.side>>z.x>>z.y>>z.i>>z.u0>>z.u1>>z.v0>>z.v1){
   assert(z.u1<(1<<30)&&z.v1<(1<<28)&&z.u0>0&&z.v0>0&&z.v0<=z.v1);
   jobs.push_back(z);end=max(end,z.u1);
 }
 assert(cin.eof()&&end>0);
 vector<bool> ok(end,true);
 for(int i=2;i*i<end;i++)for(int j=0;j<end;j+=i*i)ok[j]=false;
 U lastY=0;int lastStep=-1;
 Counters grand;
 for(bool special:{false,true}){
   size_t pos=0;
   while(pos<jobs.size()){
    size_t lim=pos+1;
    while(lim<jobs.size()&&jobs[lim].side==jobs[pos].side&&jobs[lim].x==jobs[pos].x&&jobs[lim].y==jobs[pos].y)++lim;
    char s=jobs[pos].side;
    bool ea=s=='A';
    U X=jobs[pos].x;Y=jobs[pos].y;
    int stride=ea?4:8,offset=ea?2:X%8;
    assert(X%3&&X%5&&Y%5);
    if(special&&Y%3==0){pos=lim;continue;}
    int R[135];rules(ea,X,special,R);
    if(lastY!=Y||lastStep!=step){init_tables(M{});init_tables(N{});lastY=Y;lastStep=step;}
    Counters sum;
    for(size_t t=pos;t<lim;t++){
      const auto &w=jobs[t];
      int u0=w.u0+mod(offset-w.u0,stride);
      #pragma omp parallel
      {
       Counters n;
       #pragma omp for schedule(dynamic,128)
       for(int u=u0;u<w.u1;u+=stride){
         int r=R[u%135];
         if(r<0||!ok[u]||gcd(U(u),X)!=1||gcd(U(u),Y)!=1)continue;
         scan(X,u,r,w.v0,w.v1,n,t==pos&&u-u0<8*stride,M{},N{});
       }
       #pragma omp critical
       sum+=n;
      }
    }
    cout<<int(special)<<" "<<s<<" "<<X<<" "<<Y<<" "<<(lim-pos)<<" "<<sum.rows<<" "<<sum.positions<<" "<<sum.survivors<<" "<<sum.checks<<" "<<sum.squares<<endl;
    assert(sum.squares==0);grand+=sum;pos=lim;
   }
 }
 cerr<<"Total "<<grand.rows<<" "<<grand.positions<<" "<<grand.survivors<<" "<<grand.checks<<" "<<grand.squares<<endl;
 return 0;
}
