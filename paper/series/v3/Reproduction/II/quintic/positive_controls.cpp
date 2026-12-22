// Small artificial inputs with a square on each signed progression.
// They test the masks and exact GMP predicate, not five-fullness.
#define main signed_filter_original_entry
#include "signed_filter.cpp"
#undef main

int main(){
 using M=std::integer_sequence<int,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83>;
 using N=std::integer_sequence<int,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199,211>;
 int tests=0;
 for(int ea:{0,1})for(int coeff:{1,117649,823543,5764801,40353607}){
   if(ea&&coeff>117649)continue;
   step=ea?120:60;Y=coeff;
   init_tables(M{});init_tables(N{});
   for(int d:{-1,1}){
     int u=ea?2:1,w=ea?(d>0?1:-23):(d>0?22:-2);
     int r=mod(w,step);
     int64_t v=int64_t(Y)*w*w*w*w*w;
     int64_t t=ea?32:1;
     int64_t z=5;
     if(v>0)z=10*int64_t(std::sqrt(double(v))/10)+5;
     while(z*z<=v||(z*z-v)%(2*t)!=t||z%3==0||std::gcd(z,int64_t(Y)*w)!=1)z+=10;
     w64 X=(z*z-v)/t;
     assert(X%3==0&&X%5&&X%2==1&&(!ea?X%8==1:true));
     assert((X%5*(u%5)+Y%5*(r%5))%5==0);
     count n;
     scan(X,u,r,std::abs(w),std::abs(w),n,true,M{},N{});
     assert(n.positions==1&&n.checks==1&&n.squares==1);
     tests++;
   }
 }
 std::cout<<tests<<" signed positive controls passed"<<std::endl;
}
