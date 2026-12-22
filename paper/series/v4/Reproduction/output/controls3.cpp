// Synthetic exact-square controls for all congruence types in the second search.
#define main main5
#include "scan.cpp"
#undef main
#define CONTROL3
#define main main3
#include "scan3.cpp"
#undef main
int main(){
    set<pair<bool,U>> types;
    window z;
    while(cin>>z.side>>z.x>>z.y>>z.i>>z.u0>>z.u1>>z.v0>>z.v1)types.insert({z.side=='A',z.y});
    int tested=0;
    for(auto [ea,y]:types){
      Y=y;
      int last=0;
      for(int sign:{-1,1}){
        int u=ea?2:1,w=sign;
        while(mod(w,ea?8:4)!=(ea?Y%8:2)||w%5==0||w%3==0)w+=sign;
        assert(abs(w)<66);
        using I=__int128_t;
        I V=I(Y)*w*w*w*w*w;
        int t=ea?32:1;
        int64_t b=3;
        if(V>0)b=6*int64_t(sqrt((long double)V)/6)+3;
        for(;;b+=6){
          I H=I(b)*b-V;
          if(H<=0||H%(2*t)!=t||b%5==0||gcd(U(b),Y*abs(w))!=1||b%9==0)continue;
          if(H%5&&Y%5&&((H-V)%25==0||(H-2*V)%25==0||(H-13*V)%25==0))continue;
          break;
        }
        I T=(I(b)*b-V)/t;
        assert(0<T && T<(I(1)<<63));
        U X=T;
        assert(X%3&&X%2&&(ea||X%8==1));
        auto R=rules3(ea,X);
        int r=mod(w,step);
        assert(find(R[u].begin(),R[u].end(),r)!=R[u].end());
        if(last!=step){init_tables(M{});init_tables(N{});last=step;}
        Counters n;
        scan(X,u,r,abs(w),abs(w),n,true,M{},N{});
        assert(n.positions==1&&n.checks==1&&n.squares==1);
        ++tested;
      }
    }
    cout<<types.size()<<" parity and coefficient types, "<<tested<<" planted squares passed"<<endl;
}
