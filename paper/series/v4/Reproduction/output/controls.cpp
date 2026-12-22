// Artificially plant exact squares in every signed progression type.
// Values are not required to satisfy the five-full hypotheses.
#define main high_program_entry
#include "scan.cpp"
#undef main
int main(){
    set<pair<bool,U>> types;
    window z;
    while(cin>>z.side>>z.x>>z.y>>z.i>>z.u0>>z.u1>>z.v0>>z.v1)types.insert({z.side=='A',z.y});
    int tested=0;
    for(auto [ea,y]:types){
      Y=y;
      int last=0;
      for(int mode:{0,1,2}){
        if(mode&&Y%3==0)continue;
        bool special=mode==2;
        for(int sign:{-1,1}){
          int u=ea?2:1,w=sign;
          while(mod(w,ea?8:4)!=(ea?Y%8:2)||w%5==0||
              (Y%3==0?w%3==0:(mode==0?w%3!=0:(mode==1?mod(int(Y%3)*w,3)!=2:w%3==0))))w+=sign;
          assert(abs(w)<66);
          using I=__int128_t;
          I V=I(Y)*w*w*w*w*w;
          int t=ea?32:1;
          int64_t b=5;
          if(V>0)b=10*int64_t(sqrt((long double)V)/10)+5;
          for(;;b+=10){
            I H=I(b)*b-V;
            if(H<=0||H%(2*t)!=t||b%25==0||gcd(U(b),Y*abs(w))!=1)continue;
            if(special?(b%3!=0||b%9==0):b%3==0)continue;
            break;
          }
          I T=(I(b)*b-V)/t;
          assert(0<T && T<(I(1)<<63));
          U X=T;
          assert(X%3&&X%5&&X%2&&(ea||X%8==1));
          int R[135]; rules(ea,X,special,R);
          int r=R[u%135];
          assert(r==mod(w,step));
          if(last!=step){init_tables(M{});init_tables(N{}); last=step;}
          Counters n;
          scan(X,u,r,abs(w),abs(w),n,true,M{},N{});
          assert(n.positions==1&&n.checks==1&&n.squares==1);
          ++tested;
        }
      }
    }
    cout<<types.size()<<" parity and coefficient types, "<<tested<<" planted squares passed"<<endl;
}
