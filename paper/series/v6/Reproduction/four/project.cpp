// Two independent decompositions of the odd part of C, with the four tests of M.
#include <gmp.h>
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <fstream>
#include <numeric>
#include <vector>
#include <cstdint>
using namespace std;
#ifdef NDEBUG
#error Keep assertions enabled
#endif
using U=unsigned __int128;
using Z=int64_t;
constexpr int D=128,L=1<<18;
constexpr U stop=U(1)<<107;
U power6(unsigned p){U x=U(p)*p;return x*x*x;}
U convert(mpz_srcptr v){U x=0;assert(mpz_sizeinbase(v,2)<=128);mpz_export(&x,nullptr,-1,sizeof(U),0,0,v);return x;}
vector<unsigned> primes,roots;
vector<U> edge;
int P[L],logs[L],f[D*145+1][4];
U cap[2];
struct Prices {
 Z fees[2]={},N=0,H7=0,H8=0;
 bool six=false,three=false,five=false,seven=false;
 void add(unsigned p,int e){
    auto l=logs[p];
    three|=(p==3);five|=(p==5);seven|=(p==7);six|=(e==6);
    if(p==3){
        constexpr int t[2][7]={{2981240,2301245,2610104,4018391,3537520,3871027,4944843},
                               {3093123,2385177,2606667,4110889,3649911,3925756,5068967}};
        for(int k=0;k<2;k++)fees[k]+=Z(D)*(e<=12?t[k][e-6]:(k?3614000:3840000));
    }else if(e>6){
        constexpr int t[2][9]={{48269,81139,104415,120988,133199,142450,163606,173336,190535},
                               {46994,78859,101486,117769,129901,139143,160278,169999,187183}};
        int i=e%p==0?8:e<12?e-7:e<16?5:e<20?6:7;
        for(int k=0;k<2;k++)fees[k]+=Z(e)*l*t[k][i];
    }
    if(e==6&&p!=3)N+=2*(l+1);
    if(e==7&&p!=7)N+=l+1;
    if(e>=7)H7+=e*l;
    if(e>=8)H8+=e*l;
 }
};
using Summary=array<array<Z,6>,2>;
Summary stats[2]{};
bool possible(int mode,int k,int j,const Prices& p,int ex){
    int amax=k?117800:109000;
    int v=k?1399033:88220, r=k?361402:372030, t=k?18604270:18080513, m=k?16351378:18541523;
    int g=k?3624000:1511000,z=k?1316000:981000;
    constexpr int P0[2][5]={{0,1445420,1262200,891330,1098360},{0,1448000,1339930,930350,1146450}};
    constexpr int W0[5]={0,1014,1486,1796,2214};
    Z charge=P0[k][ex],weight=W0[ex];
    auto direct=[&](int u){
        return Z(r)*(j+u)+10*D*charge<10LL*D*(v+f[u][0]) &&
        85820LL*(j+u)+41140*weight<Z(D)*(g+f[u][2])+423590*p.N;
    };
    auto reverse=[&](int u){
        return Z(t)*j+100*p.fees[k]<100LL*D*(m+f[u+1][1]) &&
        27780LL*j+27390*p.H7+13640*p.H8<Z(D)*(z+f[u+1][3]);
    };
    int l=max(0,83*D-j-1),h=(amax*D-1)/1000-j;
    if(l>h)return false;
    if(mode==0){
        while(l<h){int u=(l+h+1)/2;if(direct(u))l=u;else h=u-1;}
    }else{
        while(l<h){int u=(l+h)/2;if(reverse(u))h=u;else l=u+1;}
    }
    return direct(l)&&reverse(l);
}
void test(U d,const Prices& p,int mode){
    if(!p.six)return;
    int i=upper_bound(edge.begin(),edge.end(),d)-edge.begin()-1;
    for(int k=0;k<2;k++)if(d<cap[k]){
        auto &t=stats[mode][k];int j=i+(k?7*D:0);
        ++t[0];
        if(possible(mode,k,j,p,false)){
            ++t[1];
            t[2]+=(!p.three&&possible(mode,k,j,p,1))||(!p.five&&possible(mode,k,j,p,2))||possible(mode,k,j,p,p.seven?4:3);
            t[3]+=p.three;
            t[4]+=p.fees[k]==0;
            t[5]+=j;
        }
    }
}
void walk(unsigned start,U d,unsigned rad,Prices p,int mode){
    if(mode==0)test(d,p,mode);
    else for(auto y:roots){
        U v=power6(y);if(v>(stop-1)/d)break;
        if(gcd(rad,y)!=1)continue;
        Prices q=p;
        q.six|=(y>1);q.five|=(y%5==0);q.seven|=(y%7==0);q.N+=P[y];
        test(v*d,q,mode);
    }
    for(unsigned i=start;i<primes.size();i++){
        unsigned u=primes[i];
        int low=(mode&&u>3)?7:6;
        U v=power6(u)*(low==7?u:1);
        if(v>(stop-1)/d)break;
        assert(uint64_t(rad)*u<L);
        v*=d;
        for(int e=low;v<stop;e++,v*=u){
            Prices q=p;q.add(u,e);
            walk(i+1,v,rad*u,q,mode);
        }
    }
}
int main(int argc,char** argv){
    assert(argc==2);
    ifstream in(argv[1]);
    for(int i=0;i<=D*145;i++){
        int j;in>>j;assert(in&&j==i);
        for(auto &x:f[i])in>>x;
        for(int q=0;q<4;q++)in>>j;
    }
    assert(in);
    mpz_t x;mpz_init(x);
    for(int j=0;j<=107*D;j++){
        mpz_ui_pow_ui(x,2,j);mpz_sub_ui(x,x,1);
        for(int k=0;k<7;k++)mpz_sqrt(x,x);
        edge.push_back(convert(x)+1);
    }
    for(int k=0;k<2;k++){
        mpz_ui_pow_ui(x,2,k?104091:106978);mpz_sub_ui(x,x,1);mpz_root(x,x,1000);
        cap[k]=convert(x)+1;assert(cap[k]<stop);
    }
    vector<bool> composite(L),blocked(L);
    for(unsigned p=2;p<L;p++)if(!composite[p]){
        for(unsigned m=2*p;m<L;m+=p)composite[m]=true;
        uint64_t s=p<5?p:uint64_t(p)*p;
        for(uint64_t n=s;n<L;n+=s)blocked[n]=true;
        if(p==2)continue;
        primes.push_back(p);
        mpz_ui_pow_ui(x,p,D);logs[p]=mpz_sizeinbase(x,2)-1;
        if(p>=5)for(unsigned y=p;y<L;y+=p)P[y]+=2*(logs[p]+1);
    }
    for(unsigned y=1;y<L;y++)if(!blocked[y])roots.push_back(y);
    for(int mode=0;mode<=1;mode++)walk(0,1,1,{},mode);
    assert(stats[0]==stats[1]);
    for(int k=0;k<2;k++){
        cout<<"case "<<k+1;for(auto t:stats[0][k])cout<<" "<<t;cout<<endl;
    }
}
