// Decomposition into an exceptional divisor and a sixth power.
// Adapted from new18/odd/recount.cpp.
#define POST
// Alternate enumeration adapted from new17/six/audit_cases.cpp.
// Independent C counts. Write the odd part as d*y^6 where y is squarefree
// and supported on primes >=5 of order exactly six.
#include <algorithm>
#include <fstream>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <gmp.h>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
#ifdef NDEBUG
#error Keep assertions enabled
#endif
constexpr unsigned lim=8388608;
int thresholds[5][1104][3];
long long result[5][3]={};
int emit=-1;
vector<unsigned> roots,prime,logs;
mpz_t cuts[1105],z[20],v,out;
#ifdef POST
long long combined[5][7]={};
// Work with the entire C. Compute inclusive integer upper endpoints.
mpz_t maxC[5][3],full;
void prepare_endpoints(){
    const unsigned n[][3]={{137910,135380,130070},{118180,117500,110390},
                           {111880,108590,108520},{114360,112000,105730},
                           {108861,108861,108861}};
    mpz_init(full);
    for(int b=0;b<5;b++)for(int k=0;k<3;k++){
        auto h=maxC[b][k];mpz_init(h);mpz_ui_pow_ui(h,2,n[b][k]);
        mpz_sub_ui(h,h,1);mpz_root(h,h,1000);
    }
}
#endif

using I=int64_t;
constexpr int D=128;
constexpr int A[]={144300,127480,114000,121000}, C[]={137860,117500,110906,113917};
int f[D*145+1][2][4];
int logsum[lim];
mpz_t upperC[4],bound[138*D+1];
long long retained[4][4];
void profiles(){
    ifstream in("mesh.txt");
    for(int j=0;j<=145*D;j++){
        int i;in>>i;assert(i==j);
        for(auto &t:f[i])for(int &v:t)in>>v;
    }
    assert(in);
    for(int i=0;i<=138*D;i++){
        mpz_ui_pow_ui(v,2,i);
        mpz_sub_ui(v,v,1);
        for(int k=0;k<7;k++)mpz_sqrt(v,v);
        mpz_init(bound[i]);mpz_add_ui(bound[i],v,1);
    }
    for(int b=0;b<4;b++){
        mpz_ui_pow_ui(v,2,C[b]);mpz_sub_ui(v,v,1);
        mpz_init(upperC[b]);mpz_root(upperC[b],v,1000);
    }
}
int price[88][2],r[1000001];
long long tally[2][2][6];
void check(int b,int col,int i,I E,bool mandatory,int n7,int n8,int N,int e3){
    int l=max(0,83*D-i-1),h=(A[b]*D-1)/1000-i;
    auto pass=[&](int u){
        auto g=f[u+1][b];
        return 17982055LL*i+100*E<12800LL*((b?15348424:20753219)+g[1]) &&
          27780LL*i+27390LL*n7+13640LL*n8<128LL*(1818000+g[3]);
    };
    if(h<l||!pass(h))return;
    while(l<h){int u=(l+h)/2;if(pass(u))h=u;else l=u+1;}
    I m1=D*(2126100LL+f[l][b][0])-36509LL*(i+l);
    I m2=D*(3199000LL+f[l][b][2])+423590LL*N-85820LL*(i+l);
    if(m1<=0||m2<=0)return;
    bool possible=false;
    if(mpz_cmp(v,maxC[b][2])<=0){
        if(e3==0&&m1>1400000LL*D&&m2>41140LL*5*202)possible=true;
        if(mandatory){
            bool a=mpz_divisible_ui_p(v,7);
            if(m1>(a?1091000LL:886000LL)*D&&m2>41140LL*5*(a?442:359))possible=true;
        }else{
            bool a=mpz_divisible_ui_p(v,13);
            if(m1>(a?1268000LL:1168000LL)*D&&m2>41140LL*5*297)possible=true;
        }
    }
    if(mandatory&&!possible)return;
    auto row=tally[b][col];
    ++row[0];row[1]+=possible;row[2]+=e3>0;row[3]+=e3==6;row[4]+=e3==7;row[5]+=e3>=8;
}
void traverse(int level,unsigned start,unsigned rad,I E,int N,int H7,int H8,int e3){
    int residue=mpz_fdiv_ui(z[level],4),j=0;
    for(unsigned y:roots){
        unsigned long square=(unsigned long)y*y;
        mpz_mul_ui(v,z[level],square);mpz_mul_ui(v,v,square);mpz_mul_ui(v,v,square);
        if(mpz_cmp(v,upperC[0])>0)break;
        if(gcd(rad,y)>1||(y==1&&e3!=6))continue;
        if(!j)j=(mpz_sizeinbase(v,2)-1)*D;
        while(mpz_cmp(v,bound[j+1])>=0)++j;
        for(int b=0;b<2;b++){
            if(mpz_cmp(v,upperC[b])>0)continue;
            bool family=mpz_cmp_ui(z[level],b?19487171:1)==0;
            if(!family&&mpz_cmp(v,maxC[b][1])>0)continue;
            for(int col=0;col<2;col++)check(b,col,j,E+D*I(price[e3][col]),residue!=(1+2*b),
                                               H7,H8,N+2*logsum[y],e3);
        }
    }
    auto w=z[level+1];
    for(unsigned k=start;k<prime.size();++k){
        unsigned p=prime[k];
        int low=p==3?6:7;
        mpz_ui_pow_ui(w,p,low);mpz_mul(w,w,z[level]);
        if(mpz_cmp(w,upperC[0])>0)break;
        for(int e=low;mpz_cmp(w,upperC[0])<=0;++e,mpz_mul_ui(w,w,p)){
            I inc=p==3?0:I(logs[k])*e*r[e%p?e:1000000];
            assert(level<18&&uint64_t(rad)*p<lim);
            traverse(level+1,k+1,rad*p,E+inc,N+(e==7&&p!=7?logs[k]+1:0),
                     H7+(e>=7?e*logs[k]:0),H8+(e>=8?e*logs[k]:0),p==3?e:e3);
        }
    }
}
int main(){
    static_assert(sizeof(unsigned long)>=8);
    int p,e,x,y;
    while(cin>>p>>e>>x>>y){
        if(p==3){price[e][0]=x;price[e][1]=y;}
        else r[e]=y;
    }
    for(int i=7;i<88;++i)if(!r[i])r[i]=r[i-1];
    assert(r[7]&&r[1000000]&&price[6][1]);
    mpz_inits(v,out,nullptr);
    for(auto &u:z)mpz_init(u);
    for(int j=0;j<=1104;j++){
        mpz_init(cuts[j]);
        mpz_ui_pow_ui(v,2,j);mpz_sub_ui(v,v,1);
        for(int i=0;i<3;i++)mpz_sqrt(v,v);
        mpz_add_ui(cuts[j],v,1);
    }
    vector<unsigned char> composite(lim),bad(lim);
    for(unsigned p=2;p<lim;p++)if(!composite[p]){
        for(unsigned v=2*p;v<lim;v+=p)composite[v]=1;
        unsigned long d=p<=3?p:(unsigned long)p*p;
        for(unsigned long y=d;y<lim;y+=d)bad[y]=1;
        if(p>=5){
            mpz_ui_pow_ui(v,p,128);
            int l=mpz_sizeinbase(v,2);
            for(unsigned k=p;k<lim;k+=p)logsum[k]+=l;
        }
        if(p>=3){
            mpz_ui_pow_ui(v,p,7);
            if(mpz_cmp(v,cuts[1104])<0){
                prime.push_back(p);
                mpz_ui_pow_ui(v,p,128);
                logs.push_back(mpz_sizeinbase(v,2)-1);
            }
        }
    }
    for(int k=1;k<lim;k++)if(!bad[k])roots.push_back(k);
#ifdef POST
    prepare_endpoints();
#endif
    mpz_set_ui(z[0],1);
    profiles();
    traverse(0,0,1,0,0,0,0,0);
    cout<<"sign refined total exceptional multiples3 exact6 exact7 higher\n";
    for(int b=0;b<2;b++)for(int v=0;v<2;v++){
        cout<<(b?"+":"-")<<" "<<v;
        for(auto n:tally[b][v])cout<<" "<<n;
        cout<<"\n";
    }
}
