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
constexpr int A[]={144315,127480,114000,121000}, C[]={137872,117500,110906,113917};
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
bool test(int b,int j,int cost,bool exceptional,bool conflict,int N,int H7,int H8){
    // Reverse tests first, then forward tests at the smallest possible ratio.
    static constexpr int s[]={17982055,17982055,18080513,18604270};
    static constexpr int R[]={20753219,15348424,18541523,16557904};
    static constexpr int L[]={1818000,1818000,981000,1316000};
    int e=b==1;
    auto reversePass=[&](int k){
        auto p=f[k+1][e];
        return I(s[b])*j+12800000LL*cost<12800LL*(R[b]+p[1]) &&
            27780LL*j+27390LL*H7+13640LL*H8<128LL*(L[b]+p[3]);
    };
    int l=max(0,83*D-j-1),h=(D*A[b]-1)/1000-j;
    if(h<l||!reversePass(h))return false;
    while(l<h){
        int k=(l+h)/2;
        if(reversePass(k))h=k;else l=k+1;
    }
    I a=j+l;
    int W=0,P=0;
    if(exceptional||conflict){
        bool three=mpz_divisible_ui_p(full,3);
        W=5*(three?297:202);
        if(b==2)P=three?886:576;
        else if(conflict||b==3)P=mpz_divisible_ui_p(full,7)?1091:886;
        else P=mpz_divisible_ui_p(full,13)?1268:1168;
    }
    auto p=f[l][e];
    int m[]={2126100,2126100,108193,1460000}, g[]={3199000,3199000,1511000,3624000};
    return a*(b==2?37203:36509)+128000LL*P<128LL*(m[b]+p[0])&&
           a*85820+41140LL*W<128LL*(g[b]+p[2])+423590LL*N;
}
void generate(int level,int start,unsigned rad,array<int,3> score,int N,int H7,int H8){
    // All roots have sixth power 1 modulo four.
    int residue=mpz_fdiv_ui(z[level],4);
    assert(residue==1||residue==3);
    int j=0,i128=0;
#ifdef POST
    bool threeSix=mpz_divisible_ui_p(z[level],729)&&!mpz_divisible_ui_p(z[level],2187);
    bool isSquare=mpz_perfect_square_p(z[level]);
#endif
    for(unsigned y:roots){
        unsigned long square=(unsigned long)y*y;
        mpz_mul_ui(v,z[level],square);
        mpz_mul_ui(v,v,square);
        mpz_mul_ui(v,v,square);
        if(mpz_cmp(v,cuts[1104])>=0)break;
        if(gcd(rad,y)>1)continue;
        if(y==1)j=(mpz_sizeinbase(v,2)-1)*8;
        while(mpz_cmp(v,cuts[j+1])>=0)++j;
        for(int b=0;b<5;++b){
            int u=j+(b==3?56:0);
            constexpr int left[]={0,0,600,56,688},right[]={1104,946,896,915,876};
            if(u<left[b]||u>=right[b])continue;
            ++result[b][0];
            int cost=score[b==2?1:b==3?2:0];
            bool conflict=(b==0&&residue!=1)||(b==1&&residue!=3);
            if(cost<thresholds[b][u][conflict?1:0]){
                ++result[b][1];
                bool exceptional=b!=4 && cost<thresholds[b][u][conflict?1:2];
                result[b][2]+=exceptional;
#ifdef POST
                mpz_mul_2exp(full,v,b==3?7:0);
                auto row=combined[b];
                if(b==4&&mpz_cmp(full,maxC[4][0])>0)continue;
                row[0]++;
                if(y==1&&!threeSix)continue;
                row[1]++;
                bool family=mpz_cmp_ui(z[level],b==1?19487171:1)==0;
                if(mpz_cmp(full,maxC[b][family?0:1])>0)continue;
                if(mpz_cmp(full,maxC[b][2])>0)exceptional=false;
                if(conflict&&!exceptional)continue;
                row[2]++;
                if(exceptional)row[3]++;
                if(isSquare&&b!=3){
                    row[4]++;
                    if(b<4&&!exceptional)row[5]++;
                }
                if(b==4&&mpz_sizeinbase(full,2)>=107)row[6]++;
                if(b<4&&mpz_cmp(full,upperC[b])<=0){
                    if(i128<16*j)i128=16*j;
                    while(mpz_cmp(v,bound[i128+1])>=0)i128++;
                    assert(i128/16==j);
                    int index=i128+(b==3?896:0),n=N+2*logsum[y];
                    if(test(b,index,cost,false,conflict,n,H7,H8)){
                        auto r=retained[b];r[0]++;
                        bool ex=exceptional&&test(b,index,cost,true,conflict,n,H7,H8);
                        r[1]+=ex;
                        if(mpz_perfect_square_p(full)){r[2]++;r[3]+=!ex;}
                    }
                }
#endif
                if(emit==b){
                    mpz_mul_2exp(out,v,b==3?7:0);
                    mpz_out_str(stdout,10,out);
                    printf(" %d\n",exceptional);
                }
            }
        }
    }
    auto w=z[level+1];
    for(int k=start;k<(int)prime.size();++k){
        unsigned p=prime[k];
        int low=p==3?6:7;
        mpz_ui_pow_ui(w,p,low);
        mpz_mul(w,w,z[level]);
        if(mpz_cmp(w,cuts[1104])>=0)break;
        for(int e=low;mpz_cmp(w,cuts[1104])<0;++e,mpz_mul_ui(w,w,p)){
            array<int,3> inc{};
            if(p==3){
                constexpr int a[]={2470,2260,2590,3500,3500,3840};
                constexpr int h[]={2560,2326,2606,3614};
                inc={a[min(e,11)-6],a[min(e,11)-6],h[min(e,9)-6]};
            }else{
                constexpr int a[]={4864,8110,10435,12093,12093,12093};
                constexpr int h[]={4823,8110,10435,12093,12093,13700};
                constexpr int g[]={4600,7800,9900,11400,12500,13400};
                int r=min(e,12)-7;
                if(e%p==0)inc={19052,19052,18000};
                else inc={a[r],h[r],g[r]};
                for(int &x:inc)x=int(int64_t(logs[k])*e*x/12800);
            }
            for(int r=0;r<3;r++)inc[r]+=score[r];
            assert(level<18 && uint64_t(rad)*p<lim);
            generate(level+1,k+1,rad*p,inc,N+(e==7&&p!=7?logs[k]+1:0),
                     H7+(e>=7?e*logs[k]:0),H8+(e>=8?e*logs[k]:0));
        }
    }
}
int main(int argc,char **argv){
    static_assert(sizeof(unsigned long)>=8);
    if(argc>1){emit=atoi(argv[1]);assert(emit>=0&&emit<5);}
    int b,i,t,s;
    while(cin>>b>>i>>t>>s)thresholds[b][i][t]=s;
    assert(cin.eof());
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
    generate(0,0,1,{},0,0,0);
#ifdef POST
    if(emit<0)for(int b=0;b<5;++b){
        cout<<b;for(long long n:combined[b])cout<<" "<<n;cout<<"\n";
    }
    for(int b=0;b<4;b++){
        cout<<"updated "<<b<<" "<<A[b]<<" "<<C[b];
        for(I v:retained[b])cout<<" "<<v;
        cout<<"\n";
    }
#else
    if(emit<0)for(int b=0;b<5;b++)cout<<b<<" "<<result[b][0]<<" "<<result[b][1]<<" "<<result[b][2]<<"\n";
#endif
}
