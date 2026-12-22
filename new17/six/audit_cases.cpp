// Independent C counts. Write the odd part as d*y^6 where y is squarefree
// and supported on primes >=5 of order exactly six.
#include <algorithm>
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
void generate(int level,int start,unsigned rad,array<int,3> score){
    // All roots have sixth power 1 modulo four.
    int residue=mpz_fdiv_ui(z[level],4);
    assert(residue==1||residue==3);
    int j=0;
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
            generate(level+1,k+1,rad*p,inc);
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
    generate(0,0,1,{});
#ifdef POST
    if(emit<0)for(int b=0;b<5;++b){
        cout<<b;for(long long n:combined[b])cout<<" "<<n;cout<<"\n";
    }
#else
    if(emit<0)for(int b=0;b<5;b++)cout<<b<<" "<<result[b][0]<<" "<<result[b][1]<<" "<<result[b][2]<<"\n";
#endif
}
