// Independent prime-power traversal adapted from new18/odd/projection.cpp.
#include <bits/stdc++.h>
#include <gmp.h>
using namespace std;
#ifdef NDEBUG
#error Keep assertions enabled
#endif
using U=unsigned long long;
constexpr int endj=1104,N=8388608;
mpz_t h[endj+1],stackz[16];
vector<unsigned> primes,lg;
using I=int64_t;
constexpr int d=128, endu=d*145;
int profile[endu+1][2][4];
mpz_t sizes[d*138+1];
// Each pair is an exclusive bound on (log2 A, log2 C) in thousandths.
int limitsA[]={144300,127480},limitsC[]={137860,117500};
mpz_t cutC[2];

void initialize(){
    ifstream stream("mesh.txt");
    int k;
    for(int i=0;i<=endu;i++){
        stream>>k;assert(k==i);
        for(auto &t:profile[i])for(int &v:t)stream>>v;
    }
    assert(stream);
    mpz_t pow2;
    mpz_init(pow2);
    for(int j=0;j<=d*138;j++){
        mpz_init(sizes[j]);mpz_ui_pow_ui(pow2,2,j);
        if(!mpz_root(sizes[j],pow2,d))mpz_add_ui(sizes[j],sizes[j],1);
    }
    for(int b=0;b<2;b++){
        mpz_init(cutC[b]);
        mpz_ui_pow_ui(pow2,2,limitsC[b]);
        if(!mpz_root(cutC[b],pow2,1000))mpz_add_ui(cutC[b],cutC[b],1);
    }
}
int indexC(int j,mpz_srcptr z){
    int i=j*16;
    for(int bit=8;bit;bit/=2)if(mpz_cmp(z,sizes[i+bit])>=0)i+=bit;

    return i;
}
mpz_t limits[2][3];

void init_limits(){
    const unsigned numerators[][3]={
        {13791,13538,13007},{11818,11750,11039}};
    for(int b=0;b<2;b++)for(int k=0;k<3;k++){
        auto a=limits[b][k];mpz_init(a);mpz_ui_pow_ui(a,2,numerators[b][k]);
        if(!mpz_root(a,a,100))mpz_add_ui(a,a,1);
    }
}
int rate[88],divRate,ternary[2][88];
int64_t counts[2][2][6];
struct Data {
    I E=0,Et=0; // E is common to the two runs, Et the ternary improvement.
    int N=0,H7=0,H8=0,v3=0;
    bool six=false,seventh11=false,outer=false,seven=false,thirteen=false;
};

// Test all four comparisons. The forward inequalities decrease in slack,
// so it suffices to test the reverse pair at the last allowable ratio.
bool feasible(int b,int j,const Data& a,int v,int P,int W){
    auto test=[&](int u){
        const auto &f=profile[u][b];
        return 36509LL*(j+u)+I(d)*P<I(d)*(2126100+f[0]) &&
        85820LL*(j+u)+41140LL*W<I(d)*(3199000+f[2])+423590LL*a.N;
    };
    int l=max(0,83*d-j-1),h=(limitsA[b]*d+999)/1000-j;
    if(l>=h||!test(l))return false;
    while(l+1<h){int k=(l+h)/2;if(test(k))l=k;else h=k;}
    const auto &f=profile[l+1][b];
    return 17982055LL*j+100*(a.E+v*a.Et)<100LL*d*((b?15348424:20753219)+f[1]) &&
         27780LL*j+27390LL*a.H7+13640LL*a.H8<I(d)*(1818000+f[3]);
}
void retain(int b,mpz_srcptr z,int index,const Data& a){
    if(!a.six||mpz_cmp(z,cutC[b])>=0)return;
    bool family=!a.outer && (a.seventh11==(b==1));
    if(!family&&mpz_cmp(z,limits[b][1])>=0)return;
    bool conflict=(mpz_tstbit(z,1)!=b);
    bool mayEx=mpz_cmp(z,limits[b][2])<0;
    if(conflict&&!mayEx)return;
    int j=indexC(index,z);
    for(int v=0;v<2;v++){
        if(v&&!a.Et)continue;
        bool pure=!conflict&&feasible(b,j,a,v,0,0);
        bool ex=false;
        if(mayEx){
            // One exception at 3, or at least one other odd prime.
            if(!a.v3)ex=feasible(b,j,a,v,1400000,5*202);
            if(!ex&&conflict)ex=feasible(b,j,a,v,a.seven?1091000:886000,5*(a.seven?442:359));
            if(!ex&&!conflict)ex=feasible(b,j,a,v,a.thirteen?1268000:1168000,5*297);
        }
        if(!(pure||ex))continue;
        for(int t=v;t<=(a.Et?v:1);++t){
            auto row=counts[b][t];
            ++row[0];row[1]+=ex;row[2]+=a.v3!=0;row[3]+=a.v3==6;
            row[4]+=a.v3==7;row[5]+=a.v3>=8;
        }
    }
}

void enumerateC(int depth,int start,Data a){
    assert(depth<15);
    auto z=stackz[depth],w=stackz[depth+1];
    int j=int(mpz_sizeinbase(z,2)-1)*8;
    assert(j>=0&&j+8<=endj);
    for(int v=4;v;v/=2)if(mpz_cmp(z,h[j+v])>=0)j+=v;
    for(int b=0;b<2;b++)retain(b,z,j,a);
    for(int k=start;k<(int)primes.size();++k){
        unsigned p=primes[k];
        mpz_mul_ui(w,z,p);for(int r=1;r<6;r++)mpz_mul_ui(w,w,p);
        if(mpz_cmp(w,cutC[0])>=0)break;
        for(int e=6;mpz_cmp(w,cutC[0])<0;e++,mpz_mul_ui(w,w,p)){
            assert(e<88);
            Data b=a;
            if(p==3){
                b.E+=I(d)*ternary[0][e];b.Et+=I(d)*(ternary[1][e]-ternary[0][e]);b.v3=e;
            }else if(e>6){
                b.E+=I(e%p?rate[e]:divRate)*e*lg[k];
            }
            b.seven|=p==7;b.thirteen|=p==13;b.six|=e==6;
            if(e==6&&p!=3)b.N+=2*(lg[k]+1);
            if(e==7&&p!=7)b.N+=lg[k]+1;
            if(e>=7)b.H7+=e*lg[k];if(e>=8)b.H8+=e*lg[k];
            if(p==11&&e==7)b.seventh11=true;
            else if(e!=6||p==3)b.outer=true;
            enumerateC(depth+1,k+1,b);
        }
    }
}
int main(){
    int p,e,r,t;
    while(cin>>p>>e>>r>>t){
        if(p==3){assert(e>=6&&e<88&&t>=r&&r>0);ternary[0][e]=r;ternary[1][e]=t;}
        else if(e==1000000)divRate=t;
        else for(int i=e;i<88;i++)rate[i]=t;
    }
    assert(cin.eof()&&divRate==191182&&rate[7]==48641&&ternary[1][6]==2967855);

    initialize();init_limits();
    mpz_t a;mpz_init(a);
    for(int j=0;j<=endj;j++){
        mpz_init(h[j]);mpz_ui_pow_ui(a,2,j);
        if(!mpz_root(h[j],a,8))mpz_add_ui(h[j],h[j],1);
    }
    vector<bool> mark(N);
    for(int p=3;p<N;p+=2)if(!mark[p]){
        primes.push_back(p);mpz_ui_pow_ui(a,p,128);
        lg.push_back(mpz_sizeinbase(a,2)-1);
        if(p<=N/p)for(int k=p*p;k<N;k+=2*p)mark[k]=true;
    }
    mpz_ui_pow_ui(a,N,6);assert(mpz_cmp(a,cutC[0])>=0);
    for(auto &v:stackz)mpz_init(v);
    mpz_set_ui(stackz[0],1);enumerateC(0,0,{});
    cout<<"sign refined total exceptional multiples3 exact6 exact7 higher\n";
    for(int b=0;b<2;b++)for(int v=0;v<2;v++){
        cout<<(b?"+":"-")<<" "<<v;
        for(auto t:counts[b][v])cout<<" "<<t;
        cout<<"\n";
    }
}
