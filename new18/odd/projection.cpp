#define POST
// Adapted from new17/six/counts.cpp. Repeat its exact recursion, then refine each retained input.
// Count C by the exact eighth bit interval of its odd part.
// The comparison table on stdin comes from cases.py.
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
int cuts[5][endj+1][3];
struct T {U all=0,keep=0,exceptional=0;};
T total[5];
int first[]={0,0,600,56,688},last[]={1104,946,896,915,876};
// For the optional R17 intersection, cuts refer to the odd part z of C.
// The three columns test the exact height, the complement of the upper
// C family and the possibility that A / 2^m is exceptional.
struct Attributes {
    bool three=false,seven=false,thirteen=false;
    int N=0,H7=0,H8=0,Wmin=5*202;
    bool hasSix=false, square=true, eleven=false, outside=false;
};
using I=int64_t;
constexpr int d=128, endu=d*145;
int profile[endu+1][2][4];
mpz_t sizes[d*138+1];
long long projected[4][6];
int maxu[4][138*d+1][5];
// Each pair is an exclusive bound on (log2 A, log2 C) in thousandths.
int limitsA[]={144315,127480,114000,121000},limitsC[]={137872,117500,110906,113917};
mpz_t cutC[4];
long long updated[4][4];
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
    for(int b=0;b<4;b++){
        mpz_init(cutC[b]);
        mpz_ui_pow_ui(pow2,2,limitsC[b]-(b==3?7000:0));
        if(!mpz_root(cutC[b],pow2,1000))mpz_add_ui(cutC[b],cutC[b],1);
    }
    const int rho[]={36509,36509,37203,36509},V[]={2126100,2126100,108193,1460000};
    const int Amax[]={144350,128000,115210,121540};
    for(int b=0;b<4;b++)for(int j=0;j<138*d;j++){
        int sign=b==1;
        int fee[]={0,886000,1168000,1091000,1268000};
        if(b==2){fee[1]=576000;fee[2]=886000;}
        for(int r=0;r<5;r++){
            int l=-1,h=(Amax[b]*d+999)/1000-j;
            while(l+1<h){
                int u=(l+h)/2;
                if(I(rho[b])*(u+j)+d*fee[r]<I(d)*(V[b]+profile[u][sign][0]))l=u;
                else h=u;
            }
            maxu[b][j][r]=l;
        }
    }
}
int indexC(int j,mpz_srcptr z,int b){
    int i=(j-(b==3?56:0))*16;
    for(int bit=8;bit;bit/=2)if(mpz_cmp(z,sizes[i+bit])>=0)i+=bit;
    if(b==3)i+=d*7;
    return i;
}
bool passes(int b,int j,int cost,bool conflict,bool extra,const Attributes&f,bool latest=false){
    const int R[]={17982055,17982055,18080513,18604270},M[]={20753219,15348424,18541523,16557904};
    const int G[]={3199000,3199000,1511000,3624000},T[]={1818000,1818000,981000,1316000};
    bool W=conflict||extra;
    int k=0;
    if(W){
        if(b==2)k=f.three?2:1;
        else if(b==3||conflict)k=f.seven?3:1;
        else k=f.thirteen?4:2;
    }
    int hi=maxu[b][j][k],lo=max(0,83*d-j-1);
    if(latest)hi=min(hi,(limitsA[b]*d+999)/1000-j-1);
    if(hi<lo)return false;
    int sign=(b==1);
    // Monotone decrease of the slack in the direct Gaussian test.
    auto gauss=[&](int u){
        return 85820LL*(u+j)+41140LL*(W?f.Wmin:0)<I(d)*(G[b]+profile[u][sign][2])+423590LL*f.N;
    };
    if(!gauss(lo))return false;
    if(!gauss(hi)){
        while(lo+1<hi){
            int g=(lo+hi)/2;
            if(gauss(g))lo=g;else hi=g;
        }
        hi=lo;
    }
    if(I(R[b])*j+I(d)*cost*100000>=100LL*d*(M[b]+profile[hi+1][sign][1]))return false;
    if(27780LL*j+27390LL*f.H7+13640LL*f.H8>=I(d)*(T[b]+profile[hi+1][sign][3]))return false;
    return true;
}

#ifdef POST
mpz_t limits[5][3];
long long status[5][7]={};
void init_limits(){
    const unsigned numerators[][3]={
        {13791,13538,13007},{11818,11750,11039},
        {11188,10859,10852},{10736,10500,9873},{108861,108861,108861}};
    for(int b=0;b<5;b++)for(int k=0;k<3;k++){
        auto a=limits[b][k];mpz_init(a);mpz_ui_pow_ui(a,2,numerators[b][k]);
        if(!mpz_root(a,a,b==4?1000:100))mpz_add_ui(a,a,1);
    }
}
void consider(int b,int j,int cost,int role,mpz_srcptr z,const Attributes &f){
    auto h=status[b];
    if(b==4&&mpz_cmp(z,limits[4][0])>=0)return;
    ++h[0]; // Later cut for C>A
    if(!f.hasSix)return;
    ++h[1]; // At least one odd prime of exact order six
    bool inFamily=b==1?f.eleven&&!f.outside:cost==0;
    bool exceptional=false;
    if(b<4){
        if(mpz_cmp(z,limits[b][inFamily?0:1])>=0)return;
        exceptional=mpz_cmp(z,limits[b][2])<0 && cost<cuts[b][j][role==1&&b<2?1:2];
        if(b<2&&role==1&&!exceptional)return;
    }
    ++h[2];
    h[3]+=exceptional;
    h[4]+=f.square&&b!=3;
    h[5]+=f.square&&b!=3&&b!=4&&!exceptional;
    h[6]+=b==4&&j>=848;
    if(b>=4)return;
    int i=indexC(j,z,b);
    bool ok=passes(b,i,cost,role,false,f);
    bool ex=exceptional&&passes(b,i,cost,role,true,f);
    assert(!ex||ok);
    auto row=projected[b];
    if(ok){
        ++row[0];
        row[1]+=ex;
        row[2]+=f.square&&b!=3;
        row[3]+=f.square&&b!=3&&!ex;
        if(b!=1||mpz_cmp(z,limits[b][1])<0){
            ++row[4];row[5]+=ex;
        }
        if(mpz_cmp(z,cutC[b])<0 && passes(b,i,cost,role,false,f,true)){
            auto v=updated[b];bool ex2=ex&&passes(b,i,cost,role,true,f,true);
            v[0]++;v[1]+=ex2;
            v[2]+=f.square&&b!=3;
            v[3]+=f.square&&b!=3&&!ex2;
        }
    }
}
#endif
inline void add(int b,int j,int cost,int role,mpz_srcptr z,const Attributes &f){
    if(j<first[b]||j>=last[b])return;
    auto &t=total[b];
    t.all++;
    if(cost<cuts[b][j][role]){
        t.keep++;
#ifdef POST
        consider(b,j,cost,role,z,f);
#endif
    }
    if(b<4 && cost<cuts[b][j][role==1&&b<2?1:2])t.exceptional++;
}
void visit(int depth,int start,int odd,int five,int seven,Attributes f){
    assert(depth<15);
    auto z=stackz[depth],w=stackz[depth+1];
    int j=int(mpz_sizeinbase(z,2)-1)*8;
    assert(j>=0&&j+8<=endj);
    for(int v=4;v;v/=2)if(mpz_cmp(z,h[j+v])>=0)j+=v;
    bool three=mpz_tstbit(z,1);
    add(0,j,odd,three,z,f);
    add(1,j,odd,!three,z,f);
    add(2,j,five,0,z,f);
    add(3,j+56,seven,0,z,f);
    add(4,j,odd,0,z,f);
    for(int k=start;k<(int)primes.size();k++){
        unsigned p=primes[k];
        mpz_mul_ui(w,z,p);
        for(int r=1;r<6;r++)mpz_mul_ui(w,w,p);
        if(mpz_cmp(w,h[endj])>=0)break;
        for(int e=6;mpz_cmp(w,h[endj])<0;e++,mpz_mul_ui(w,w,p)){
            int a=0,b=0,c=0;
            if(p==3){
                a=b=e==6?2470:e==7?2260:e==8?2590:e<=10?3500:3840;
                c=e==6?2560:e==7?2326:e==8?2606:3614;
            } else if(e>6){
                auto price=[&](int r){return int(U(r)*e*lg[k]/12800);};
                a=price(e%p==0?19052:e==7?4864:e==8?8110:e==9?10435:12093);
                b=price(e%p==0?19052:e==7?4823:e==8?8110:e==9?10435:e<=11?12093:13700);
                c=price(e%p==0?18000:e==7?4600:e==8?7800:e==9?9900:e==10?11400:e==11?12500:13400);
            }
            Attributes next=f;
            next.three|=p==3;
            next.seven|=p==7;
            next.thirteen|=p==13;
            if(e==6&&p!=3)next.N+=2*(lg[k]+1);
            if(e==7&&p!=7)next.N+=lg[k]+1;
            if(e>=7)next.H7+=e*lg[k];
            if(e>=8)next.H8+=e*lg[k];
            if(next.three)next.Wmin=5*297;
            next.hasSix|=e==6;
            next.square&=e%2==0;
            if(p==11&&e==7)next.eleven=true;
            else if(e!=6||p==3)next.outside=true;
            visit(depth+1,k+1,odd+a,five+b,seven+c,next);
        }
    }
}
int main(int argc,char**argv){
    if(argc>1){
        assert(argc==9);
        for(int b=0;b<4;b++){limitsA[b]=atoi(argv[1+2*b]);limitsC[b]=atoi(argv[2+2*b]);}
    }
    initialize();
    int b,j,key,t;while(cin>>b>>j>>key>>t){
        assert(0<=b&&b<5&&j>=first[b]&&j<last[b]&&key>=0&&key<3&&t>0);
        assert(!cuts[b][j][key]);cuts[b][j][key]=t;
    }
    assert(cin.eof());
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
    mpz_ui_pow_ui(a,N,6);assert(mpz_cmp(a,h[endj])>=0);
    for(auto &v:stackz)mpz_init(v);
#ifdef POST
    init_limits();
#endif
    mpz_set_ui(stackz[0],1);visit(0,0,0,0,0,{});
    for(int b=0;b<5;b++){
        auto t=total[b];
#ifdef POST
        cout<<b;
        for(long long n:status[b])cout<<" "<<n;
        cout<<"\n";
#else
        cout<<b<<" "<<t.all<<" "<<t.keep<<" "<<t.exceptional<<"\n";
#endif
        assert(t.all>=t.keep&&t.keep>=t.exceptional);
    }
    for(int b=0;b<4;b++){
        cout<<"four profiles "<<b;
        for(long long v:projected[b])cout<<" "<<v;
        cout<<"\n";
    }
    for(int b=0;b<4;b++){
        cout<<"updated "<<b<<" "<<limitsA[b]<<" "<<limitsC[b];
        for(long long v:updated[b])cout<<" "<<v;
        cout<<"\n";
    }
    assert(total[2].all==2034494&&total[3].all==1174413);
}
