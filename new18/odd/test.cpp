// Upper-end check for x^4+11^7 z^6. Each test uses Q=(x^4+11^7 z^6)/36.
#include <bits/stdc++.h>
#include <gmp.h>
#include <omp.h>
using namespace std;
using U=__uint128_t;
using W=uint64_t;
#ifdef NDEBUG
#error Keep assertions enabled
#endif
const int B=1<<25;
constexpr int K=24,M=15;
constexpr int pw3(int h){return h?3*pw3(h-1):1;}
struct Char{
    U inv,limit;
    int p;
    W r,m;
    array<unsigned,256> sf{},cf{};
    Char(int pr):p(pr){
        inv=1;
        for(int i=0;i<7;i++)inv*=2-p*inv;
        assert(p*inv==1);
        limit=~U(0)/p;
        m=(U(1)<<64)/p;r=(U(1)<<64)%p;
        for(int i=1;i<p;i++){sf[i]=1;cf[i]=p%3==1;}
        for(int i=1;i<p;i++){sf[i*i%p]=0;cf[i*i*i%p]=0;}
        if(p%3==1){
            int a=1;while(!cf[a])++a;
            for(int i=1;i<p;i++)if(cf[i]&&!cf[i*a%p])cf[i]=2;
        }
    }
    inline W small(W v)const{return v-p*W(U(v)*m>>64);}
    inline int red(U q)const{
        W t=small(small(W(q))+small(q>>64)*r);return t>=p?t-p:t;
    }
};
vector<Char> test,split;
char sieve[B];
unsigned sv[1<<K],cu[pw3(M)];
unordered_map<unsigned,vector<unsigned>> vs,us;
inline W code(U q){
    int i=0,j=0;
    W a=0,b=0;
    for(auto &v:test){
        int r=v.red(q);
        if(i<K){a=2*a+v.sf[r];i++;}
        if(j<M&&v.p%3==1){b=3*b+v.cf[r];j++;}
    }
    return (b<<K)+a;
}
inline bool perfect(U q,int k){
    mpz_t z,r;
    mpz_inits(z,r,nullptr);
    mpz_import(z,1,1,sizeof(U),0,0,&q);
    bool ok=mpz_root(r,z,k);
    mpz_clears(z,r,nullptr);
    return ok;
}
inline bool match(U q){
    auto c=code(q);
    int s=c% (1<<K),u=c>>K;
    if(sv[s]){
        unsigned v=sv[s];
        if(v==~0U){
            for(U d:vs.at(s))if(q%(d*d*d)==0&&perfect(q/(d*d*d),2))return true;
        }else{
            U d=U(v)*v*v;
            if(q%d==0&&perfect(q/d,2))return true;
        }
    }
    if(cu[u]){
        unsigned v=cu[u];
        if(v==~0U){
            for(U d:us.at(u))if(q%(d*d)==0&&perfect(q/(d*d),3))return true;
        }else{
            U d=U(v)*v;
            if(q%d==0&&perfect(q/d,3))return true;
        }
    }
    return false;
}
inline bool check(U q){
    for(auto&t:split){
        U k=q*t.inv;
        if(k>t.limit)continue;
        if(t.p!=3){k*=t.inv;if(k>t.limit)return false;}
        do{q=k;k*=t.inv;}while(k<=t.limit);
    }
    return match(q);
}
void init(){
    unsigned sf=0,cf=0;
    for(int p=5;sf<K||cf<M;p+=2){
        bool prime=1;for(int i=3;i*i<=p;i+=2)if(p%i==0)prime=false;
        if(!prime)continue;
        assert(p<256);
        test.emplace_back(p);sf++;cf+=p%3==1;
    }
    int cutoff=test.back().p;
    vector<unsigned char> nonprime(B);
    for(int p=2;p<B;p++)if(!nonprime[p]){
        if(U(p)*p<B)for(int i=p*p;i<B;i+=p)nonprime[i]=1;
        bool ok=p%11==1||p%11==3||p%11==4||p%11==5||p%11==9;
        if(ok&&p<=cutoff)split.emplace_back(p);
        if(!ok||p<=cutoff)for(int i=p;i<B;i+=p)sieve[i]=1;
    }
    int n=0;
    for(U a=1;a<B;a+=2)if(!sieve[a]){
        n++;
        int i=code(a)%(1<<K), j=code(a*a)>>K;
        auto add=[&](unsigned&x,unsigned p,auto&h){
            if(!x){x=a;return;}
            if(x!=~0U)h[p].push_back(x);
            h[p].push_back(a);x=~0U;
        };
        add(sv[i],i,vs);add(cu[j],j,us);
    }
    assert(test.size()==32&&test.back().p==139);
    cout<<"cutoff "<<cutoff<<" candidates "<<n<<endl;
}
constexpr W Mask=(W(1)<<K)-1;
constexpr int D=16;
using Block=array<unsigned,D>;
vector<W> packs[D];
int mods[D];
unsigned bits[4][1<<(K-5)],trit[(pw3(M)+31)>>5];
int cv[3][6561],ch[3][2187];
unsigned mx;
void grouped_init(){
    assert(test.size()==2*D);
    for(unsigned i=0;i<(1<<K);i++)if(sv[i]){
        if(sv[i]==~0U) for(int v:vs[i])bits[(v&7)/2][i>>5]|=1u<<(i&31);
        else bits[(sv[i]&7)/2][i>>5]|=1u<<(i&31);
    }
    for(unsigned i=0;i<pw3(M);i++)if(cu[i])trit[i>>5]|=1u<<(i&31);
    unsigned powers[2*D]={},t=0;
    for(int i=0;i<2*D;i++)if(test[i].p%3==1)powers[i]=pw3(M-1-t++);
    assert(t==M);
    mx=code(3)&Mask;
    for(int h=0;h<3;h++){
        for(int x=0;x<6561;x++){
            int r=x,k=code(3)>>K,z=0;
            for(int j=0;j<8;j++){
                z+=((r%3+6-(k%3)*h)%3)*pw3(j);
                r/=3;k/=3;
            }
            cv[h][x]=z;
        }
        for(int x=0;x<2187;x++){
            int r=x,k=(code(3)>>K)/6561,z=0;
            for(int j=0;j<7;j++){
                z+=((r%3+6-(k%3)*h)%3)*pw3(j);
                r/=3;k/=3;
            }
            ch[h][x]=z*6561;
        }
    }
    for(int i=0;i<D;i++){
        int j=2*D-i-1,m=mods[i]=test[i].p*test[j].p;
        auto&v=packs[i];v.resize(2*m);
        for(int a=0;a<2*m;a++)for(int z:{i,j}){
            auto&t=test[z];
            int r=a%t.p;
            if(!r){v[a]|=1ULL<<(48+i);continue;}
            if(z<K)v[a]|=W(t.sf[r])<<(K-1-z);
            if(powers[z])v[a]+=W(t.cf[r]*powers[z])<<K;
        }
    }
}
struct Pieces{
    int mod81;
    Block b;
    Pieces(U c){
        for(int i=0;i<D;i++)b[i]=c%mods[i];
        mod81=c%81;
    }
};
struct Cursor{
    W* ptr[D];
    int mod81;
    Cursor(U a){
        for(int i=0;i<D;i++)ptr[i]=packs[i].data()+a%mods[i];
        mod81=a%81;
    }
    inline W lookup(const Pieces&x)const{
        W v=0;
        #pragma GCC unroll 16
        for(int i=0;i<D;i++)v+=ptr[i][x.b[i]];
        return v;
    }
};
unsigned char ex[162];U powInv[4];
inline bool bitcheck(U q,W v,int e){
    if(v>>48){
        int h=__builtin_ctzll(v>>48);
        for(int k:{h,2*D-1-h}){
            auto&t=test[k];
            if(q*t.inv<=t.limit){
                if(q*t.inv*t.inv>t.limit)return false;
                int p=t.p%11;
                if(!(p==1||p==3||p==4||p==5||p==9))return false;
                return check(q);
            }
        }
        abort();
    }
    if(e>=4)return check(q);
    int a=(v&Mask)^(e&1?mx:0);
    U reduced=q;
    if(e)reduced*=powInv[e];
    if((bits[(reduced&7)/2][a>>5]>>(a&31))&1){
        U v=sv[a];
        if(v==~0U)return check(q);
        v=v*v*v;
        if(reduced%v==0&&perfect(reduced/v,2))return true;
    }
    int c=v>>K;
    if(e&&e!=3)c=cv[e][c%6561]+ch[e][c/6561];
    if((trit[c>>5]>>(c&31))&1){
        U u=cu[c];
        if(u==~0U)return check(q);
        u=u*u;
        if(reduced%u==0&&perfect(reduced/u,3))return true;
    }
    return false;
}
struct Job {int i,j,k;W low,high;int l,h;};
bool sf(int n){for(int i=2;i*i<=n;i++)if(n%(i*i)==0)return false;return true;}
int main(int argc,char**argv){
    init();grouped_init();
    powInv[0]=1;
    assert(split.front().p==3);
    for(int i=1;i<=3;i++)powInv[i]=powInv[i-1]*split.front().inv;
    for(int j=0;j<162;j++){
        int a=j;
        while(a%3==0&&ex[j]<4){a/=3;ex[j]++;}
    }
    vector<Job> jobs;
    Job f;
    while(cin>>f.i>>f.j>>f.k>>f.low>>f.high>>f.l>>f.h)if(argc<2||(atoi(argv[1])<=f.i&&f.i<atoi(argv[2])))jobs.push_back(f);
    vector<array<W,4>> data(jobs.size());
    #pragma omp parallel for schedule(dynamic,1)
    for(int i=0;i<(int)jobs.size();i++){
        auto [b,j,k,lo,hi,l,h]=jobs[i];auto&t=data[i];
        assert(hi<=1ULL<<32&&l>=47000&&h<=52000);
        vector<pair<U,Pieces>> vals[27];
        for(int y=l;y<h;y++)if(gcd(66,y)==1&&sf(y)){
            U q=U(y)*y*y;U C=19487171*q*q;
            assert(C%36==11);
            for(int a=0;a<27;a++)if((a+C)%27==9||(a+C)%27==0)vals[a].emplace_back((C+25)/36,(C+25)/36);
            ++t[0];
        }
        for(W x=lo|1;x<hi;x+=2)if((x%9==2||x%9==7)&&x%11){
            U a=U(x)*x*x*x;
            assert(a%36==25);
            auto&v=vals[a%27];
            ++t[1];t[2]+=v.size();
            U b=(a-25)/36;
            Cursor cur(b);
            for(const auto&[c,pc]:v){
                bool ok=bitcheck(b+c,cur.lookup(pc),ex[cur.mod81+pc.mod81]);
#ifdef CROSS
                if(!ok&&check(b+c))for(auto &t:test){
                    int p=t.p%11;
                    if(!(p==1||p==3||p==4||p==5||p==9)&&(b+c)%t.p==0)goto accepted;
                }
                assert(ok==check(b+c));
                accepted:;
#endif
                if(ok)++t[3];
            }
        }
    }
    W total=0,found=0;
    for(int i=0;i<jobs.size();i++){
        auto [n,x,p,s]=data[i];cout<<jobs[i].i<<" "<<n<<" "<<x<<" "<<p<<" "<<s<<'\n';total+=p;found+=s;
    }
    cout<<"total "<<total<<" "<<found<<endl;assert(found==0);
    return 0;
}
