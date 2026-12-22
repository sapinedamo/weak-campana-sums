// Reuse the R17 character tables and all their independent arithmetic controls.
#define main prepare
#define CONTROL
#include "shape.cpp"
#undef main
#include <omp.h>

vector<U> entries[2], powers[2];
U bound;
void generate(unsigned index,U a){
    powers[(a>>1)&1].push_back(a);
    for(unsigned j=index;j<primes.size();j++){
        U p=primes[j],x=p*p*p*p;
        if(x>(bound-1)/a)break;
        for(x*=a;x<bound;x*=p)generate(j+1,x);
    }
}

struct Metrics{
    W rows=0,live=0,test=0,both=0,prim=0;
    void merge(const Metrics& x){
        rows+=x.rows;live+=x.live;test+=x.test;both+=x.both;prim+=x.prim;
    }
};


// Translate the characters of z=(C-A)/4 to those of its odd part
// without dividing either entry. For the cube list precompute the
// translated tables directly, including the two extra characters.
unsigned char cubes[3][597872];
unsigned oddbase[3][4782969],sig2;
int ku(W v){return int(((v&low41)>>21)+(v>>41)*531441);}
void tables(){
    sig2=probe(2)&mask;
    for(const auto& list:su)for(U a:list)for(int i=0;i<3;i++){
        W c=probe((a*a)<<i);assert(!(c>>45));int k=ku(c);
        assert(k>=0&&k<4782969);
        cubes[i][k>>3]|=1u<<(k&7);
        add_index(oddbase[i][k],unsigned(a));
    }
}
// If a character class has one representative, also require divisibility.
inline bool quick(U z,W k){
    if(k>>45)return fallback(z,k>>45);
    int b=__builtin_ctzll(W(z)?W(z):W(z>>64))+(W(z)?0:64);
    int a=int(k&mask)^(b%2?sig2:0);
    int i=b%3,t=ku(k);
    unsigned v=vquick[a];
    if(v && ((vmap[(W(z>>b)&7)>>1][a>>3]>>(a&7))&1) &&
       (v==~0U||z%v==0))return original(z<<2);
    if((cubes[i][t>>3]>>(t&7))&1){
        unsigned u=oddbase[i][t];
        if(u==~0U||z%u==0)return original(z<<2);
    }
    return false;
}
void controls(){
    mt19937_64 gen(180624);
    for(int i=0;i<25000;++i){
        U u=(gen()%50000)|1,v=(gen()%50000)|1;
        U z=u*u*v*v*v;
        while(z>=lim){u=(u>>1)|1;v=(v>>1)|1;z=u*u*v*v*v;}
        int exp=gen()%96;
        while(exp>0&&z>(lim-1)>>exp)--exp;
        z<<=exp;
        U a=gen();
        Cursor c;c.negate(a);Pieces d;d.init(z+a);
        assert(c.get(d)==probe(z)&&quick(z,c.get(d)));
        U y=U(1)+(((U(gen())<<64)+gen())%(lim-1));
        assert(quick(y,probe(y))==original(4*y));
    }
    cout<<"Quick controls 25000 planted and 25000 direct comparisons"<<endl;
}
const int sz=8;
constexpr int small[]={3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,97,103,109,127};
constexpr int cnt=sizeof(small)/sizeof(int);

Metrics run(vector<U> const &C, const vector<U> &A,int low,int high,bool forced){
    vector<vector<W>> forbid(cnt);
    for(int r=0;r<cnt;r++){
        int p=small[r],m=p*p;
        forbid[r].resize(m*sz);
        for(int j=0;j<int(C.size());j++){
            int k=C[j]%m;
            for(int a=k%p;a<m;a+=p)
                if(!a || a!=k)forbid[r][a*sz+j/64]|=1ull<<(j%64);
        }
    }
    vector<Pieces> parts(C.size());

    for(unsigned i=0;i<C.size();++i)parts[i].init(C[i]>>2);
    Metrics total;
    int l=0,h=0;
    for(int i=low;i<high;i++){
        U a;
        if(forced){U x=2*U(i)+1;a=x*x*x*x;}
        else a=A[i];
        if(a>=C.back())break;
        while(l<int(C.size())&&C[l]<=a)++l;
        if(forced)while(h<int(C.size())&&C[h]<3*a)++h;
        else h=C.size();
        if(l>=h)continue;
        total.rows++;total.live+=h-l;
        W bad[sz]={};
        #pragma GCC unroll 26
        for(int r=0;r<cnt;r++){
            auto v=forbid[r].data()+int(a%(small[r]*small[r]))*sz;
            for(int j=0;j<sz;j++)bad[j]|=v[j];
        }
        Cursor begin;begin.negate(a>>2);
        for(int j=l/64;j<=(h-1)/64;j++){
            W bits=~bad[j];
            if(j==l/64)bits&=~W(0)<<(l%64);
            if(j==(h-1)/64)bits&=~W(0)>>(63-((h-1)%64));
            while(bits){
                int k=64*j+__builtin_ctzll(bits);bits&=bits-1;
                ++total.test;
                U c=C[k],delta=c-a;
                if(!quick(delta>>2,begin.get(parts[k])))continue;
                assert(original(delta));
                ++total.both;
                if(gcd128(a,c)==1)++total.prim;
            }
        }
    }
    return total;
}
int main(int argc,char**argv){
    assert(argc==2);
    int floor=atoi(argv[1]);
    bool forced=floor==0;
    assert(forced||(floor>=86&&floor<92));
    assert(TOP>=(forced?104:floor-1));
    prepare(0,nullptr);tables();controls();
    U cap=U(1)<<floor;
    bound=cap*2;
    string str;
    while(cin>>str){
        U c=0;
        for(char x:str)c=c*10+x-'0';
        if(!forced&&(c<cap||c>=bound))continue;
        assert((c&1)&&c<(U(1)<<106));
        if(forced)assert((c&3)==1);
        entries[(c>>1)&1].push_back(c);
    }
    if(!forced){
        assert(bound<=U(M)*M*M*M*M&&primes[0]==2);
#ifdef TAIL
        // For H+1 <= 92, a prime p >= 2^22 can only occur as A=p^4.
        assert(floor<=91 && U(M)*M*M*M*81>bound && U(M)*M*M*M*M>bound);
        vector<bool> composite(2*M);
        for(int p:primes){
            if(p*p>=2*M)break;
            for(int i=p*p;i<2*M;i+=p)composite[i]=true;
        }
        for(unsigned v=M+1;v<2*M;v+=2){
            U a=U(v)*v*v*v;
            if(a>=bound)break;
            if(!composite[v])powers[0].push_back(a);
        }
#else
        generate(1,1);
#endif
    }
    cout<<"mode "<<floor<<endl;
    Metrics total;
    for(int b=0;b<2;++b){
        auto &e=entries[b],&p=powers[b];
        if(!e.size())continue;
        assert(is_sorted(e.begin(),e.end()));
        sort(p.begin(),p.end());
        cout<<"class "<<b*2+1<<" entries "<<e.size()<<" fourth-full "<<p.size()<<endl;
        vector<array<int,4>> jobs;
        for(int i=0;i<int(e.size());i+=64*sz){
            int j=min((int)e.size(),i+64*sz);
            int low=0,high=p.size();
            if(forced){
                auto fourth=[](int n){U t=2*n+1;return t*t*t*t;};
                low=pow((double)e[i]/3,.25)/2;
                high=pow((double)e[j-1],.25)/2;
                while(low>0&&3*fourth(low-1)>e[i])--low;
                while(fourth(high)<e[j-1])++high;
            }
            for(int a=low;a<high;a+=1000000)jobs.push_back({i,j,a,min(a+1000000,high)});
        }
        vector<Metrics> report(jobs.size());
        #pragma omp parallel for schedule(dynamic,1)
        for(unsigned u=0;u<jobs.size();++u){
            auto [i,j,a,d]=jobs[u];
            vector<U> block(e.begin()+i,e.begin()+j);
            report[u]=run(block,p,a,d,forced);
        }
        Metrics cur;for(auto &m:report)cur.merge(m);
        cout<<"pairs "<<cur.live<<" tested "<<cur.test<<" powerful "<<cur.both<<" primitive "<<cur.prim<<endl;
        total.merge(cur);
    }
    cout<<"total "<<total.live<<" "<<total.test<<" "<<total.both<<" "<<total.prim<<endl;
    assert(total.prim==0&&total.live);
}
