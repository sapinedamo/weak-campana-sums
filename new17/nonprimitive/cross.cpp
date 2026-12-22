// Independent nonprimitive difference search on the pure domains.
// One CPU thread. The included R17 six-full code supplies the powerful predicate.
#define main unused_six_main
#include "../six/run7.cpp"
#undef main
#ifdef NDEBUG
#error assertions are required
#endif

using I=uint32_t;
struct Row{
    I tag,y,p,ex,l,h,h3,s,t,t3;
};
constexpr I segment=65536;
static unsigned char live[segment];
struct Local {
    I p,pp,inv;
    vector<vector<I>> root;
    Local(I q):p(q),pp(q*q),inv((pp+1)/2),root(pp){
        for(I z=1;z<pp;z++)if(z%p){
            I v=z*z%pp;
            root[v*v%pp].push_back(z);
        }
    }
};
vector<Local> locals;
inline U fourth(U v){v*=v;return v*v;}
inline U seventh(U v){return fourth(v)*v*v*v;}
string digits(U n){
    string s;
    do{s.push_back(char('0'+n%10));n/=10;}while(n);
    reverse(s.begin(),s.end());return s;
}
void initialize(){
    for(I q=3;q<=127;q+=2){
        bool prime=true;
        for(I i=3;i*i<=q;i+=2)if(!(q%i))prime=false;
        if(prime){trial.emplace_back(q);locals.emplace_back(q);}
    }
    assert(trial.size()==30);
    a0.init();a1.init();a2.init();a3.init();a4.init();a5.init();a6.init();
    a7.init();a8.init();a9.init();a10.init();a11.init();a12.init();a13.init();
    I rough=0;
    for(I v=1;v<(1u<<20);v+=2){
        bool allowed=true;
        for(auto& t:locals)if(v%t.p==0){allowed=false;break;}
        if(!allowed)continue;
        auto [a,b]=key(v);
        assert(probe(v)==(W(a)+(W(b)<<21)));
        unsigned c=key(U(v)*v).second;
        pres[a>>3]|=1<<(a&7); prec[c>>3]|=1<<(c&7);
        sv[a].push_back(v);su[c].push_back(v);++rough;
    }
    cout<<"rough "<<rough<<endl;
    assert(powerful(4)&&powerful(U(4)*131*131*137*137*137));
    mt19937_64 rng(2471701);
    for(int j=0;j<8000;++j){
        U a=1+rng()%400000,b=1+rng()%400000;
        while(a%131==0)++a;
        while(b%131==0)++b;
        U k=4*a*a*b*b*b;
        assert(k<(U(1)<<100) && powerful(k) && original(k));
        while(k*131>=(U(1)<<100)){
            a=(a+1)/2;b=(b+1)/2;
            while(a%131==0)++a;
            while(b%131==0)++b;
            k=4*a*a*b*b*b;
        }
        assert(!powerful(k*131) && !original(k*131));
    }
    cout<<"controls 8000 8000"<<endl;
}
inline I first_index(I start,I residue,I modulus){
    return (W(residue+modulus-start%modulus)*((modulus+1)/2))%modulus;
}
struct Ledger {W rows=0,odd=0,pass=0,hits=0;};
void scan(const Row&r,Ledger& ledger){
    assert(r.p>127 && r.y%r.p==0 && (r.y/r.p)%r.p);
    assert(r.ex==1||(r.ex<r.p&&r.ex>127&&r.y%r.ex==0));
    assert(r.s==(W(r.l)+r.p-1)/r.p && r.t==(W(r.h)+r.p-1)/r.p && r.t3==(W(r.h3)+r.p-1)/r.p);
    U d=U(r.p)*r.p*r.p*seventh(r.y/r.p);
    assert(fourth(r.s)>d && fourth(r.t-1)-d<(U(1)<<100));
    ++ledger.rows;
    for(I start=r.s|1;start<r.t;start+=2*segment){
        I n=min(segment,(r.t-start+1)/2);
        ledger.odd+=n;
        memset(live,1,n);
        if(r.ex>1)for(I i=first_index(start,0,r.ex);i<n;i+=r.ex)live[i]=0;
        if(r.t3<r.t){
            I i=first_index(start,0,3);
            if(start+2*i<r.t3)i+=3*((r.t3-start-2*i+5)/6);
            for(;i<n;i+=3)live[i]=0;
        }
        for(auto& loc:locals){
            I q=loc.p,pp=loc.pp;
            I step=r.y%q==0?q:pp;
            for(I i=first_index(start,0,step);i<n;i+=step)live[i]=0;
            if(step==q)continue;
            I target=d%pp;
            for(I u:loc.root[target]){
                // Reject every lift of this root modulo q except its unique
                // fourth-power solution modulo q^2.
                I keep=first_index(start,u,pp);
                int gap=keep/q;
                for(I i=keep%q;i<n;i+=q){
                    if(gap-- > 0)live[i]=0;
                    else gap=q-1;
                }
            }
        }
        for(I j=0;j<n;++j)if(live[j]){
            ++ledger.pass;
            I z=start+2*j;
            U K=fourth(z)-d;
            if(!powerful(K))continue;
            W x=W(z)*r.p;
            U A=fourth(x),C=seventh(r.y),J=A-C;
            assert(A>C && J==fourth(r.p)*K && original(K) && gcd128(A,C)>1);
            assert(x>=r.l && x<r.h && (x%3||x<r.h3));
            cout<<"hit "<<r.tag<<" "<<r.y<<" "<<r.p<<" "<<z<<" "<<x<<" "<<digits(K)<<" "<<digits(J)
                <<" "<<digits(gcd128(A,C))<<endl;
            ++ledger.hits;
        }
    }
}
int main(int argc,char**argv){
    initialize();
    map<I,vector<Row>> domains;
    string s;getline(cin,s);
    assert(s=="tag,y,p,exclude,x_start,x_stop,x_stop3,z_start,z_stop,z_stop3");
    while(getline(cin,s)){
        replace(s.begin(),s.end(),',',' ');
        istringstream is(s);Row r{};
        assert(is>>r.tag>>r.y>>r.p>>r.ex>>r.l>>r.h>>r.h3>>r.s>>r.t>>r.t3);
        domains[r.tag].push_back(r);
    }
    assert(domains.size()==26);
    vector<I> requested;
    for(int i=1;i<argc;++i)requested.push_back(atoi(argv[i]));
    if(requested.empty()){
        requested.push_back(110);
        for(I i=118;i>=93;--i)if(i!=110)requested.push_back(i);
    }
    for(I tag:requested){
        auto &rows=domains.at(tag);
        Ledger ledger;
        for(auto&r:rows)scan(r,ledger);
        cout<<"complete "<<tag<<" "<<ledger.rows<<" "<<ledger.odd<<" "<<ledger.pass<<" "<<ledger.hits<<endl;
    }
}
