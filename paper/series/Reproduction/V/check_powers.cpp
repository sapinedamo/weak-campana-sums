// Independent checks accompanying Paper V. GCC/Clang, C++17 and unsigned 128-bit integers.
// The wide character sieve is not replayed. The CRT and derivative searches are.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
#include <cmath>
#include <array>
#include <map>
using namespace std;
using u=uint64_t;
using U=__uint128_t;
using I=__int128_t;
vector<u> primes;
U gcd128(U x,U y){while(y){U r=x%y;x=y;y=r;}return x;}
U powi(U x,int e){U r=1;while(e--) r*=x;return r;}
bool perfect(U x,int n){
    // Floating point supplies a starting value only. Both corrections are exact.
    u k= n==2?sqrtl((long double)x):cbrtl((long double)x);
    while(powi(k,n)>x)--k;
    while(powi(k+1,n)<=x)++k;
    return powi(k,n)==x;
}
bool powerful(U v){
    for(u p:primes){
        if(powi(p,5)>v)break;
        if(v%p)continue;
        v/=p;if(v%p)return false;
        do v/=p; while(v%p==0);
    }
    return perfect(v,2)||perfect(v,3);
}
vector<u> linear(int B){
    u N=u(1)<<B;
    vector<u>d;
    for(u f:{1,5})for(u b=1;f*b*b*b<2*N-1;++b)
        for(u a=1;f*a*a*b*b*b<2*N-1;++a)d.push_back(f*a*a*b*b*b);
    sort(d.begin(),d.end()); d.erase(unique(d.begin(),d.end()),d.end());
    u pos=0,neg=0;
    for(u z:d){u l=z/2+1;pos+=(min(z,N)-l);neg+=(N-min(z+1,N));}
    cout<<"B="<<B<<" d="<<d.size()<<" positive="<<pos<<" negative="<<neg<<" total="<<pos+neg<<endl;
    if(B<=8)for(u x=2;x<N;++x)for(u y=1;y<x;++y)if(gcd(x,y)==1)
        for(int s:{-1,1})assert(!powerful(powi(x,5)+s*powi(y,5)));
    return d;
}
u powmod(u a,u b,u m){u r=1;for(;b;b>>=1,a=U(a)*a%m)if(b&1)r=U(r)*a%m;return r;}
u inv(u a,u m){I x=0,y=1;u r=m,s=a%m;while(s){u q=r/s;r-=q*s;swap(r,s);x-=q*y;swap(x,y);}assert(r==1);return (x+m)%m;}
void crt(int B,int H){
    auto d=linear(B);
    u N=u(1)<<B,L=u(1)<<H;
    map<u,vector<u>> m;
    m[1]={0};
    // Descending q in the existing map prevents repeated factors.
    for(u p:primes){
        if(p>=L)break;
        if(p%5!=1)continue;
        u t=1;
        for(u a=2;t==1;++a)t=powmod(a,(p-1)/5,p);
        u P=p*p*p;t=powmod(t,p*p,P);assert(t!=1&&powmod(t,5,P)==1);
        array<u,4> roots;
        for(int i=0;i<4;++i){u v=powmod(t,i+1,P);roots[i]=U(v)*inv(v-1,P)%P;}
        auto it=m.lower_bound((L-1)/p+1);
        while(it!=m.begin()){
            --it;u q=it->first,Q=q*q*q;
            for(u a:it->second)for(u b:roots){
                u r=a+Q*(u(U((b+P-a%P)%P)*inv(Q,P)%P));
                m[p*q].push_back(r);
            }
        }
    }
    u qs=0,rs=0,tests=0,sq=0,prim=0;
    for(auto&[q,w]:m){
        if(q<211)continue;
        qs++;rs+=w.size();u Q=q*q*q;
        for(u a:w) for(u z:d){
            u x=U(z)*a%Q;
            if(x<=z/2)x+=((z/2-x)/Q+1)*Q;
            for(;x<N;x+=Q)if(x!=z){
                tests++;
                I r=I(x)*(I(x)-z),D=powi(z,4)+5*r*(r+I(z)*z);
                U c=U(Q)*(z%5?1:5);
                assert(D>0&&D%c==0);
                if(perfect(D/c,2)){++sq;prim+=gcd(x,z)==1;}
            }
        }
    }
    cout<<"q<2^"<<H<<" q="<<qs<<" residues="<<rs<<" tests="<<tests<<" squares="<<sq<<" primitive="<<prim<<endl;
    assert(!prim);
}
vector<U> monoid{1};
void full(vector<U>& v,U L,int mode,int start=0,U x=1){
    v.push_back(x);
    for(int i=start;i<int(primes.size());++i){
        u p=primes[i],lo=mode==0?6:(mode==1?(p==2?4:p==5?5:6):p<=5?p:6);
        U z=powi(p,lo);
        if(z>(L-1)/x)break;
        for(u e=lo;z<=(L-1)/x;z*=p,++e)
            if(e>=6||e%p==0)full(v,L,mode,i+1,x*z);
    }
}
void derivative(){
    U L=U(1)<<93,H=U(1)<<76;
    for(u p:primes){
        if(p>=23)break;
        U gen=powi(p,p);
        int n=monoid.size();
        for(int j=0;j<n;++j)for(U t=monoid[j];t<=(L-1)/gen;)monoid.push_back(t*=gen);
    }
    vector<U> other;full(other,H,2);
    for(int c:{1,2}){
        const auto &v=(c==1?monoid:other);u count=0,signs=0,hits=0;
        for(U a:monoid){
            if(c==1 ? a>=H&&!(a%27==0&&a%81!=0):a>=H||a%2==0||a%3==0)continue;
            ++count;
            for(U b:v)if(a>b&&gcd128(a,b)==1){
                signs+=2;hits+=powerful(a+b)+powerful(a-b);
            }
        }
        cout<<"derivative case="<<c<<" active="<<count<<" inactive="<<v.size()<<" signs="<<signs<<" hits="<<hits<<endl;assert(!hits);
    }
    for(int mode:{0,1,2}){
        vector<U> v;full(v,U(1)<<72,mode);
        cout<<"order-six list="<<mode<<" count="<<v.size()<<endl;
    }
}
void higher();
int main(){
    vector<bool>s(1<<20,true);s[0]=s[1]=false;
    for(u j=2;j<s.size();++j)if(s[j]){
        primes.push_back(j);for(u t=j*j;t<s.size();t+=j)s[t]=false;
    }
    // Rebuild the support list from the entire interval.
    fill(s.begin(),s.end(),true);s[0]=false;
    for(u p:primes)if(p%5!=1)for(u i=p;i<s.size();i+=p)s[i]=false;
    cout<<"support sizes "<<count(s.begin(),s.begin()+(1<<19),true)<<" "<<count(s.begin(),s.end(),true)<<endl;
    for(int B:{7,8,23,24})linear(B);
    derivative();higher();
    crt(27,17);crt(24,19);
}

// For every m >= 6, the larger base is >= 2, and a^m < 2^67 entails m <= 66.
// Exhaust just these exact powers below a common conservative height cutoff.
void higher(){
    const U lim=U(1)<<67;
    u pairs=0,hits=0;
    for(int m=6;m<=66;m++){
        vector<U> powers{0};
        for(u a=1;;++a){
            U t=1;
            for(int j=0;j<m&&t<lim;++j)t*=a;
            if(t>=lim)break;
            powers.push_back(t);
            for(u b=1;b<a;++b)if(gcd(a,b)==1){
                pairs++; hits+=powerful(t+powers[b])+powerful(t-powers[b]);
            }
        }
        cout<<"m="<<m<<" largest="<<powers.size()-1<<" total pairs so far="<<pairs<<" hits="<<hits<<endl;
    }
    assert(!hits);
}
