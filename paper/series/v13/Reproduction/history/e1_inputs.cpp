// Reconstruct the input streams of the signed-output tests in Appendix E.
// GNU C++17 with unsigned 128-bit integers, little endian, raw stdout.
// Usage: e1_inputs ROW > test.bin    or    python3 e1_inputs.py
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>
#include <utility>
using namespace std;
using Z = __uint128_t;
using U = uint64_t;
using P = uint32_t;
struct __attribute__((packed)) Entry { Z x; U mask; };
static_assert(sizeof(Entry)==24 && __BYTE_ORDER__==__ORDER_LITTLE_ENDIAN__);
constexpr Z b(int r){return Z(1)<<r;}
constexpr P N=1u<<24;
static P factor[N];
static U small[N];
vector<P> primes;
void init(){
    for(P p=2;p<N;p++) if(!factor[p]){
        if(primes.size()<64)
            for(P j=p;j<N;j+=p)small[j]|=U(1)<<primes.size();
        primes.push_back(p);
        if(U(p)*p<N)
            for(P j=p*p;j<N;j+=p)factor[j]=p;
    }
}
// Lower binary log, six fractional digits. Repeated squaring truncates
// the positive significand down to 32 fractional bits at each step.
int lower64(Z x){
    assert(x);
    int e=0;
    for(Z y=x;y>1;y/=2) ++e;
    Z a=e>32 ? x>>(e-32) : x<<(32-e);
    for(int j=0;j<6;j++){
        a=a*a/b(32); e*=2;
        if(a>=b(33)){a/=2; ++e;}
    }
    return e;
}
enum Filter {NONE, X5, Y5, A4, PURE6, SIX6, TWIST6};
struct List {
    int k;
    Z lo,hi;
    int mind=0,maxd=100;
    Filter flag=NONE;
};
vector<pair<P,int>> extra;
// Merge the prime exponents in u^k and in the squarefree factors.
long long charge(P u, int k){
    long long value=0;
    auto add=[&](P p,int e){
        if(k==5) {
            int cost=e==5?0:e==6?(p==3?6800:2254):3599;
            value+=cost*e*lower64(p);
        } else {
            if(p==3)value+=64*(e==4?20000:e==5?54000:143600);
            else if(e>4)value+=(e==5?6300:9100)*e*lower64(p);
        }
    };
    for(auto pe:extra){
        P p=pe.first;
        int e=pe.second;
        for(;u%p==0;u/=p)e+=k;
        add(p,e);
    }
    while(u>1){
        P p=factor[u]?factor[u]:u;
        int e=0;
        for(;u%p==0;u/=p)e+=k;
        add(p,e);
    }
    return value;
}
bool keep(Filter kind,Z x,P u){
    if(kind==A4) return 103650LL*lower64(x)+charge(u,4)<10056200LL*64;
    if(kind!=X5 && kind!=Y5)return true;
    if(kind==X5 && extra.empty())return false;
    const int logs=lower64(x)+lower64(x>=b(90)?x/6:b(90));
    return 12644LL*logs+charge(u,5)+(kind==Y5?30000*64:0)<2443700LL*64;
}
Z power(P p,int k){
    Z t=1;
    for(int j=0;j<k;j++)t*=p;
    return t;
}
// x=2^d u^k prod p^{k+i_p} with 1 <= i_p < k. All p are
// distinct and odd. They may divide the odd integer u.
void visit(const List &q, Z base, P start, U mask, vector<Entry>& rows){
    const Z top=(q.hi-1)/base, bot=(q.lo-1)/base;
    for(P u=1;;u+=2){
        assert(u<N);
        Z t=power(u,q.k);
        if(t>top)break;
        if(t>bot && keep(q.flag,base*t,u))rows.push_back({base*t,mask|small[u]});
    }
    for(P j=start;j<primes.size();j++){
        P p=primes[j];
        Z t=power(p,q.k+1);
        if(t>top)break;
        for(int e=q.k+1;e<2*q.k && t<=top;e++,t*=p){
            extra.emplace_back(p,e);
            visit(q,base*t,j+1,mask|small[p],rows);
            extra.pop_back();
        }
    }
}
vector<Entry> build(const List &q){
    vector<Entry> v;
    if(q.flag==PURE6 || q.flag==SIX6 || q.flag==TWIST6){
        for(P u=1;power(u,6)<q.hi;u+=2){
            if(q.flag!=PURE6 && u%3==0)continue;
            Z x=power(u,6);
            if(x>=q.lo)v.push_back({x,0});
            if(q.flag==TWIST6 && u%5==0 && 5*x>=q.lo && 5*x<b(96))v.push_back({5*x,0});
        }
    } else {
        for(int d=q.mind;d<=q.maxd && b(d)<q.hi;d++){
            if(d && d<q.k)continue;
            visit(q,b(d),1,d>0,v);
        }
    }
    sort(v.begin(),v.end(),[](auto a,auto c){return a.x<c.x;});
    for(size_t i=1;i<v.size();i++)assert(v[i-1].x<v[i].x);
    return v;
}
struct Case {string name;List a,c;int out;};
const Case jobs[]={
    {"control",{4,1,b(33)},{5,1,b(33)},34},
    {"9-46",{4,1,b(80)},{6,1,b(80)},81},
    {"9-55",{5,1,b(85)},{5,1,b(85)},86},
    {"10-1",{4,b(80),b(82)},{6,1,b(82)},83},
    {"10-2",{4,1,b(80)},{6,b(80),b(82)},83},
    {"10-3",{5,1,b(86)},{5,1,b(86)},87},
    {"10-7",{4,1,b(85),0,0},{6,b(82),b(85),7,7},86},
    {"10-8",{4,1,b(89),0,0},{6,b(85),b(89),7,7},90},
    {"11-1",{4,1,b(84)},{6,b(82),b(84),0,0},85},
    {"11-2",{5,b(86),b(88)},{5,b(86)/6+1,b(88)},89},
    {"11-3",{5,b(88),b(90)},{5,b(88)/6+1,b(90)},91},
    {"11-5",{4,b(82),b(83)},{6,1,b(83)},84},
    {"11-6",{4,1,b(83)},{6,b(82),b(83),6},84},
    {"11-7",{5,b(86),b(87)},{5,1,b(87)},88},
    {"11-8",{4,1,b(86)},{6,b(84),b(86),0,0},87},
    {"11-10",{4,1,b(86),4},{6,b(86),b(88),0,0,PURE6},89},
    {"11-11",{4,b(83),b(86),0,0},{6,1,b(78),9,9},87},
    {"12-1",{5,b(90)/6+1,b(97),0,0,X5},{5,b(90)/6+1,b(97),0,0,Y5},97},
    {"12-3",{4,1,b(90),5,5},{6,b(86),b(90),0,0},90},
    {"12-4",{5,b(90)/6,b(93),5,5},{5,b(90)/6,b(93),0,0},93},
    {"12-5",{4,1,b(92),5,5},{6,b(90),b(92),0,0},92},
    {"12-6",{4,1,b(94),5,5},{6,b(92),b(94),0,0},94},
    {"12-13",{4,1,b(98),5,5,A4},{6,b(94),b(99),0,0,TWIST6},99}
};
template<class T> void write_items(const T* p,size_t n){
    if(fwrite(p,sizeof(T),n,stdout)!=n)abort();
}
int main(int argc,char**argv){
    if(argc!=2)return 2;
    init();
    for(const auto &task:jobs)if(argv[1]==task.name){
        auto a=build(task.a), c=build(task.c);
        size_t n=3;
        while(power(primes.at(n),5)<b(task.out))n++;
        const U header[3]={a.size(),c.size(),n-3};
        write_items(header,3);
        write_items(a.data(),a.size());
        write_items(c.data(),c.size());
        write_items(primes.data()+3,n-3);
        return fflush(stdout);
    }
    return 2;
}
