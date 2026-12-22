// Independent exact replay for Paper II. g++ -O3 -std=c++17 spacing.cpp -o spacing
// The enumeration includes the unit. All tests use unsigned 128-bit arithmetic.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using u128 = unsigned __int128;
using u64 = std::uint64_t;
using std::vector;
constexpr unsigned LIM=1u<<17;
static vector<unsigned> primes;
struct Screen{
    unsigned mod;
    vector<unsigned short> possible;
    explicit Screen(unsigned m) : mod(m), possible(m,0){
        for(unsigned i=0;i<m;++i){
            unsigned v=1;
            for(int e=1;e<=8;++e){
                v=v*i%m;
                if(e>=4)possible[v]|=1u<<e;
            }
        }
    }
};
static vector<Screen> filters;
static bool full(u128 value,int k) {
    for(unsigned p:primes) {
        if(p>4096) break;
        if(value%p) continue;
        int e=0;
        do {value/=p; ++e;} while(value%p==0);
        if(e<k)return false;
        if(value==1)return true;
    }
    // At most eight prime factors with multiplicity remain (>4096 each).
    // For k>=4, the remaining integer must be an exact e-th power, k<=e<=8.
    unsigned mask=512u-(1u<<k);
    for(const auto &s:filters){
        mask &= s.possible[value%s.mod];
        if(!mask)return false;
    }
    for(int e=k;e<=8;++e)if((mask>>e)&1){
        u64 lo=1,hi=1ull<<((102+e-1)/e);
        while(lo<=hi){
            u64 mid=(lo+hi)/2;
            u128 v=1;
            for(int j=0;j<e;++j)v*=mid;
            if(v==value)return true;
            if(v>value)hi=mid-1;
            else lo=mid+1;
        }
    }
    return false;
}
struct Case {
    int k,l,b,d,D;
    u128 limit; std::array<u128,69> minimum{};
    u64 count=0, high_tests=0,low_tests=0,hits=0;
    Case(int K,int L,int B,int E,int H):k(K),l(L),b(B),d(E),D(H),limit((u128(1)<<b)-1){
        for(int a=1;a<=D;a++){
           u128 v=1;
           for(int j=0;j<d;j++)v*=a;
           minimum[a]=v;
        }
        assert(minimum[D]>=limit+1);
    }
    void search(u128 C,size_t first){
        ++count;
        for(int gap=1;gap<=D;++gap){
            if(C+gap<minimum[gap])break;
            for(int s:{-1,1}){
                if(s<0 && C<=unsigned(gap))continue;
                u128 A=s<0 ? C-gap:C+gap;
                auto X=std::max(A,C);
                if(X>limit || X<minimum[gap])continue;
                if(X < (u128(1)<<34))++low_tests;
                else ++high_tests;
                if(full(A,k))++hits;
            }
        }
        u128 cap=limit/C;
        for(size_t i=first;i<primes.size();++i){
            unsigned p=primes[i];
            u128 v=1; for(int j=0;j<l;j++)v*=p;
            if(v>cap)break;
            do {
                search(C*v,i+1);
                v*=p;  // <2^(102+17)
            } while(v<=cap);
        }
    }
    void run(){
        search(1,0);
        std::cout<<"k="<<k<<" l="<<l<<" b="<<b<<" d="<<d<<" C="<<count
                 <<" X<2^34="<<low_tests<<" X>=2^34="<<high_tests<<" hits="<<hits<<std::endl;
        if(hits) std::exit(1);
    }
};
int main(){
    vector<bool> composite(LIM,false);
    for(unsigned p=2;p<LIM;p++)if(!composite[p]){
        primes.push_back(p);
        if(p<=LIM/p)for(unsigned j=p*p;j<LIM;j+=p)composite[j]=true;
    }
    for(unsigned m:{3361,2521,4201,5881,7561,13441,14281,15121,18481})filters.emplace_back(m);
    Case(4,6,102,17,64).run();
    Case(5,5,85,14,68).run();
}
