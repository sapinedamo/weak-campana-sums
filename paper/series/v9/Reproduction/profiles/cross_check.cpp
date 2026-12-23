// g++ -std=c++17 -O2 cross_check.cpp -o cross_check
// Independent streaming check. No device, files or nonstandard libraries.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <numeric>
#ifdef NDEBUG
#error Keep assertions enabled
#endif
using V=std::array<int,8>;
int main(){
    V p{},counts{};
    for(int n=0;n<(1<<24);++n){
        auto ends=std::minmax_element(p.begin(),p.end());
        int low=*ends.first, high=*ends.second;
        counts[high-low]++;
        V now;now.fill(low);
        // Visit levels in order of first appearance for supply.
        V used{};
        for(int u:p){
            if(u==low || used[u])continue;
            used[u]=1;
            for(int k=0;k<8;++k)if(p[k]==u){
                assert(now[k]==low);
                now[k]=u;
            }
        }
        assert(now==p);
        // Recompute the top level after each step, ignoring absent values.
        while((high=*std::max_element(now.begin(),now.end()))>low){
            for(int &v:now){
                const int y=(v==high)?low:high;
                assert(std::max(v,y)==high);v=std::min(v,y);
            }
        }
        for(int &v:p){if(++v<8)break;v=0;}
    }
    std::cout<<"profiles "<<std::accumulate(counts.begin(),counts.end(),0)<<" spread";
    for(auto k:counts)std::cout<<" "<<k;
    std::cout<<"\n";
    long long checks=0;
    for(int d=0;d<64;++d)for(int h=0;h<64;++h){
        int inc=0;
        for(int x=h+1;x<=h+d;++x)inc+=2*(x-h)*(h+d-x);
        for(int b=0;b<64;++b)for(int c=0;c<64;++c){
            assert(3LL*inc*b*c==1LL*b*c*(d*d*d-d)); ++checks;
        }
    }
    std::cout<<"rounds "<<checks<<" errors 0\n";
}
