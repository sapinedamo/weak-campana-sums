// Independently recount odd z and survivors, without computing any roots or
// solving any congruences. Build the validity sequence of each full q^2 period.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>
#ifdef NDEBUG
#error assertions are required
#endif
using namespace std;
using U=unsigned __int128;
using I=uint32_t;
using L=uint64_t;
using Counts=array<L,3>;
struct Prime {
    I q,pp;
    vector<I> fourth;
    Prime(I p):q(p),pp(p*p),fourth(pp){
        for(I i=0;i<pp;++i)fourth[i]=L(i)*i*i*i%pp;
    }
};
int main() {
    vector<Prime> primes;
    for(I p=3;p<=127;p+=2)
        if(none_of(primes.begin(),primes.end(),[p](const Prime&a){return p%a.q==0;}))
            primes.emplace_back(p);
    assert(primes.size()==30);
    map<I,Counts> ledger;
    string line;
    getline(cin,line);
    assert(line=="tag,y,p,exclude,x_start,x_stop,x_stop3,z_start,z_stop,z_stop3");
    while(getline(cin,line)){
        replace(line.begin(),line.end(),',',' ');
        istringstream is(line);
        I tag,y,p,exclude,l,h,h3,s,t,t3;
        assert(is>>tag>>y>>p>>exclude>>l>>h>>h3>>s>>t>>t3);
        assert(h>l && p>127 && y%p==0 && h>=h3);
        I start=s|1,n=(t-start+1)/2;
        auto &count=ledger[tag];
        ++count[0];
        count[1]+=n;
        if(!n)continue;
        assert(L(start)*p>=l && L(start-2)*p<l && L(start+2*n-2)*p<h && L(start+2*n)*p>=h);
        U C=1;
        for(int i=0;i<7;++i)C*=y;
        vector<L> live((n+63)/64,~L(0));
        if(n%64)live.back()=(L(1)<<(n%64))-1;
        // Evaluate actual x^4-C, rather than z^4-C/p^4, at each residue.
        // The index j corresponds to x = (start+2j)*p.
        for(const Prime &a:primes){
            I q=a.q,pp=a.pp,c=C%pp;
            I shift=2*p%pp,r=L(start+2*(pp+62))*p%pp;
            bool free=y%q;
            array<L,127*127> valid;
            L word=0;
            for(int j=pp+62;j>=0;--j){
                I u=a.fourth[r];
                bool ok=r && (free||r%q) && (u==c||(u+pp-c)%q);
                word=(word<<1)|ok;
                if(j<int(pp))valid[j]=word;
                r=(r<shift ? r+pp : r)-shift;
            }
            I i=0,step=64%pp;
            for(L &w:live){
                w&=valid[i];
                i+=step;
                if(i>=pp)i-=pp;
            }
        }
        // Apply the two nonperiodic conditions only after the prime masks.
        for(I b=0;b<live.size();++b){
            L w=live[b];
            if(exclude==1 && L(start+2*n-2)*p<h3){
                count[2]+=__builtin_popcountll(w);
                continue;
            }
            for(;w;w&=w-1){
                I z=start+128*b+2*__builtin_ctzll(w);
                count[2]+=(exclude==1||z%exclude) && (z%3 || L(z)*p<h3);
            }
        }
    }
    assert(ledger.size()==26);
    for(auto &[tag,c]:ledger)
        cout<<"mask "<<tag<<" "<<c[0]<<" "<<c[1]<<" "<<c[2]<<"\n";
}
