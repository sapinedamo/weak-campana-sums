// Count domains independently from perfect powers and squarefree bases.
#include <bits/stdc++.h>
using namespace std;
using W=uint64_t;
using Z=unsigned __int128;
#ifdef NDEBUG
#error Assertions are needed
#endif
constexpr int cap=289560;
bool bad[cap];
vector<unsigned> primes;
W isq(W x){
    W r=sqrt((double)x);
    while(r*r>x)--r;
    while((r+1)*(r+1)<=x)++r;
    return r;
}
vector<Z> terms[2];
Z top;
void multiples(int j,Z base){
    // base=q rad(q)^4, exponents 5,6,7 only.
    for(W v=1;;v+=2){
        Z x=base*v*v*v*v;if(x>=top)break;
        terms[(x>>1)&1].push_back(x);
    }
    for(int k=j;k<int(primes.size());k++){
        Z p=primes[k],w=p*p*p*p*p;
        if(w>(top-1)/base)break;
        w*=base;
        for(int e=5;e<=7&&w<top;++e,w*=p)multiples(k+1,w);
    }
}
int main(int argc,char**argv){
    assert(argc==2);
    int L=atoi(argv[1]);assert(L==86||L==87);
    top=Z(1)<<(L+1);
    vector<bool> composite(cap);
    for(W p=2;p<cap;++p)if(!composite[p]){
        if(p>2)primes.push_back(p);
        for(W j=p*p;j<cap;j+=p)composite[j]=true;
        for(W j=p*p;j<cap;j+=p*p)bad[j]=true;
    }
    assert(Z(cap)*cap*cap*cap*cap>top);
    multiples(0,1);
    for(auto &row:terms)sort(row.begin(),row.end());
    W all[2]={};
    string str;
    vector<W> roots[3];
    while(cin>>str){
        Z c=0;for(char d:str)c=c*10+d-'0';
        if(c>=top/2&&c<top){
            int j=(c>>1)&1;
            auto &row=terms[j];all[j]+=lower_bound(row.begin(),row.end(),c)-row.begin();
        }
        if(c>=Z(1)<<106){
            W y=round(pow((double)c,1./6)),n=y*y*y;
            assert(y<cap && !bad[y] && y%2 && y%3 && Z(n)*n==c);
            int j=int(c>=Z(1)<<107)+int(c>=Z(1)<<108);
            roots[j].push_back(n);
        }
    }
    cout<<L<<" fourth-full "<<terms[0].size()<<" "<<terms[1].size()<<" pairs "<<all[0]<<" "<<all[1]<<"\n";
    const int edges[]={208064,233544,262144,289560};
    const int cut[]={3,5,7,11,21,51,201,1001,10001,289560};
    for(int j=0;j<3;++j){
        W n=edges[j+1];
        W hashes=0;
        for(W k=1;k<n;k+=2)if(!bad[k])hashes+=(isq((n*n*n-1)/(k*k*k))+1)/2;
        cout<<106+j<<" N "<<roots[j].size()<<" powers "<<hashes<<"\n";
        for(int h=0;h<9;++h){
            W pairs=0,rows=0;
            auto count=[&](W x,bool full){
                if(full)return (x+1)/2;
                W t=x%18;return 5*(x/18)+(t>=1)+(t>=3)+(t>=9)+(t>=15)+(t>=17);
            };
            for(W k=cut[h];k<min<int>(n,cut[h+1]);k+=2){
                if(bad[k])continue;
                W divisor=2*k*k*k;
                bool full=k%3==0;
                rows+=count(isq((roots[j].back()-1)/divisor),full);
                if(h<8){
                    for(W y:roots[j])pairs+=count(isq((y-1)/divisor),full);
                }else{
                    for(W u=1;divisor*u*u<=roots[j].back();u+=2){
                        if(!full&&u%3&&u%9!=1&&u%9!=8)continue;
                        pairs+=roots[j].end()-upper_bound(roots[j].begin(),roots[j].end(),divisor*u*u);
                    }
                }
            }
            cout<<cut[h]<<" "<<min<int>(n,cut[h+1])<<" "<<rows<<" "<<pairs<<"\n";
        }
    }
}
