// Other odd C=(t*y^3)^2 > A=x^4, t cube-free and supported on y. C++17, unsigned arithmetic and exact assertions.
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
#ifdef NDEBUG
#error keep assertions enabled
#endif
using U=uint64_t; using D=__uint128_t; using I=uint32_t;
constexpr int limit=320000;
vector<int> primes;
bool sqfree[limit+1];
U root(U n){
    U x=sqrt(double(n));while(x*x>n)--x;while((x+1)*(x+1)<=n)++x;return x;
}
bool oddpower(U n){
    assert(n&&n<(1ull<<60));
    n>>=__builtin_ctzll(n);
    for(auto p:primes)if(n%p==0){
        n/=p;if(n%p)return false;
        do{n/=p;}while(n%p==0);
    }
    U s=root(n),t=cbrt(double(n));
    if(s*s==n)return true;
    while(t*t*t>n)--t;
    while((t+1)*(t+1)*(t+1)<=n)++t;
    return t*t*t==n;
}
I inverse(I r,I y){
    int a=y,b=r%y,l=0,h=1;
    while(b){int t=a/b; a-=t*b; swap(a,b);l-=t*h;swap(l,h);}
    if(a!=1)return 0;
    return l<0?y+l:l;
}
struct Count{
    U half=0,candidates=0,roots=0,left=0,both=0,sumx=0;
    void append(const Count&o){
        half+=o.half;candidates+=o.candidates;roots+=o.roots;left+=o.left;both+=o.both;sumx+=o.sumx;
    }
};
Count scan(I y,U t){
    U N=U(y)*y*y*t, s=root(N);
    Count c;c.half=y/2;
    vector<U> small;
    auto row=[&](I r,I d,I v){
        if(!sqfree[v]||U(d)*v*v>=N)return;
        if((d&1) && (N%8==5?4:16)*U(d)*v*v>=N)return;
        if(N%8==1 && !(d&1) && 4*U(d)*v*v>=N)return;
        ++c.candidates;
        I inv=inverse(2*r,y);if(!inv)return;
        ++c.roots;
        U a=(U(r)*r+d)/y,k=(y-(a*inv)%y)%y;
        U b=(a+2*r*k)/y+k*k,l=(y-(b*inv)%y)%y;
        U w=r+y*(k+y*l),mod=U(y)*y*y;
        while(mod<N){
            U m=gcd(U(y),N/mod);
            assert(m>1 && (D(w)*w+d)%mod==0);
            U q=U((D(w)*w+d)/mod);
            w+=((m-((q%m)*(inv%m))%m)%m)*mod;
            mod*=m;
        }
        w=min(w,N-w);
        assert((D(w)*w+d)%N==0);
        assert(w>0 && w<N);
        U h=N,z=1,j=0;
        while(w>s){
            U q=h/w;h-=q*w;swap(h,w);j+=q*z;swap(j,z);
        }
        while(w && z<=s){
            if((w&1) && z%v==0 && D(d)*z*z+w*w==N && gcd(w,U(y))==1){
                ++c.left;c.sumx+=w;
                assert(oddpower(N-w*w));
                if(N<=401ull*401*401)small.push_back(w);
                if(oddpower(N+w*w)){
                    ++c.both;
                    #pragma omp critical
                    cout<<"hit "<<y<<" "<<t<<" "<<w<<" "<<N-w*w<<" "<<N+w*w<<endl;
                }
            }
            U q=h/w;h-=q*w;swap(h,w);j+=q*z;swap(j,z);
        }
    };
    U B=cbrt(double(N));
    while(B*B*B<N)++B;
    while((B-1)*(B-1)*(B-1)>=N)--B;
    assert(B<=limit);
    for(I r=1;r<=y/2;++r){
        I m=y-U(r)*r%y;
        if(N%4==3){
            for(I d=m+(m%2)*y;d<2*B;d+=2*y)
                if(d%8==N%8-1)row(r,d,d/2);
        }else for(I d=m;d<B;d+=y){
            if(d&1)row(r,d,d);
            else if(N%8==1 && d%4==2)row(r,d,d/2);
        }
    }
    if(N<=401ull*401*401){
        sort(small.begin(),small.end());
        vector<U> truth;
        for(U x=1;x*x<N;x+=2)if(gcd(x,U(y))==1&&oddpower(N-x*x))truth.push_back(x);
        assert(small==truth);
    }
    return c;
}
int main(int argc,char**argv){
    int lo=argc>1?atoi(argv[1]):3,hi=argc>2?atoi(argv[2]):limit;
    assert(3<=lo&&lo<hi&&hi<=limit);
    fill(begin(sqfree),end(sqfree),true);
    for(int p=2;p<=4096;p++){
        bool pr=true;for(int d=2;d*d<=p;d++)if(!(p%d))pr=false;
        if(pr){
            for(int i=p*p;i<=limit;i+=p*p)sqfree[i]=false;
            if(p>2)primes.push_back(p);
        }
    }
    vector<Count> totals(hi);
    vector<vector<I>> factors(hi);
    for(int i=3;i<hi;i+=2)if(factors[i].empty())
        for(int k=i;k<hi;k+=2*i)factors[k].push_back(i);
    vector<U> cases(hi);
    for(int i=lo;i<hi;){
        int end=min(hi,((i/10000)+1)*10000);
        #pragma omp parallel for schedule(dynamic,8)
        for(int y=(i|1);y<end;y+=2){
            U Y=U(y)*y*y, cap=(U(limit)*limit*limit-1)/Y;
            vector<U> d{1};
            for(U p:factors[y]){
                size_t n=d.size();
                for(size_t k=0;k<n;++k)for(U q:{p,p*p})
                    if(d[k]<=cap/q)d.push_back(q*d[k]);
            }
            cases[y]=d.size()-1;
            for(U t:d)if(t>1)totals[y].append(scan(y,t));
        }
        Count c;for(int y=(i|1);y<end;y+=2)c.append(totals[y]);
        cout<<i<<" "<<end<<" "<<c.half<<" "<<c.candidates<<" "<<c.roots<<" "<<c.left<<" "<<c.both<<" "<<c.sumx<<" "<<accumulate(cases.begin()+i,cases.begin()+end,0ull)<<endl;
        i=end;
    }
}

