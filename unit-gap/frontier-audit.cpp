#include "cpu-shim.h"
#include "kernel.h"
using namespace std;
I split(wide x){return {U(x),U(x>>32),U(x>>64)};}
wide pack(I x){return wide(x.c)<<64|wide(x.b)<<32|x.a;}
mt19937_64 rng(434665);
wide r88(){return (wide(rng()&16777215)<<64)|rng();}
wide bit(unsigned n){return wide(1)<<n;}
Prime prime(U p){
    U v=1;for(int j=0;j<5;++j)v*=2-p*v; assert(v*p==1);return {p,v,~0u/p};
}
bool isprime(U p){for(U d=2;d*(uint64_t)d<=p;++d)if(p%d==0)return false;return true;}
long long ndiv=0,nroot=0,npow=0;
void divcheck(wide x,Prime p){
    assert(x<=bit(88));
    I t=split(x);
    bool good=divide96(t,p);
    assert((x%p.p==0)==good);
    assert(pack(t)==(good?x/p.p:x));
    ndiv++;
}
wide root(wide x,int e){
    wide lo=0,hi=bit(e==2?45:30);
    while(hi-lo>1){
        wide y=(lo+hi)/2,b=y*y;
        if(e==3)b*=y;
        if(b<=x)lo=y;else hi=y;
    }
    return lo;
}
void rootcheck(wide x){
    assert(x>0&&x<=bit(88));
    Count c{};
    auto a=root(x,2),b=root(x,3);
    assert(perfect(split(x),&c)==(a*a==x||b*b*b==x));
    assert(!c.err);nroot++;
}
void mulcheck(wide x,unsigned z,int e,int h){
    assert(x<bit(h));
    I acc;
    bool good=power(split(x),z,e,1u<<(h-64),acc),possible=true;
    for(int i=0;i<e;i++){
        x*=z;
        if(x>=bit(h)){possible=false;break;}
    }
    assert(good==possible&&(!good||pack(acc)==x));
    npow++;
}
int main(){
    vector<Prime> ps;
    for(U p=3;p<(1u<<18);p+=2)if(isprime(p))ps.push_back(prime(p));
    for(Prime p:ps){
        for(unsigned k:{0,1,2,31,32,33,62,63,64,65,86,87,88}){
            for(int d=-1;d<=1;d++){
                wide y=bit(k)+d;
                if(y>bit(88))continue;divcheck(y,p);
                wide j=(y/p.p)*p.p;
                if(j)divcheck(j-1,p);
                divcheck(j,p);
                if(j<bit(88))divcheck(j+1,p);
            }
        }
        for(int j=0;j<100;j++){
            wide x=r88();
            divcheck(x,p);divcheck(x-x%p.p,p);
            if(j<8)divcheck((x/p.p/p.p)*p.p*p.p,p);
        }
    }
    for(int k=1;k<=88;k++){
      for(int d=-1;d<=1;d++){
        wide x=bit(k)+d;
        if(x<=bit(88)){
           rootcheck(x);
           assert(pack(offset1(split(x),1))==x+1&&pack(offset1(split(x),-1))==x-1);
           assert(pack(half96(split(x)))==x/2);
        }
      }
    }
    for(int i=0;i<300000;i++){
        wide x=r88()+1;
        rootcheck(x);
        for(int k:{2,3}){
            wide z=root(x,k),v=z*z*(k==3?z:1);
            rootcheck(v);if(v>1)rootcheck(v-1);if(v<bit(88))rootcheck(v+1);
        }
        int h=65+rng()%24;
        U z=rng()%((1u<<30)-1)+1;
        mulcheck(x%bit(h),z,3,h);
        wide q=bit(h)/z;
        mulcheck(q,z,1,h);
        if(q+1<bit(h))mulcheck(q+1,z,1,h);
        if(q>1)mulcheck(q-1,z,1,h);
        mulcheck(1,rng()%(1u<<22)+1,4,h);
        mulcheck(1,rng()%(1u<<18)+1,5,h);
    }
    int maxp=0,np=0;
    for(auto p:ps)if(wide(p.p)*p.p*p.p*p.p*p.p<bit(88)){maxp=p.p;np++;}
    cout<<"primes tested "<<ps.size()<<", divisions "<<ndiv<<", roots "<<nroot<<", capped powers "<<npow<<", 88-bit last prime "<<maxp<<", checked including 2 "<<np+1<<"\n";
    vector<Factor> fs{{split(1),0},{split(16),500},{split(32),750}};
    vector<Item> queue(2000);U n=0;
    for(U id=0;id<1998;++id){
        blockIdx.x=id/256; threadIdx.x=id%256;
        enumerate96(fs.data(),fs.size(),1,999,ps.data(),queue.data(),&n);
    }
    Count c{};U hits[16];
    for(U i=0;i<n;i++){
        blockIdx.x=i/256;threadIdx.x=i%256;
        finish96(queue.data(),n,ps.data(),np,&c,hits);
    }
    assert(!c.err&&c.hit==2&&hits[0]==1&&hits[1]==43);
    cout<<"Direct kernel test hits "<<hits[0]<<", "<<hits[1]<<" for X=8,12167\n";
    // At highest possible neighbour include 2^88 exactly.
    I y=offset1(split(bit(88)-1),+1);
    assert(pack(y)==bit(88));
    while((y.a&1)==0)y=half96(y);
    assert(pack(y)==1&&perfect(y,&c));
    cout<<"Checks passed.\n";
}
