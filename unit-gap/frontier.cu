// nvcc -O3 -std=c++17 -arch=sm_86 frontier.cu -o frontier
// ./frontier 84 primes.txt    (one prime per line through 262144)
#include <cuda_runtime.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <vector>
using U = unsigned;
using L = unsigned long long;
static_assert(sizeof(U)==4 && sizeof(L)==8);
#define OK(expr) do{cudaError_t err=(expr);if(err!=cudaSuccess){fprintf(stderr,"%d: %s\n",__LINE__,cudaGetErrorString(err));exit(2);}}while(0)
#define HD __host__ __device__
struct I { U a,b,c; }; // little endian, radix 2^32
struct Factor { I h; L begin; };
struct Item { I y; U id; };
struct Prime { U p,inv,cut; };
struct Count { L hit,err; };
HD bool less96(I x,I y){return x.c!=y.c?x.c<y.c:(x.b!=y.b?x.b<y.b:x.a<y.a);}
HD bool eq(I x,I y){return x.a==y.a && x.b==y.b && x.c==y.c;}
HD I mul(I x,U z){
    L t=L(x.a)*z; U a=U(t); t=L(x.b)*z+(t>>32); U b=U(t);
    return {a,b,U(L(x.c)*z+(t>>32))};
}
bool power(I x,U z,int e,U cap,I &out){
    for(int k=0;k<e;k++){
        if(L(x.c)*z>=cap)return false;
        x=mul(x,z); if(x.c>=cap)return false; // z <= 2^30, no last-word wrap
    }
    out=x;return true;
}
HD I offset1(I x,int s){
    if(s==1){if(++x.a==0 && ++x.b==0)++x.c;}
    else {if(x.a--==0 && x.b--==0)--x.c;}
    return x;
}
HD I half96(I x){return {(x.a>>1)|(x.b<<31),(x.b>>1)|(x.c<<31),x.c>>1};}
HD I value(I h,U z){return mul(mul(mul(h,z),z),z);}
__device__ bool divide96(I &x,Prime d){
    // Reconstruct the low two quotient digits by an inverse modulo 2^32.
    U l=x.a*d.inv, k=__umulhi(l,d.p), m=(x.b-k)*d.inv;
    U carry=__umulhi(m,d.p)+(x.b<k);
    U t=x.c+d.p-carry;
    U s=t*d.inv;
    if(s>d.cut)return false;
    x={l,m,s-1};return true;
}
__device__ bool strip(I &x,const Prime* ps,int start,int stop){
    for(int j=start;j<stop;++j){
        Prime d=ps[j];
        if(divide96(x,d)){
            if(!divide96(x,d))return false;
            while(divide96(x,d)){}
        }
    }
    return true;
}
__device__ I square96(L x){
    L hi=__umul64hi(x,x),lo=x*x;
    return {U(lo),U(lo>>32),U(hi)};
}
__device__ I cube96(U x){L t=L(x)*x;return mul({U(t),U(t>>32),0},x);}
__device__ bool perfect(I x,Count *out){
    // Floating point supplies starting points. Both adjacent integer
    // inequalities must certify each root, or the entire job fails.
    double y=(double(x.c)*4294967296.0+x.b)*4294967296.0+x.a;
    L r=L(sqrt(y)); U z=U(cbrt(y));
    if(r==0 || r>=(1ULL<<46) || z==0 || z>=(1u<<31)){atomicAdd(&out->err,1ULL);return false;}
    if(less96(x,square96(r)))--r;
    if(less96(x,cube96(z)))--z;
    if(!less96(x,square96(r+1)))++r;
    if(!less96(x,cube96(z+1)))++z;
    if(less96(x,square96(r))||!less96(x,square96(r+1))||less96(x,cube96(z))||!less96(x,cube96(z+1))){
        atomicAdd(&out->err,1ULL);return false;
    }
    return eq(x,square96(r))||eq(x,cube96(z));
}
__global__ void enumerate96(const Factor *fs,int nf,L first,U count,const Prime* ps,Item *q,U *n){
    U id=blockIdx.x*blockDim.x+threadIdx.x;
    if(id>=2*count)return;
    L i=first+(id>>1);
    int a=0,b=nf;
    while(b-a>1){int j=a+(b-a)/2;if(fs[j].begin<=i)a=j;else b=j;}
    Factor f=fs[a]; U z=U(i-f.begin)+1;
    I y=offset1(value(f.h,z), (id&1)?1:-1);
    if((y.a&3)==2)return;
    while((y.a&1)==0)y=half96(y);
    if(strip(y,ps,0,31))q[atomicAdd(n,1U)]={y,id};
}
__global__ void finish96(const Item *q,U n,const Prime *ps,int np,Count *out,U *hits){
    U i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=n)return;
    Item e=q[i];
    if(!strip(e.y,ps,31,np))return;
    // Every remaining prime has fifth power greater than the endpoint.
    if(perfect(e.y,out)){
        L a=atomicAdd(&out->hit,1ULL);
        if(a<16)hits[a]=e.id;
    }
}
U gcd0(U a,U b){while(b){U z=a%b;a=b;b=z;}return a;}
int main(int argc,char** argv){
    if(argc!=3)return 1;
    int h=atoi(argv[1]);if(h<65||h>88)return 1;
    auto start=std::chrono::steady_clock::now();
    cudaDeviceProp prop;OK(cudaGetDeviceProperties(&prop,0));
    printf("CUDA %s  h=%d  fallback=false  runtime=%d\n",prop.name,h,CUDART_VERSION);fflush(stdout);
    const U bound=1u<<22;
    std::vector<bool> composite(bound+1),sf(bound+1,true);
    std::vector<Prime> ps;std::ifstream primefile(argv[2]);
    for(U p=2;p<=bound;++p)if(!composite[p]){
        if(p<=(1u<<18)){
            U actual=0;if(!(primefile>>actual)||actual!=p){fprintf(stderr,"prime list mismatch at %u\n",p);return 2;}
            if(p!=2){U v=1;for(int j=0;j<5;++j)v*=2-p*v;ps.push_back({p,v,~0u/p});}
        }
        if(L(p)*p<=bound){
            for(U j=p*p;j<=bound;j+=p)composite[j]=true;
            for(U j=p*p;j<=bound;j+=p*p)sf[j]=false;
        }
    }
    U cap=1u<<(h-64);I tmp;
    while(ps.size()>31 && !power({1,0,0},ps.back().p,5,cap,tmp))ps.pop_back();
    std::vector<Factor> fs;L total=0;
    for(U v=1;;++v){
        I v5;if(!power({1,0,0},v,5,cap,v5))break;
        if(!sf[v])continue;
        for(U u=1;;++u){
            I base;if(!power(v5,u,4,cap,base))break;
            if(!sf[u] || gcd0(u,v)!=1)continue;
            U a=1,b=1u<<30;
            while(b-a>1){U z=a+(b-a)/2;if(power(base,z,3,cap,tmp))a=z;else b=z;}
            fs.push_back({base,total});total+=a;
        }
    }
    printf("bases=%zu inputs=%llu signed=%llu checked_primes=%zu cutoff=%u\n",
      fs.size(),total-1,2*(total-1),ps.size()+1,ps.back().p);fflush(stdout);
    constexpr U block=1u<<20;
    Factor *df;Prime *dp;Item *q;Count *dc;U *dn,*dh;
    OK(cudaMalloc(&df,fs.size()*sizeof(Factor)));OK(cudaMalloc(&dp,ps.size()*sizeof(Prime)));
    OK(cudaMalloc(&q,2*block*sizeof(Item)));OK(cudaMalloc(&dc,sizeof(Count)));OK(cudaMalloc(&dn,sizeof(U)));OK(cudaMalloc(&dh,16*sizeof(U)));
    OK(cudaMemcpy(df,fs.data(),fs.size()*sizeof(Factor),cudaMemcpyHostToDevice));
    OK(cudaMemcpy(dp,ps.data(),ps.size()*sizeof(Prime),cudaMemcpyHostToDevice));
    L n32=0,matches=0;
    for(L f=1;f<total;f+=block){
        U len=U(std::min<L>(block,total-f)),n=0;
        OK(cudaMemset(dn,0,sizeof(U)));OK(cudaMemset(dc,0,sizeof(Count)));
        enumerate96<<<(2*len+255)/256,256>>>(df,int(fs.size()),f,len,dp,q,dn);
        OK(cudaGetLastError());OK(cudaMemcpy(&n,dn,sizeof(U),cudaMemcpyDeviceToHost));
        n32+=n;
        if(n)finish96<<<(n+255)/256,256>>>(q,n,dp,int(ps.size()),dc,dh);
        Count c;OK(cudaGetLastError());OK(cudaMemcpy(&c,dc,sizeof(c),cudaMemcpyDeviceToHost));
        if(c.err||c.hit>16){fprintf(stderr,"root bound or output failure\n");return 3;}
        if(c.hit){
            U hits[16];OK(cudaMemcpy(hits,dh,sizeof(hits),cudaMemcpyDeviceToHost));
            for(U j=0;j<c.hit;++j){
                L i=f+(hits[j]>>1);auto it=std::upper_bound(fs.begin(),fs.end(),i,[](L k,const Factor& a){return k<a.begin;});--it;
                I x=value(it->h,U(i-it->begin)+1);int sign=(hits[j]&1)?1:-1;
                printf("hit X=0x%x%08x%08x sign=%+d\n",x.c,x.b,x.a,sign);
                if(x.c||x.b||sign!=1||(x.a!=8&&x.a!=12167))return 4;
                L bit=x.a==8?1:2;if(matches&bit)return 5;matches|=bit;
            }
        }
        if(((f-1)/block)%128==0){printf("processed=%llu\n",f+len-1);fflush(stdout);}
    }
    OK(cudaDeviceSynchronize());
    if(matches!=3 || (h==84 && (total-1!=1238588366ULL || n32!=671849814ULL)))return 6;
    printf("after32=%llu root_failures=0 hits=2 batches=%llu block=%u seconds=%.3f PASS\n",
        n32,(total-2)/block+1,block,std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count());
    return 0;
}
