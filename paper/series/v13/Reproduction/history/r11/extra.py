"""CUDA screening with independent Python root checks. Run after box.cpp."""
import numpy as np, cupy as cp
from pathlib import Path
from math import gcd,isqrt
import time,sys
if not __debug__:raise RuntimeError('enable assertions')
t0=time.time()
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path('.')
print(cp.cuda.runtime.getDeviceProperties(0)['name'],cp.__version__,flush=True)
import hashlib,json
pp=Path('primes.txt')
assert hashlib.sha256(pp.read_bytes()).hexdigest()==json.loads(Path('receipt.json').read_text())['bytes_sha256']
primes=list(map(int,pp.read_text().split()))
P=[p for p in primes if 2<p<=127]
assert P==[p for p in range(3,128,2) if all(p%k for k in range(2,isqrt(p)+1))]
ps={2:P[::-1][:22],3:[p for p in reversed(P) if p%3==1][:12]}
print('characters',ps,flush=True)
u=1<<19
s=np.ones(u,dtype=bool)
for p in [2]+P:s[::p]=False
f=np.nonzero(s)[0].astype(np.int64)
hi=1<<94
lo=0;end=len(f)
while end>lo:
    mid=(lo+end)//2
    if int(f[mid])**5>=hi:end=mid
    else:lo=mid+1
f=f[:end]
print('rough',len(f),int(f[-1]),flush=True)
src=r"""
typedef unsigned long long U;
typedef unsigned I;
struct X{U l,h;};
__device__ __forceinline__ bool divi(X &x,U a,U b,U e,U g){
  U l=x.l*a,h=__umul64hi(x.l,a)+x.l*b+x.h*a;
  if(h>g||(h==g&&l>e))return false;
  x.l=l; x.h=h; return true;
}
__device__ __forceinline__ bool strip(X &x,U a,U b,U e,U g){
  if(!divi(x,a,b,e,g))return true;
  if(!divi(x,a,b,e,g))return false;
  while(divi(x,a,b,e,g)){}
  return true;
}
__device__ __forceinline__ bool factor(X x,I p){
  U r=1ULL<<32;
  U v=(I)x.l+(x.l>>32)*(r%p)+(I)x.h*((r%p)*(r%p)%p)+(x.h>>32)*((((r%p)*(r%p))%p)*(r%p)%p);
  return v%p==0;
}
"""
def makekey(k):
    global src
    key=np.zeros(len(f),np.uint32)
    tab={}
    code='__device__ __forceinline__ I key%d(X x){ I h=0;\n'%k
    for p in ps[k]:
        vals=sorted({pow(i,(p-1)//k,p) for i in range(1,p)})
        assert len(vals)==k
        tbl=[0]+[vals.index(pow(i,(p-1)//k,p)) for i in range(1,p)]
        tab[p]=tbl
        key=key*k+np.array(tbl,dtype=np.uint32)[(f if k==2 else f*f)%p]
        b=[sum(((v>>j)&1)<<i for i,v in enumerate(tbl)) for j in range(1 if k==2 else 2)]
        def digit(m):return '(((r<64?%dULL:%dULL)>>(r&63))&1)'%(m%(1<<64),m>>64)
        code+='{ I r=((U)(I)x.l+(x.l>>32)*%d+(U)(I)x.h*%d+(x.h>>32)*%d)%%%d; h=h*%d+%s;}\n'%(pow(2,32,p),pow(2,64,p),pow(2,96,p),p,k,'+'.join('%d*%s'%(1<<j,digit(m)) for j,m in enumerate(b)))
    src+=code+'return h;}\n'
    idx=np.argsort(key,kind='stable')
    edges=np.concatenate(([0],np.cumsum(np.bincount(key,minlength=k**len(ps[k]))))).astype(np.uint32)
    assert edges[-1]==len(f)
    return cp.asarray(edges),cp.asarray(f[idx].astype(np.uint32)),edges,f[idx],tab
e2,f2,E2,F2,T2=makekey(2)
e3,f3,E3,F3,T3=makekey(3)
src+=r"""
__device__ bool maybe(X x,const I* e2,const I* f2,const I* e3,const I* f3){
 if(!(x.l&1)){
    if(x.l&2)return false;
    if(!x.l){x.l=x.h;x.h=0;}
    I k=__ffsll(x.l)-1;
    if(k){x.l=(x.l>>k)|(x.h<<(64-k));x.h>>=k;}
 }
"""
for p in P:
    z=1<<128;a=pow(p,-1,z);b=(z-1)//p
    src+='if(!strip(x,%dULL,%dULL,%dULL,%dULL))return false;\n'%(a%(1<<64),a>>64,b%(1<<64),b>>64)
src+=r"""
 I h=key2(x);
 for(I i=e2[h];i<e2[h+1];i++)if(factor(x,f2[i]))return true;
 h=key3(x);
 for(I i=e3[h];i<e3[h+1];i++)if(factor(x,f3[i]))return true;
 return false;
}
struct Rec { X x; U mask; };
__device__ __forceinline__ U res(X x,const U *r){
 U m=r[0],u=x.l*r[1],y=x.h+__umul64hi(u,m)+(x.l!=0);
 U v=y-__umul64hi(y,r[2])*m;
 return v>=m?v-m:v;
}
extern "C" __global__ void make(const Rec *C,const U *ratios,int l,int n,int *heads,int *prev,U *keys){
 int b=blockIdx.y,i=blockIdx.x*blockDim.x+threadIdx.x;
 if(i>=n)return;
 const U*r=ratios+b*3;
 U v=res(C[i].x,r); if(!v)return;
 int pos=b*n+i;
 keys[pos]=v;
 U w=min(v,r[0]-v);
 prev[pos]=atomicExch(heads+b*l+(w&(l-1)),i);
}
extern "C" __global__ void test(const Rec *A,const Rec*C,const U *ratios,
 int l,int n,int a0,int a1,int eq,const int *heads,const int *prev,const U *keys,
 const I*e2,const I*f2,const I*e3,const I*f3,U*counts,uint4*out,I lim,int offset){
 int b=blockIdx.y,a=a0+blockIdx.x*blockDim.x+threadIdx.x;
 if(a>=a1)return;
 const U*r=ratios+3*b;
 X x=A[a].x; U v=res(x,r); if(!v)return;
 U h=min(v,r[0]-v)&(l-1);
 U total=0,trials=0;
 for(int c=heads[b*l+h];c>=0;c=prev[b*n+c]){
  U w=keys[b*n+c];
  if((eq==3 && v!=w)||(v!=w&&v+w!=r[0]))continue;
  ++total;
  if(A[a].mask&C[c].mask)continue;
  X y=C[c].x,z;
  if(eq==2 && (x.h>y.h || (x.h==y.h && x.l>=y.l)))continue;
  if(eq==1||eq==3){
    if(x.h<y.h||(x.h==y.h&&x.l<=y.l))continue;
    if(eq==3){
      U t=y.l*6ULL,big=y.h*6ULL+__umul64hi(y.l,6ULL);
      if(x.h>big||(x.h==big&&x.l>=t))continue;
    }
  }
  if(v==w){
   if(x.l==y.l&&x.h==y.h)continue;
   bool less=x.h<y.h||(x.h==y.h&&x.l<y.l);
   X i=less?y:x,j=less?x:y;
   z={i.l-j.l,i.h-j.h-(i.l<j.l)};
  }else z={x.l+y.l,x.h+y.h+(x.l+y.l<x.l)};
  if((z.l&3)==2)continue;
  ++trials;
  if(maybe(z,e2,f2,e3,f3)){
   U idx=atomicAdd(counts+2,1ULL);
   if(idx<lim)out[idx]=make_uint4(a,c,offset+b,v!=w);
  }
 }
 if(total)atomicAdd(counts,total);
 if(trials)atomicAdd(counts+1,trials);
}


extern "C" __global__ void bucket(const Rec *C,const U *r,int n,U*key,I*tag){
 int i=blockIdx.x*blockDim.x+threadIdx.x;
 if(i>=n)return;
 U v=res(C[i].x,r); key[i]=v;tag[i]=min(v,r[0]-v);
}
extern "C" __global__ void walk(const Rec *A,const Rec *C,const U *r,
 int a0,int a1,int eq,const I *starts,const I *perm,const U *keys,
 const I*e2,const I*f2,const I*e3,const I*f3,U*counts,uint4*out,I lim,int offset){
 int a=a0+blockIdx.x*4+threadIdx.x/32;
 if(a>=a1)return;
 X x=A[a].x; U v=res(x,r); if(!v)return;
 I h=min(v,r[0]-v);U total=0,trials=0;
 for(I c=starts[h]+(threadIdx.x&31);c<starts[h+1];c+=32){
  U w=keys[c];
  if((eq==3 && v!=w)||(v!=w&&v+w!=r[0]))continue;
  ++total;
  if(A[a].mask&C[c].mask)continue;
  X y=C[c].x,z;
  if(eq==2 && (x.h>y.h || (x.h==y.h && x.l>=y.l)))continue;
  if(eq==1||eq==3){
    if(x.h<y.h||(x.h==y.h&&x.l<=y.l))continue;
    if(eq==3){
      U t=y.l*6ULL,big=y.h*6ULL+__umul64hi(y.l,6ULL);
      if(x.h>big||(x.h==big&&x.l>=t))continue;
    }
  }
  if(v==w){
   if(x.l==y.l&&x.h==y.h)continue;
   bool less=x.h<y.h||(x.h==y.h&&x.l<y.l);
   X i=less?y:x,j=less?x:y;
   z={i.l-j.l,i.h-j.h-(i.l<j.l)};
  }else z={x.l+y.l,x.h+y.h+(x.l+y.l<x.l)};
  if((z.l&3)==2)continue;
  ++trials;
  if(maybe(z,e2,f2,e3,f3)){
   U idx=atomicAdd(counts+2,1ULL);
   if(idx<lim)out[idx]=make_uint4(a,perm[c],offset,v!=w);
  }
 }

 if(total)atomicAdd(counts,total);
 if(trials)atomicAdd(counts+1,trials);
}
"""
def icbrt(x):
    lo=0;h=1<<((x.bit_length()+2)//3)
    while lo+1<h:
        a=(lo+h)//2
        if a**3>x:h=a
        else:lo=a
    return lo
def powerful(x):
    for p in [2]+P:
        e=0
        while x%p==0:x//=p;e+=1
        if e==1:return False
    for k,edge,fact,tab in [(2,E2,F2,T2),(3,E3,F3,T3)]:
        h=0
        for p in ps[k]:h=h*k+tab[p][x%p]
        for r in fact[edge[h]:edge[h+1]]:
            q,rem=divmod(x,int(r)**(5-k))
            if not rem and (isqrt(q) if k==2 else icbrt(q))**k==q:return True
    return False
mod=cp.RawModule(code=src)
make=mod.get_function('make')
test=mod.get_function('test')
bucket=mod.get_function('bucket')
walk=mod.get_function('walk')
def run(job):
 k=5 if job in (2,3,7) else 4
 l=7 if job==9 or job>=13 else 6
 b=[0,0,0,0,0,0,0,0,0,91,88,86,85,90,85,92][job]
 orient=0 if job==0 else 2 if job in (10,14) else 3 if job in (2,3) else 1
 print("job",job,flush=True)
 t=time.time()
 with open(str(root)+f'_{job}.bin','rb') as inp:
    n,m,np0=map(int,np.fromfile(inp,'<u8',3))
    A=np.fromfile(inp,'<u8',3*n).reshape(-1,3)
    C=np.fromfile(inp,'<u8',3*m).reshape(-1,3)
    pr=list(map(int,np.fromfile(inp,'<u4')))
 assert len(pr)==np0 and np0*n*m<2**64
 z=1<<((b+5)//5)
 check=bytearray(b'\x01')*z
 for p in range(2,isqrt(z-1)+1):
    if check[p]:check[p*p::p]=bytes((z-1-p*p)//p+1)
 assert pr==[q for q in range(7,z) if check[q] and q**5<1<<(b+1)]
 assert pr==[q for q in primes if 7<=q and q**5<1<<(b+1)]
 assert b<=93 and max(A[:,1].max(),C[:,1].max())<1<<(b-64 if b>=64 else 0)
 skip=0
 assert 9<=job<=15
 if job in (9,11):assert np.all(C[:,0]%1024==512) and np.all(A[:,0]%2==1)
 if job==10:assert np.all(A[:,0]%16==0) and np.all(C[:,0]%2==1)
 if job==14:assert np.all(C[:,0]%128==0)
 if job in (12,13,15):assert np.all(A[:,0]%{12:256,13:64,15:16}[job]==0) and np.all(C[:,0]%2==1)
 print("case",k,l,b,n,m,np0,flush=True)
 X=cp.asarray(A);Y=cp.asarray(C);u=1<<64;i=np.int32
 params=cp.asarray(np.array([(p*p,-pow(p*p,-1,u)%u,u//(p*p))for p in pr],np.uint64))
 H=1<<(2*m-1).bit_length()
 batch=min(128,40_000_000//H)
 assert batch>0 and batch*m<2**31
 heads=cp.empty(batch*H,cp.int32); prev=cp.empty(batch*m,cp.int32); keys=cp.empty(batch*m,cp.uint64)
 LIM=3000000; records=cp.empty((LIM,4),cp.uint32)
 cnt=cp.zeros(3,cp.uint64)
 s=0
 while s<np0:
    if pr[s]<=181 and (m>25000 or job==0):
       p=pr[s];M=p*p//2+1
       keys0=cp.empty(m,cp.uint64);tag=cp.empty(m,cp.uint32)
       bucket(((m+255)//256,),(256,),(Y,params[s:],i(m),keys0,tag))
       perm=cp.argsort(tag).astype(cp.uint32)
       hist=cp.bincount(tag.astype(cp.int64),minlength=M)
       assert len(hist)==M
       starts=cp.empty(M+1,cp.uint32);starts[0]=0;starts[1:]=cp.cumsum(hist)
       assert int(starts[-1])==m
       packed=Y[perm];packedkeys=keys0[perm]
       step=max(128,min(n,30000000*p*p//(2*m),400000))
       for v in range(0,n,step):
          w=min(n,v+step)
          walk(((w-v+3)//4,),(128,),(X,packed,params[s:],i(v),i(w),i(orient),starts,perm,packedkeys,e2,f2,e3,f3,cnt,records,i(LIM),i(s)))
       s+=1
       del keys0,tag,perm,hist,starts,packed,packedkeys
       if s in (1,4,9) or p==181:print('dense',s,*cnt.get().tolist(),round(time.time()-t,2),flush=True)
       continue
    length=min(1 if s<9 else (min(8,batch) if s<35 else batch),np0-s)
    heads[:length*H].fill(-1)
    make(((m+255)//256,length),(256,),(Y,params[s:],i(H),i(m),heads,prev,keys))
    step=max(2048,min(n,100000000*pr[s]**2//(m*length*4),40000000//length))
    for v in range(skip,n,step):
      w=min(v+step,n)
      test(((w-v+127)//128,length),(128,),(X,Y,params[s:],i(H),i(m),i(v),i(w),i(orient),heads,prev,keys,e2,f2,e3,f3,cnt,records,i(LIM),i(s)))
    s+=length
    if s in (1,4,9) or s%1000<length or s==np0:
        print('prefix',s,*cnt.get().tolist(),round(time.time()-t,2),flush=True)
 assert int(cnt[2])<=LIM
 def val(a):return int(a[0])+(int(a[1])<<64)
 found=set(); total=0
 for i0,j0,h,sign in records[:int(cnt[2])].get():
    a,c=val(A[i0]),val(C[j0]);p=pr[h]
    y=(c+a if sign else abs(c-a))
    assert y>0 and y%(p*p)==0
    if orient==3:assert not sign and c<a<6*c
    if orient==2:assert a<c
    if orient==1:assert a>c
    if powerful(y):
        total+=1
        if gcd(a,c)==1:found.add((a,c,y))
 print("result",k,l,b,*cnt.get().tolist(),total,len(found),sorted(found)[:30],round(time.time()-t,2),flush=True)
 if k==4 and l==4:
    exact=set()
    for j,a in enumerate(map(val,A)):
        for c in map(val,C[:j]):
            if gcd(a,c)>1:continue
            for y in (a+c,a-c):
                if any(y%(p*p)==0 for p in pr) and powerful(y):exact.add((a,c,y))
    assert exact==found
 elif (k,l)==(4,5):assert {(81,32,49),(14641,243,14884)} <= found
 else:assert not found
for code in sys.argv[2:]:
 run(int(code))
 cp.get_default_memory_pool().free_all_blocks()
