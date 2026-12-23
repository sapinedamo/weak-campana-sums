"""Recompute signed fifth powers, Windows CUDA 12, Python with NumPy. No CPU fallback."""
import ctypes as c, os, time, hashlib
from pathlib import Path
from array import array
from math import isqrt,gcd
if not __debug__:raise RuntimeError('assertions required')
start=time.monotonic()
def log(*s):print(*s,round(time.monotonic()-start,3),flush=True)
U=c.c_uint64;I=c.c_uint32;P=c.c_void_p;S=c.c_size_t
home=Path(os.environ['CUDA_PATH'])/'bin'
DLL=os.add_dll_directory(str(home))
nv=c.WinDLL(str(home/'nvrtc64_120_0.dll'))
cu=c.WinDLL('nvcuda.dll')
def ck(code):
    if code: raise RuntimeError(code)
ck(cu.cuInit(0))
device=I();ck(cu.cuDeviceGet(c.byref(device),0))
name=c.create_string_buffer(128);ck(cu.cuDeviceGetName(name,128,device))
version=I();ck(cu.cuDriverGetVersion(c.byref(version)))
ctx=P();ck(cu.cuDevicePrimaryCtxRetain(c.byref(ctx),device));ck(cu.cuCtxSetCurrent(ctx))
free=S();total=S();ck(cu.cuMemGetInfo_v2(c.byref(free),c.byref(total)))
log('cuda',name.value,version.value,free.value,'fallback=false',hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
assert free.value>3000000000
def alloc(n):
    q=U();ck(cu.cuMemAlloc_v2(c.byref(q),S(n)));return q
def sync():ck(cu.cuCtxSynchronize())
def zero(q,n):ck(cu.cuMemsetD32_v2(q,0,S(n)))
def send(a):
    n=len(a)*a.itemsize; q=alloc(n);ck(cu.cuMemcpyHtoD_v2(q,P(a.ctypes.data if hasattr(a,"ctypes") else a.buffer_info()[0]),S(n)));return q
def get(q,n,kind):
    a=array(kind,[0])*n;ck(cu.cuMemcpyDtoH_v2(P(a.buffer_info()[0]),q,S(n*a.itemsize)));return a
def run(kernel,X,Y,*args):
    f=P();ck(cu.cuModuleGetFunction(c.byref(f),mod,kernel.encode()))
    v=(P*len(args))(*(c.addressof(x) for x in args))
    ck(cu.cuLaunchKernel(f,X,Y,1,256,1,1,0,None,v,None))
def shift(z,j):return U(z.value+4*j)
import numpy as np
plist=[p for p in range(3,128,2) if all(p%i for i in range(2,isqrt(p)+1))]
def transfer(A):
    return send(array('I',A.tobytes()))

ps={2:[p for p in plist if p<127 and p%5 not in (0,1)],3:[p for p in plist if p%3==1 and p%5 not in (0,1)]}
assert (len(ps[2]),len(ps[3]))==(22,12)
print('characters',ps,flush=True)
import sys
def reference(N):
    b=np.ones(N+1,dtype=bool);b[:2]=False
    for j in range(2,isqrt(N)+1):
        if b[j]:b[j*j::j]=False
    return np.flatnonzero(b)
u=1<<20
assert u**5>5*(1<<96)
# PRIME SOURCE
sys.path.insert(0,str(Path.home()/'PrimeLabCUDA2'))
import primelab
pp,rec=primelab.primes(1,u)
assert rec['backend']=='cuda' and rec['version'] in ('2.0.0','3.1.0','4.0.0') and not rec['fallback']
assert np.array_equal(pp,reference(u))
log('primes',len(pp),{k:rec.get(k) for k in ['backend','version','fallback','method','engine','batches','profile','lo','hi']})
# END SOURCE
s=np.ones(u,dtype=bool)

for p in pp:
    if int(p)%5!=1:s[::int(p)]=False
f=np.nonzero(s)[0].astype(np.int64)
assert len(f)==29048 and f[0]==1
src=r"""
typedef unsigned long long U;
typedef unsigned I;
struct X{U l,h;};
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
    return transfer(edges),transfer(f[idx].astype(np.uint32)),edges,f[idx],tab
e2,f2,E2,F2,T2=makekey(2)
e3,f3,E3,F3,T3=makekey(3)
src+=r"""
__device__ bool maybe(X x,const I* e2,const I* f2,const I* e3,const I* f3){
 I h=key2(x);
 for(I i=e2[h];i<e2[h+1];i++)if(factor(x,f2[i]))return true;
 h=key3(x);
 for(I i=e3[h];i<e3[h+1];i++)if(factor(x,f3[i]))return true;
 return false;
}

extern "C" __global__ void fifth(const I* ds,I N,I*stat,U*out,
 const I*e2,const I*f2,const I*e3,const I*f3){
    I d=ds[blockIdx.y],x=(d>>1)+1+blockIdx.x*blockDim.x+threadIdx.x;
    if(x>=N||d==x)return;
    if((d%2==0&&x%2==0)||(d%3==0&&x%3==0)||(d%5==0&&x%5==0))return;
    U a=(U)d*d,b=d%5?a:a/5;
    U r=x<d?(U)x*(d-x):(U)x*(x-d), t=(x<d?a-r:a+r)*(d%5?5:1);
    X w={a*b,__umul64hi(a,b)};
    U l=r*t,h=__umul64hi(r,t);
    if(x<d){w.h-=h+(w.l<l);w.l-=l;}
    else {w.l+=l;w.h+=h+(w.l<l);}
    if(!(w.l&1)||w.h>=(1ULL<<35)){atomicAdd(stat,1);return;}
    if(!maybe(w,e2,f2,e3,f3))return;
    I k=atomicAdd(stat+1,1);
    if(k<2000000)out[k]=((U)d<<32)+x;
}
"""
source=src
def icbrt(x):
    lo=0;h=1<<((x.bit_length()+2)//3)
    while lo+1<h:
        a=(lo+h)//2
        if a**3>x:h=a
        else:lo=a
    return lo
def powerful(x):
    for k,edge,fact,tab in [(2,E2,F2,T2),(3,E3,F3,T3)]:
        h=0
        for p in ps[k]:h=h*k+tab[p][x%p]
        for r in fact[edge[h]:edge[h+1]]:
            q,rem=divmod(x,int(r)**(5-k))
            if not rem and (isqrt(q) if k==2 else icbrt(q))**k==q:return True
    return False
pr=P();ck(nv.nvrtcCreateProgram(c.byref(pr),source.encode(),b'split.cu',0,None,None))
opts=(c.c_char_p*2)(b'--gpu-architecture=compute_86',b'--std=c++17')
code=nv.nvrtcCompileProgram(pr,2,opts)
s=S();ck(nv.nvrtcGetProgramLogSize(pr,c.byref(s)));msg=c.create_string_buffer(s.value)
ck(nv.nvrtcGetProgramLog(pr,msg));print(msg.value);ck(code)
ck(nv.nvrtcGetPTXSize(pr,c.byref(s)));ptx=c.create_string_buffer(s.value)
ck(nv.nvrtcGetPTX(pr,ptx));mod=P();ck(cu.cuModuleLoadData(c.byref(mod),ptx))
stat=alloc(8);out=alloc(8*2000000)

def small(n):
    p=2
    while p*p<=n:
        e=0
        while n%p==0:n//=p;e+=1
        if e==1:return False
        p+=1
    return n==1
def test(B):
    N=1<<B
    D=sorted({g*b**3*a*a for g in (1,5) for b in range(1,512)
              for a in range(1,1+isqrt((2*N-2)//(g*b**3)))})
    pos=sum(N-d//2-1-(d<N) for d in D)
    posplus=sum(max(0,min(N,d)-1-d//2) for d in D)
    digest=hashlib.sha256(); pairs=[];hits=0;prim=0
    dd=send(array('I',D))
    for j in range(0,len(D),96):
        n=min(96,len(D)-j)
        zero(stat,2)
        run('fifth',(N-D[j]//2+255)//256,n,shift(dd,j),I(N),stat,out,e2,f2,e3,f3)
        sync();er,cn=get(stat,2,'I')
        assert er==0 and cn<2000000
        hit=sorted(get(out,cn,'Q'))
        assert len(set(hit))==len(hit)
        digest.update(array('Q',hit).tobytes());hits+=len(hit)
        for z in hit:
            d=z>>32;x=z&0xffffffff;y=d-x
            assert 0<abs(y)<x<N
            if gcd(x,d)!=1:continue
            prim+=1
            W,rem=divmod(x**5+y**5,d*(5 if d%5==0 else 1))
            assert rem==0 and W%2==1 and W%5 and W<5*N**4
            if powerful(W):pairs.append((x,y))
        if j%1920==0:log('progress',B,j+n,len(D),hits,prim)
    if B<=8:
        direct=[(x,y) for x in range(2,N) for y in range(1-x,x) if y and gcd(x,y)==1 and small(x**5+y**5)]
        assert sorted(pairs)==direct
    log('complete',B,len(D),pos,posplus,pos-posplus,hits,prim,len(pairs),digest.hexdigest())
    assert not pairs
    ck(cu.cuMemFree_v2(dd))
for b in [7,8,24]:test(b)
