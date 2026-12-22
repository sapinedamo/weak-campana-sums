"""GPU search for odd fourth-full inputs and projected sixth-full inputs. Windows x64, Python 3 and CUDA 12."""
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
ps={2:plist[::-1][:24],3:[p for p in reversed(plist) if p%3==1][:14]}
print('characters',ps,flush=True)
u=1<<19
s=np.ones(u,dtype=bool)
for p in [2]+plist:s[::p]=False
f=np.nonzero(s)[0].astype(np.int64)
hi=1<<95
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
    return transfer(edges),transfer(f[idx].astype(np.uint32)),edges,f[idx],tab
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
for p in plist:
    z=1<<128;a=pow(p,-1,z);b=(z-1)//p
    src+='if(!strip(x,%dULL,%dULL,%dULL,%dULL))return false;\n'%(a%(1<<64),a>>64,b%(1<<64),b>>64)
src+=r"""
 I h=key2(x);
 for(I i=e2[h];i<e2[h+1];i++)if(factor(x,f2[i]))return true;
 h=key3(x);
 for(I i=e3[h];i<e3[h+1];i++)if(factor(x,f3[i]))return true;
 return false;
}
extern "C" __global__ void twist(const U* ys,const U* xs,I n,I*stat,U*out,
 const I*e2,const I*f2,const I*e3,const I*f3){
    I j=blockIdx.y,i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=n)return;
    X A={ys[j],ys[j+gridDim.y]},B={xs[i],xs[i+n]};
    if(A.h<B.h || (A.h==B.h && A.l<=B.l))return;
    X d={A.l-B.l,A.h-B.h-(A.l<B.l)};
    if((d.l&3)!=0||d.h>=(1ull<<31)){atomicAdd(stat,1);return;}
    if(!maybe(d,e2,f2,e3,f3))return;
    I k=atomicAdd(stat+1,1);
    if(k<2000000)out[k]=((U)j<<32)+i;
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
    for p in [2]+plist:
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
pr=P();ck(nv.nvrtcCreateProgram(c.byref(pr),source.encode(),b'split.cu',0,None,None))
opts=(c.c_char_p*2)(b'--gpu-architecture=compute_86',b'--std=c++17')
code=nv.nvrtcCompileProgram(pr,2,opts)
s=S();ck(nv.nvrtcGetProgramLogSize(pr,c.byref(s)));msg=c.create_string_buffer(s.value)
ck(nv.nvrtcGetProgramLog(pr,msg));print(msg.value);ck(code)
ck(nv.nvrtcGetPTXSize(pr,c.byref(s)));ptx=c.create_string_buffer(s.value)
ck(nv.nvrtcGetPTX(pr,ptx));mod=P();ck(cu.cuModuleLoadData(c.byref(mod),ptx))
stat=alloc(8);out=alloc(8*2000000)
"""Integer enlargement of the root domain. Floors use bit lengths only."""
from math import gcd,isqrt
from bisect import bisect_right
def primes(n):
    s=bytearray([1])*(n+1)
    for i in range(2,isqrt(n)+1):
        if s[i]:s[i*i::i]=bytes(len(s[i*i::i]))
    return [p for p in range(2,n+1) if s[p]]
import json,sys
sys.path.insert(0,str(Path.home()/'PrimeLabCUDA2'))
import primelab
N=2100000
pp,rec=primelab.primes(1,N)
assert rec['backend']=='cuda' and rec['version']=='2.0.0' and not rec['fallback']
assert pp==primes(N)
log('prime control',len(pp),json.dumps(rec,sort_keys=True))
def split(seq):
    return np.array([[i&((1<<64)-1) for i in seq],[i>>64 for i in seq]],np.uint64)
def value(x,i):return int(x[0,i])+(int(x[1,i])<<64)
def fourth(H,r):
    cap=(1<<H)-1
    B=[]
    def visit(v,k):
        if v%4==r:B.append(v)
        for h in range(k,len(pp)):
            p=int(pp[h]);b=v*(p**5)
            if b>cap:break
            for j in range(3):
                if b>cap:break
                visit(b,h+1)
                b*=p
    assert pp[0]==2 and int(pp[-1])**5>cap
    visit(1,1)
    B.sort()
    ns=[(isqrt(isqrt(cap//b))+1)//2 for b in B]
    x=np.empty((2,sum(ns)),dtype=np.uint64)
    z=0
    for b,n in zip(B,ns):
        for j in range(1,2*n,2):
            m=b*j**4
            x[0,z]=m&((1<<64)-1);x[1,z]=m>>64;z+=1
    assert z==x.shape[1] and int(x[1].max())<1<<(H-64)
    return x
def scan(H,r,ys,x):
    n=x.shape[1]
    assert n<2**31 and n>0 and len(ys)>0
    xy=send(x.ravel())
    hit=[]
    step=min(64000,max(1,(1<<27)//n))
    log('domain',H,r,len(ys),n,len(ys)*n,hashlib.sha256(x.tobytes()).hexdigest(),hashlib.sha256(split(ys).tobytes()).hexdigest(),step)
    for j in range(0,len(ys),step):
        sub=ys[j:j+step]
        yy=send(split(sub).ravel());zero(stat,2)
        run('twist',(n+255)//256,len(sub),yy,xy,I(n),stat,out,e2,f2,e3,f3)
        sync();er,cn=get(stat,2,'I');ck(cu.cuMemFree_v2(yy))
        assert er==0 and cn<2000000
        hit.extend((int(v&0xffffffff),j+(v>>32)) for v in get(out,cn,'Q'))
        if j%(step*160)==0:log('progress',H,r,j,len(hit))
    ck(cu.cuMemFree_v2(xy));hit.sort()
    assert len(set(hit))==len(hit)
    good=[]
    for i,j in hit:
        a=value(x,i); b=ys[j]; d=b-a
        assert 0<d<1<<95 and d%4==0
        if powerful(d):good.append((a,b,gcd(a,b)))
    if H==0:
        def trial(n):
            i=2
            while i*i<=n:
                e=0
                while n%i==0:e+=1;n//=i
                if e==1:return False
                i+=1
            return n==1
        truth=[(value(x,i),b,gcd(value(x,i),b)) for i in range(n) for b in ys if value(x,i)<b and trial(b-value(x,i))]
        assert good==truth and any(g==1 for a,b,g in good)
    else:
        for a,b,g in good: print("power",H,r,a,b,g,flush=True)
        assert not any(g==1 for a,b,g in good)
    log("COMPLETE",H,r,len(ys)*n,len(hit),len(good),sum(g==1 for a,b,g in good),hashlib.sha256(repr(hit).encode()).hexdigest())
for r in (1,3):
    scan(0,r,list(range(1000+r,1700,4)),split(list(range(r,1400,4))))
L=list(map(int,Path('list.txt').read_text().split()))
assert len(L)==157675 and L==sorted(set(L))
for H in map(int,sys.argv[1:]):
    assert 87<=H<=94
    for r in (1,3):
        C=[x for x in L if x.bit_length()==H+1 and x%4==r]
        scan(H,r,C,fourth(H+1,r))
log('FINISHED')
