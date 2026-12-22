"""GPU search for the R17 difference at seven. Windows x64, Python 3 and CUDA 12."""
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
    n=len(a)*a.itemsize; q=alloc(n);ck(cu.cuMemcpyHtoD_v2(q,P(a.buffer_info()[0]),S(n)));return q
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
u=1<<26
s=np.ones(u,dtype=bool)
for p in [2]+plist:s[::p]=False
f=np.nonzero(s)[0].astype(np.int64)
hi=1<<128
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


struct Row{U cl,ch,wl,wh; I lo,hi;};
static_assert(sizeof(Row)==40,"record width");
extern "C" __global__ void sweep(const Row* rows,const I* owner,const I* base,I step,
  I*stat,U*out,const I*e2,const I*f2,const I*e3,const I*f3){
    I j=owner[blockIdx.x]; Row r=rows[j];
    I x=r.lo + step*((blockIdx.x-base[j])*256u+threadIdx.x);
    if(x>=r.hi) return;
    U xx=U(x)*x,fl=xx*xx,fh=__umul64hi(xx,xx);
    U al=fl*r.wl,ah=__umul64hi(fl,r.wl)+fl*r.wh+fh*r.wl;
    if(ah<r.ch||(ah==r.ch&&al<=r.cl))return;
    X d;
    {d.l=al-r.cl;d.h=ah-r.ch-(al<r.cl);}
    if(!(d.l|d.h)||(d.l&3)){atomicAdd(stat,1);return;}
    if(!maybe(d,e2,f2,e3,f3))return;
    I k=atomicAdd(stat+1,1);
    if(k<2000000)out[k]=((U)j<<32)+x;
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

def primes(n):
    s=bytearray([1])*(n+1)
    for i in range(2,isqrt(n)+1):
        if s[i]:s[i*i::i]=bytes(len(s[i*i::i]))
    return [p for p in range(2,n+1) if s[p]]
import json,sys
sys.path.insert(0,str(Path.home()/'PrimeLabCUDA2'))
import primelab
N=150000
pp,rec=primelab.primes(1,N)
assert rec['backend']=='cuda' and rec['version']=='2.0.0' and not rec['fallback']
assert pp==primes(N)
assert pp[1:len(plist)+1]==plist
log('prime control',len(pp),rec['backend'],rec['version'],rec['fallback'])

import struct,sys
import domain
log('generator',hashlib.sha256(Path(domain.__file__).read_bytes()).hexdigest())
assert sys.byteorder=='little'
def unpack(r):
    cl,ch,wl,wh,l,h=struct.unpack('<QQQQII',r)
    return cl+(ch<<64),wl+(wh<<64),l,h
def examine(b,sign,rows):
    assert np.all(rows[:,8]%2==1) and np.all(rows[:,9]>rows[:,8]) and int(rows[:,9].max())+256*M<1<<32
    counts=(rows[:,9]-rows[:,8]+M-1)//M
    prefix=np.cumsum(counts,dtype=np.uint64)
    expected=int(prefix[-1])
    log('domain',b,M,len(rows),expected,hashlib.sha256(rows).hexdigest())
    a=tried=0
    hit=[];good=[];prim=[]
    while a<len(rows):
        e=min(len(rows),a+200000,int(np.searchsorted(prefix,tried+(1<<28),side='right')))
        assert e>a
        blocks=(counts[a:e]+255)//256
        base=(np.cumsum(blocks)-blocks).astype(np.uint32)
        owner=np.repeat(np.arange(e-a,dtype=np.uint32),blocks)
        assert 0<len(owner)<2**28 and len(owner)==int(base[-1]+blocks[-1])
        R=transfer(rows[a:e]);O=transfer(owner);B=transfer(base)
        zero(stat,2)
        run('sweep',len(owner),1,R,O,B,I(M),stat,out,e2,f2,e3,f3)
        sync();er,n=get(stat,2,'I')
        assert er==0 and n<2000000
        for value in get(out,n,'Q'):
            j=a+(value>>32);x=value&0xffffffff
            assert a<=j<e
            C,W,l,h=unpack(rows[j])
            assert l<=x<h and x%2==1 and (x-l)%M==0
            A=W*x**4
            J=A+sign*C
            assert A>C and 0<J<1<<128 and J%4==0
            hit.append((j,x))
            if powerful(J):
                good.append((j,x))
                if gcd(A,C)==1:
                    prim.append((j,x))
                    if b:print('record',b,sign,A,C,W,x,J,flush=True)
        for obj in (R,O,B):ck(cu.cuMemFree_v2(obj))
        tried+=int(counts[a:e].sum())
        a=e
        assert tried==int(prefix[e-1])
    assert expected==tried and len(set(hit))==len(hit)
    if not b:
        pred=[(j,x) for j,row in enumerate(rows) for C,W,l,h in [unpack(row)]
              for x in range(l,h,M) if powerful(W*x**4+sign*C)]
        assert pred==sorted(good) and len(good)>=len(rows)
    log('COMPLETE',b,M,tried,len(hit),len(good),len(prim),hashlib.sha256(repr(sorted(hit)).encode()).hexdigest())

for M,sign in [(18,-1),(450,-1)]:
    buf=bytearray()
    for W0 in (1,5**5,3**42):
        for x in (list(range(1001,1033,2))+([3981000001,3930000001] if W0==1 else [])):
            A=W0*x**4
            z=isqrt(A)//2*2+(2 if sign>0 else 0)
            C0=sign*(z*z-A)
            assert 0<C0<W0*(x-M)**4 and W0*(x+M)**4+C0<1<<128
            buf+=C0.to_bytes(16,'little')+W0.to_bytes(16,'little')+struct.pack('<II',x-M,x+M+1)
    examine(0,sign,np.frombuffer(buf,dtype='<u4').reshape(-1,10))

groups=domain.packets()
assert sorted(groups)==sorted(domain.schedule())
for b in (map(int,sys.argv[1:]) if len(sys.argv)>1 else domain.schedule()):
    M,raw=domain.pack(b,groups[b])
    examine(b,-1,raw)
    del raw
log('FINISHED')
