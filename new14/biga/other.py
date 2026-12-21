"""GPU search for even fourth-full against odd six-full. Windows x64, Python 3 and CUDA 12."""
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
import sys,json
from extra import primes,domain,digest
sys.path.insert(0,str(Path.home()/'PrimeLabCUDA2'))
import primelab
pp,receipt=primelab.primes(1,18000)
assert pp==primes() and receipt['backend']=='cuda' and receipt['fallback'] is False and receipt['version']=='2.0.0'
log('match',len(pp),json.dumps(receipt,sort_keys=True))
plist=[p for p in pp if 3<=p<128]
def transfer(A):
    return send(array('I',A.tobytes()))
ps={2:plist[::-1][:24],3:[p for p in reversed(plist) if p%3==1][:14]}
print('characters',ps,flush=True)
u=1<<20
s=np.ones(u,dtype=bool)
for p in [2]+plist:s[::p]=False
f=np.nonzero(s)[0].astype(np.int64)
hi=1<<100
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
extern "C" __global__ void cross(const I *xs,const X *ys,I len,I*stat,U*out,
 const I*e2,const I*f2,const I*e3,const I*f3){
    I i=blockIdx.x*blockDim.x+threadIdx.x;
    I j=blockIdx.y;
    if(i>=len||j>=xs[3*i+2])return;
    U x=xs[3*i],q=xs[3*i+1];
    U b=x*x,r=q*b;
    X A={b*r,__umul64hi(b,r)},C=ys[j];
    if(A.h<C.h||(A.h==C.h&&A.l<=C.l))return;
    for(I t=0;t<2;t++){
        X d;
        if(t)d={A.l+C.l,A.h+C.h+(A.l+C.l<A.l)};
        else d={A.l-C.l,A.h-C.h-(A.l<C.l)};
        if(!(d.l&1)||d.h>=(1ull<<36)){atomicAdd(stat,1);continue;}
        if(!maybe(d,e2,f2,e3,f3))continue;
        I k=atomicAdd(stat+1,1);
        if(k<2000000)out[k]=((U)j<<33)+((U)i<<1)+t;
    }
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

def test(h,A,C):
    log('window',*digest(h,A,C))
    assert 0<2*len(A)*len(C)<2**32-2000000 and len(C)<65536
    aa=send(array("I",A.astype('<u4').tobytes()))
    cc=send(array("Q",b''.join(x.to_bytes(16,'little') for x in C)))
    zero(stat,2)
    run('cross',(len(A)+255)//256,len(C),aa,cc,I(len(A)),stat,out,e2,f2,e3,f3)
    sync();er,cn=get(stat,2,'I')
    assert er==0 and cn<2000000
    hit=sorted((v>>1&0xffffffff,v>>33,v&1) for v in get(out,cn,'Q'))
    assert len(set(hit))==cn
    good=[];prim=[]
    for i,j,t in hit:
        x,q,n=map(int,A[i]);a=q*x**4;c0=C[j]
        assert a>c0 and j<n
        d=a+c0 if t else a-c0
        if powerful(d):
            good.append((i,j,t))
            if gcd(a,c0)==1:prim.append((a,c0,t))
    log('records',cn,hashlib.sha256(repr(hit).encode()).hexdigest(),len(good),len(prim),prim[:3])
    if h>=0:assert not prim
    else:
        def exact(n):
            j=2
            while j*j<=n:
                e=0
                while n%j==0:n//=j;e+=1
                if e==1:return False
                j+=1
            return n==1
        oracle=[(i,j,t)for i,(x,q,n)in enumerate(A.tolist()) for j,c0 in enumerate(C[:n])for t in range(2) if (a:=q*x**4)>c0 and exact(a+c0 if t else a-c0)]
        assert oracle==good and len(prim)>0
    return cn,len(good)
zz=list(range(2,501,2))
test(-1,np.array([(x,q,250)for x in range(1,14,2)for q in (1,3,5)],dtype=np.uint32),zz)
tot=ret=power=0
for h,A,C in domain(pp):
    cn,k=test(h,A,C);tot+=int(A[:,2].sum());ret+=cn;power+=k
log('COMPLETE',tot,ret,power)
