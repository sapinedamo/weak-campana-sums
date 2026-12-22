"""GPU replay for odd sums in directed rational rectangles. Windows x64, Python 3 and CUDA 12."""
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
ps={2:plist[::-1][:22],3:[p for p in reversed(plist) if p%3==1][:13]}
print('characters',ps,flush=True)
import sys
def reference(N):
    b=np.ones(N+1,dtype=bool);b[:2]=False
    for j in range(2,isqrt(N)+1):
        if b[j]:b[j*j::j]=False
    return np.flatnonzero(b)
u=38600000
assert u**5 > 1<<126
# PRIME SOURCE
sys.path.insert(0,str(Path.home()/'PrimeLabCUDA2'))
import primelab
pp,rec=primelab.primes(1,u)
assert rec['backend']=='cuda' and rec['version']=='2.0.0' and not rec['fallback']
assert np.array_equal(pp,reference(u))
log('primes',len(pp),rec['backend'],rec['version'])
# END SOURCE
s=np.ones(u,dtype=bool)
for p in pp:
    if p>127:break
    s[::int(p)]=False
del pp
f=np.nonzero(s)[0].astype(np.int64)
hi=1<<126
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
extern "C" __global__ void twist(const I* ys,U c,const I* xs,I n,I*stat,U*out,
 const I*e2,const I*f2,const I*e3,const I*f3){
    I j=blockIdx.y,i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=n)return;
    I y=ys[j]; U a=(U)y*y*y;
    I x=xs[i];
    U b=(U)x*x;
    X B={a*a,__umul64hi(a,a)},A={b*b,__umul64hi(b,b)};
    B.h=B.h*c+__umul64hi(B.l,c); B.l*=c;
    X d={A.l+B.l,A.h+B.h+(A.l+B.l<A.l)};
    if((!d.h&&!d.l)||(y&&d.l%4)){atomicAdd(stat,1);return;}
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
def units(lo,hi,three=False):
    ok=np.ones(hi-lo,dtype=bool)
    for p in ([2] if three else [2,3]):ok[-lo%p::p]=False
    for a in range(3,isqrt(hi)+1,2):
        r=a*a;t=-lo%r
        if t<len(ok):ok[t::r]=False
    return np.array(np.flatnonzero(ok)+lo,dtype=np.uint32)
def run_box(k,h,xs,ys):
    coeff=k**7
    size=len(xs)
    if not len(ys):log("empty",k,h);return
    assert 0<size<1<<24 and 0<len(ys)<65536
    assert int(xs[-1])**4+coeff*int(ys[-1])**6 < 1<<128 and int(ys[-1])**3 < 1<<64
    digest=hashlib.sha256(xs.tobytes()+ys.tobytes()).hexdigest()
    Y=send(ys);X=send(xs)
    step=min((1<<28)//size,65535)
    hit=[]
    for j in range(0,len(ys),step):
        zero(stat,2)
        run('twist',(size+255)//256,min(step,len(ys)-j),shift(Y,j),U(coeff),X,I(size),stat,out,e2,f2,e3,f3)
        sync();er,cn=get(stat,2,'I')
        assert er==0 and cn<2000000
        hit.extend((int(v&0xffffffff),j+(v>>32)) for v in get(out,cn,'Q'))
    for obj in (Y,X):ck(cu.cuMemFree_v2(obj))
    hit.sort()
    assert len(set(hit))==len(hit)
    good=[]
    def val(i,j):return int(xs[i])**4+coeff*int(ys[j])**6
    for i,j in hit:
        q=val(i,j)
        assert 0<q<1<<128
        if powerful(q):good.append((i,j))
    if not h:
        def trial(q):
            d=2
            while d*d<=q:
                e=0
                while q%d==0:q//=d;e+=1
                if e==1:return False
                d+=1
            return q==1
        assert good==[(i,j) for i in range(size) for j in range(len(ys)) if trial(val(i,j))]
        assert len(good)>=size
    else:
        for i,j in good:print('record',k,h,int(xs[i]),int(ys[j]),flush=True)
        assert not any(gcd(int(xs[i]),int(ys[j]))==1 for i,j in good)
    log("box",k,h,size,len(ys),size*len(ys),len(hit),len(good),digest,hashlib.sha256(repr(hit).encode()).hexdigest())
def bases(x,X,k,first):
    a=units(x,X)
    a=a[a%k!=0]
    if first and k%3==2:
        a=a[((a%9)**4+k**7%9)%9==0]
    return np.ascontiguousarray(a)
run_box(11,0,array('I',range(21,61,2)),array('I',[0,1,3,5]))
lines=Path(sys.argv[1]).read_text().splitlines()
for line in lines:
    k,h,i,j,x,X,y,Y=map(int,line.split())
    assert k%4==3 and k>=11 and X<=1<<32 and 0<y<Y
    run_box(k,h,bases(x,X,k,True),bases(y,Y,k,False))
log('FINISHED',len(lines))
