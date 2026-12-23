"""Difference of two squares. Exact odd powerful factors, CUDA 12, CC 8.6.
The table uses positive integers, zero only for an empty bucket. No prime
or squarefreeness sieve is needed. Run without Python optimization."""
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
assert free.value>1900000000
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
source=br"""
typedef unsigned long long U;
typedef unsigned I;
__device__ I pos(U n){
 return I((n*11400714819323198485ULL)>>(64-27));
}
__device__ bool present(const U* T,U n){
 for(I j=pos(n);;j=(j+1)&134217727U){
  U t=T[j];
  if(!t)return false;
  if(t==n)return true;
 }
}
extern "C" __global__ void fill(U* T,const U* v,I N){
 I i=blockIdx.x*256+threadIdx.x;
 if(i>=N)return;
 U x=v[i];
 for(I j=pos(x);;j=(j+1)&134217727U){
  U old=atomicCAS(T+j,0ULL,x);
  if(old==0||old==x)return;
 }
}
extern "C" __global__ void test(const U* T,const U* v,I N,I* failed){
 I i=blockIdx.x*256+threadIdx.x;
 if(i<N&&!present(T,v[i]))atomicAdd(failed,1U);
}
extern "C" __global__ void scan(const U* T,I m,I N,I j0,I flip,I *stats,U *out){
 I i=blockIdx.x*256+threadIdx.x,j=j0+blockIdx.y;
 if(i>=N)return;
 U x=U(2*i+1)<<(m/4),y=2*j+1;
 U a=x*x,b=y*y*y;
 if(flip?(b<=a):(a<=b))return;
 if(!present(T,a+b)||!present(T,flip?b-a:a-b))return;
 I k=atomicAdd(stats,1U);
 if(k<1000000)out[k]=(x<<32)|y;
}
"""
pr=P();ck(nv.nvrtcCreateProgram(c.byref(pr),source,b'split.cu',0,None,None))
opts=(c.c_char_p*2)(b'--gpu-architecture=compute_86',b'--std=c++17')
code=nv.nvrtcCompileProgram(pr,2,opts)
s=S();ck(nv.nvrtcGetProgramLogSize(pr,c.byref(s)));msg=c.create_string_buffer(s.value)
ck(nv.nvrtcGetProgramLog(pr,msg));print(msg.value);ck(code)
ck(nv.nvrtcGetPTXSize(pr,c.byref(s)));ptx=c.create_string_buffer(s.value)
ck(nv.nvrtcGetPTX(pr,ptx));mod=P();ck(cu.cuModuleLoadData(c.byref(mod),ptx))
def top(h,k):
    # Strict inequality v**(100*k) < 2**h.
    l,r=0,1<<((h+100*k-1)//(100*k))
    while r-l>1:
        v=(l+r)//2
        if v**(100*k)<1<<h:l=v
        else:r=v
    return l
jobs=[(m,top(h,4),top(h,6),0) for m,h in [(12,9113),(8,9306),(4,9844)]]
# Reverse, even x and odd y. Rectangles require x^4<2^86 and y^6<2^88.
jobs.extend((m,top(8600,4),top(8800,6),1) for m in range(4,85,4))
lim=max(x*x+y**3 for _,x,y,_ in jobs)
assert lim<1<<51
T=alloc(8<<27);zero(T,2<<27)
w=alloc(4);zero(w,1);out=alloc(8000000)
def strings():
    b=1
    while b**3<=lim:
        yield b,isqrt(lim//b**3)
        b+=2
count=sum((v+1)//2 for b,v in strings())
assert count<1<<27
log("table",lim,count)
def parts():
    for b,v in strings():
        if v<100001:break
        a=np.arange(1,v+1,2,dtype=np.uint64)
        yield a*a*(b**3)
    yield np.fromiter((a*a*b**3 for b,v in strings() if v<100001 for a in range(1,v+1,2)),dtype=np.uint64)
d=hashlib.sha256()
size=0
for values in parts():
    N=len(values);size+=N
    d.update(values)
    dev=send(values)
    run("fill",(N+255)//256,1,T,dev,I(N));sync()
    run("test",(N+255)//256,1,T,dev,I(N),w);sync()
    ck(cu.cuMemFree_v2(dev))
assert size==count and get(w,1,'I')[0]==0
log('insert-and-lookup',size,d.hexdigest())
def block(m,X,Y,reverse):
    N=((X>>(m//4))+1)//2
    M=(Y+1)//2
    assert N>0 and M>0 and (2*N-1)<<(m//4)<=X and X<(2*N+1)<<(m//4)
    assert 2*M-1<=Y<2*M+1 and X*X+Y**3<=lim
    length=max(1,min(4096,360000000//N))
    pairs=[]
    for start in range(0,M,length):
        end=min(M,start+length);zero(w,1)
        run('scan',(N+255)//256,end-start,T,I(m),I(N),I(start),I(reverse),w,out)
        sync();nh=get(w,1,'I')[0]
        assert nh<=1000000
        if nh:
            for z in get(out,nh,'Q'):
                x=z>>32;y=z&0xffffffff
                assert 1<=x<=X and (x&-x)==1<<(m//4) and (y&1) and start<=y//2<end
                assert (x*x<y**3)==bool(reverse)
                pairs.append((x,y))
    assert len(pairs)==len(set(pairs))
    bad=[p for p in pairs if gcd(*p)==1]
    log('row',m,X,Y,reverse,N,M,N*M,len(pairs),len(bad),hashlib.sha256(repr(sorted(pairs)).encode()).hexdigest())
    if bad:log('primitive',bad[:10])
    return sorted(pairs),len(bad),N*M
def trial(n):
    p=3
    while p*p<=n:
        if n%p==0:
            if n%(p*p):return False
            while n%p==0:n//=p
        p+=2
    return n==1
for reverse in (0,1):
    exp=[(x,y) for x in range(2,801,4) for y in range(1,120,2) if (x*x<y**3)==bool(reverse) and trial(x*x+y**3) and trial(abs(x*x-y**3))]
    assert block(4,800,119,reverse)[0]==exp
log('controls-passed')
total=bad=hits=0
for m,X,Y,s in jobs[:2]+jobs[3:]+jobs[2:3]:
    p,b,n=block(m,X,Y,s)
    for x,y in p:print("pair",m,s,x,y,flush=True)
    total+=n;bad+=b;hits+=len(p)
log('COMPLETE',total,hits,bad)
assert not bad
