"""Exact simple-prime test for the odd part of the fourth power plus one. Windows CUDA 12."""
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
import sys
def reference(N):
    b=np.ones(N+1,dtype=bool);b[:2]=False
    for j in range(2,isqrt(N)+1):
        if b[j]:b[j*j::j]=False
    return np.flatnonzero(b)
u=1<<22
assert u**5>1<<108
# PRIME SOURCE
sys.path.insert(0,str(Path.home()/'PrimeLabCUDA2'))
import primelab
pp,rec=primelab.primes(1,u)
assert rec['backend']=='cuda' and rec['version'] in ('2.0.0','3.1.0','4.0.0') and not rec['fallback']
assert np.array_equal(pp,reference(u))
log('primes',len(pp),{k:rec.get(k) for k in ['backend','version','fallback','method','engine','batches','profile','lo','hi']})
# END SOURCE
N=1<<27
rows=[]
for p in map(int,pp):
    if p%8!=1:continue
    for a in range(2,p):
        z=pow(a,(p-1)//8,p)
        if pow(z,4,p)==p-1:break
    roots={z,p-z,pow(z,3,p),p-pow(z,3,p)}
    assert len(roots)==4
    for r in sorted(roots):
        f=r**4+1
        assert f%p==0
        j=(-(f//p)*pow(4*r**3,-1,p))%p
        assert ((r+j*p)**4+1)%(p*p)==0
        rows.append((p,r,j))
print('primes',len(rows)//4,flush=True)
source=r"""
extern "C" __global__ void strike(unsigned *mask,const unsigned *rows,unsigned N,unsigned count){
    for(unsigned i=blockIdx.x;i<count;i+=gridDim.x){
    const unsigned *v=rows+3*i;
    unsigned p=v[0],r=v[1],j=v[2];
    if(!p) continue;
    for(unsigned k=threadIdx.x; k<=(N-1-r)/p; k+=blockDim.x){
        unsigned x=r+k*p;
        if(k%p!=j) atomicOr(mask+(x>>5),1u<<(x&31));
    }
    }
}
"""
pr=P();ck(nv.nvrtcCreateProgram(c.byref(pr),source.encode(),b'split.cu',0,None,None))
opts=(c.c_char_p*2)(b'--gpu-architecture=compute_86',b'--std=c++17')
code=nv.nvrtcCompileProgram(pr,2,opts)
s=S();ck(nv.nvrtcGetProgramLogSize(pr,c.byref(s)));msg=c.create_string_buffer(s.value)
ck(nv.nvrtcGetProgramLog(pr,msg));print(msg.value);ck(code)
ck(nv.nvrtcGetPTXSize(pr,c.byref(s)));ptx=c.create_string_buffer(s.value)
ck(nv.nvrtcGetPTX(pr,ptx));mod=P();ck(cu.cuModuleLoadData(c.byref(mod),ptx))
tab=send(np.array(rows,dtype=np.uint32).ravel())
mask=alloc(N//8);zero(mask,N//32)
# Limit device occupancy and yield between tiles on a shared workstation.
for base in range(0,len(rows),2048):
    step=min(2048,len(rows)-base)
    run('strike',2,1,mask,shift(tab,3*base),I(N),I(step))
    sync()
    time.sleep(0.01)
sync()
v=np.unpackbits(np.frombuffer(get(mask,N//32,'I'),dtype=np.uint8),bitorder='little')
log("mask",hashlib.sha256(v).hexdigest())
special={}
for p,r,j in rows:
    for x in range(r+p*j,N,p*p):
        if v[x]:continue
        n=special.get(x, (x**4+1)>>(x&1))
        assert n%(p*p)==0
        while n%p==0:n//=p
        special[x]=n
for b in (0,1):
    keep=np.flatnonzero(v[2+b::2]==0)*2+2+b
    ns=hits=0
    for x in map(int,keep):
        a=special.get(x,0)
        if a:ns+=1
        else:a=(x**4+1)>>b
        t=round(a**(1/3))
        while t**3>a:t-=1
        while (t+1)**3<=a:t+=1
        if isqrt(a)**2==a or t**3==a:
            print('hit',x);hits+=1
    print('parity',b,'tested',N//2-1,'retained',len(keep),'stripped',ns,'hits',hits,flush=True)
    assert not hits
log('complete')
