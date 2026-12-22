"""Independent CUDA verification of two signed quintic searches. Windows, Python 3, CUDA 12, NumPy."""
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
# Independent direct CUDA test of two exceptional factor pairs in the nine-pair branch.
# No periodic masks. One CUDA block per signed progression.
from collections import defaultdict
pairs=defaultdict(list)
for row in Path('two.txt').read_text().splitlines():
    side,X,Y,i,s,t,l,h=row.split()
    assert side=='C'
    pairs[int(X),int(Y)].append(tuple(map(int,(s,t,l,h))))
expect={(3**7*7**6,5**5):(111524,3214290978,4370,0),(3**7,7**6):(5955000,255576320416,354538,0)}
assert set(pairs)==set(expect)
src=r"""
typedef unsigned long long W;
typedef unsigned I;
template<I p> __device__ __forceinline__ I fifth(I a){
    I b=a*a%p;return b*b%p*a%p;
}
__device__ __constant__ unsigned char qr[]={@@QR@@};
template<I p,I off> __device__ __forceinline__ bool allowed(I X, I Y,I u,int w){
    I a=X%p*fifth<p>(u%p)%p;
    I v=w>=0?(I(w)%p):((p-I(-w)%p)%p);
    I b=Y%p*fifth<p>(v)%p;
    return ((a|b)!=0)&&qr[off+(a+b)%p];
}
extern "C" __global__ void check(const I* A,I X,I Y,int m,int stride,int start,I offset,W* counts){
    I i=offset+blockIdx.x;
    I u=A[i];
    if(!threadIdx.x)atomicAdd(counts,(W)m);
    for(int j=threadIdx.x;j<m;j+=256){
        int w=start+j*stride;
        @@TEST@@
        atomicAdd(counts+2,1ULL);
    }
}
"""
qr=[]
test=[]
for p in range(7,252,2):
    if any(p%i==0 for i in range(2,isqrt(p)+1)):continue
    test.append(f'if(!allowed<{p},{len(qr)}>(X,Y,u,w))continue;')
    squares={i*i%p for i in range(p)}
    qr.extend(str(int(i in squares)) for i in range(p))
    if p==83:test.append('atomicAdd(counts+1,1ULL);')
source=src.replace('@@QR@@',','.join(qr)).replace('@@TEST@@','\n'.join(test))
pr=P();ck(nv.nvrtcCreateProgram(c.byref(pr),source.encode(),b'split.cu',0,None,None))
opts=(c.c_char_p*2)(b'--gpu-architecture=compute_86',b'--std=c++17')
code=nv.nvrtcCompileProgram(pr,2,opts)
s=S();ck(nv.nvrtcGetProgramLogSize(pr,c.byref(s)));msg=c.create_string_buffer(s.value)
ck(nv.nvrtcGetProgramLog(pr,msg));print(msg.value);ck(code)
ck(nv.nvrtcGetPTXSize(pr,c.byref(s)));ptx=c.create_string_buffer(s.value)
ck(nv.nvrtcGetPTX(pr,ptx));mod=P();ck(cu.cuModuleLoadData(c.byref(mod),ptx))

counts=alloc(24)
for (X,Y),windows in pairs.items():
    stop=max(t for s,t,l,h in windows)
    ok=np.ones(stop,dtype=np.bool_)
    for p in range(2,isqrt(stop)+1):
        ok[::p*p]=False
    for p in (3,5,7):
        if (5*X*Y)%p==0:ok[::p]=False
    assert X%3==0 and Y%3 and X%5
    step=12 if Y%5==0 else 60
    rows=pos=0
    zero(counts,6)
    for s,t,l,h in windows:
        u=np.arange(s+(X-s)%8,t,8,dtype=np.uint32)
        u=u[ok[u]]
        ru=u%5
        for a in range(1,5):
            A=X*a**5
            for r in range(2,step,4):
                B=Y*r**5
                if (A+B)%3!=1 or (A+B)%5 not in (1,4):continue
                if Y%5 and (r%5==0 or A*pow(B,-1,25)%25 in (1,2,13)):continue
                vs=u[ru==a]
                if not len(vs):continue
                v=send(vs);rows+=len(vs)
                for left,right in ((l,h),(-h,-l)):
                    first=left+(r-left)%step
                    m=(right-first)//step+1
                    if not m:continue
                    assert 0<m<1<<26 and abs(first)+step*m<1<<30
                    pos+=len(vs)*m
                    chunk=max(1,(1<<27)//m)
                    for k in range(0,len(vs),chunk):
                        run('check',min(chunk,len(vs)-k),1,v,I(X),I(Y),c.c_int(m),c.c_int(step),c.c_int(first),I(k),counts)
                        sync()
                ck(cu.cuMemFree_v2(v))
    data=(rows,*get(counts,3,'Q'))
    log('pair',X,Y,*data)
    assert pos==data[1] and data==expect[X,Y]
log('FINISHED')
