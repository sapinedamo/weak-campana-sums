"""Finite tests of independent scalar levels and signed exchanges. CUDA 12, Windows, 64-bit CPython. No external libraries."""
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
assert free.value>134217728
def alloc(n):
    q=U();ck(cu.cuMemAlloc_v2(c.byref(q),S(n)));return q
def sync():ck(cu.cuCtxSynchronize())
def zero(q,n):ck(cu.cuMemsetD32_v2(q,0,S(n)))
def get(q,n,kind):
    a=array(kind,[0])*n;ck(cu.cuMemcpyDtoH_v2(P(a.buffer_info()[0]),q,S(n*a.itemsize)));return a
def run(kernel,X,Y,*args):
    f=P();ck(cu.cuModuleGetFunction(c.byref(f),mod,kernel.encode()))
    v=(P*len(args))(*(c.addressof(x) for x in args))
    ck(cu.cuLaunchKernel(f,X,Y,1,256,1,1,0,None,v,None))
source=r"""
extern "C" __global__ void check(unsigned *out,unsigned offset){
 unsigned id=offset+blockIdx.x*blockDim.x+threadIdx.x;
 int a[8],x[8],m=7,M=0;
 unsigned code=0;
 for(int j=0;j<8;++j){
    a[j]=(id>>(3*j))&7;
    if(a[j]<m)m=a[j];if(a[j]>M)M=a[j];
 }
 // Sources on disjoint level sets. Each previous minimum is uniform.
 for(int j=0;j<8;++j)x[j]=m;
 for(int t=m+1;t<=M;++t)for(int j=0;j<8;++j){
    int y=(a[j]==t)?t:m;
    if((x[j]<y?x[j]:y)!=m)code|=1;
    if(y>x[j])x[j]=y;
 }
 for(int j=0;j<8;++j)if(x[j]!=a[j])code|=2;
 // Absorb the largest level with a complementary binary list.
 for(int t=M;t>m;--t)for(int j=0;j<8;++j){
    int y=(a[j]==t)?m:t;
    if((x[j]>y?x[j]:y)!=t)code|=4;
    if(y<x[j])x[j]=y;
 }
 for(int j=0;j<8;++j)if(x[j]!=m)code|=8;
 // Different-class dot product across a clipping round:
 // at one end the low entry runs from -h to -y, its opposite is +y.
 int b=id&63,c=(id>>6)&63,h=(id>>12)&63,d=(id>>18)&63;
 long long delta=0;
 for(int j=1;j<=d;++j){
   long long y=h+j;
   long long before=(-h*b)*(y*c)+(-y*b)*((h+d)*c);
   long long after=(-y*b)*(y*c)+(-h*b)*((h+d)*c);
   delta+=2*(after-before);
 }
 if(3*delta!=(long long)b*c*(d*d*d-d))code|=16;
 out[id-offset]=code | ((M-m)<<8);
}
"""
pr=P();ck(nv.nvrtcCreateProgram(c.byref(pr),source.encode(),b'split.cu',0,None,None))
opts=(c.c_char_p*2)(b'--gpu-architecture=compute_86',b'--std=c++17')
code=nv.nvrtcCompileProgram(pr,2,opts)
s=S();ck(nv.nvrtcGetProgramLogSize(pr,c.byref(s)));msg=c.create_string_buffer(s.value)
ck(nv.nvrtcGetProgramLog(pr,msg));print(msg.value);ck(code)
ck(nv.nvrtcGetPTXSize(pr,c.byref(s)));ptx=c.create_string_buffer(s.value)
ck(nv.nvrtcGetPTX(pr,ptx));mod=P();ck(cu.cuModuleLoadData(c.byref(mod),ptx))
tile=1<<18
p=alloc(4*tile)
hist=[0]*8
for start_id in range(0,1<<24,tile):
    ck(cu.cuMemsetD32_v2(p,0xffffffff,S(tile)))
    run('check',tile//256,1,p,I(start_id))
    sync()
    data=get(p,tile,'I')
    for part in data:
        assert (part&255)==0,(start_id,part)
        hist[part>>8]+=1
    time.sleep(.008)
print('profiles',sum(hist),'spread',*hist,flush=True)
assert hist==[8]+[(8-d)*((d+1)**8-2*d**8+(d-1)**8) for d in range(1,8)]
log('rounds',64**4,'errors',0,'batches',64)
