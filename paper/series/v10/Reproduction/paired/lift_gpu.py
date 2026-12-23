"""Count eligible lifts from exponent residues modulo three. Windows, NVRTC 12. Requires a CUDA GPU. No CPU fallback."""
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
using u64=unsigned long long;
extern "C" __global__ void counts(const u64 *data,const unsigned char *sf,unsigned *out,unsigned offset){
  unsigned i=offset+blockIdx.x;
  const u64 *p=data+i*4;
  u64 N=p[0]; unsigned y=p[1],B=p[2],m=N&7;
  unsigned lo=p[3],hi=p[3]>>32;
  unsigned a=0,b=0;
  for(unsigned r=threadIdx.x+1;r<=y/2;r+=256){
    unsigned j=y-unsigned((u64(r)*r)%y);
    bool unit=true;
    for(unsigned k=lo;k<hi;k++)if(r%unsigned(data[k])==0){unit=false;break;}
    for(unsigned d=j;d<(m%4==3?2*B:B);d+=y){
      unsigned v=d>>1;
      if(m%4==3){
        if((d&7)!=m-1 || u64(d)*v*v>=N)continue;
      }else if(d&1){
        v=d;
        if(u64(d)*d*d*(m==5?4:16)>=N)continue;
      }else if(m!=1 || (d&3)!=2 || u64(d)*d*d>=N)continue;
      if(!sf[v]) continue;
      a++; b+=unit;
    }
  }
  for(int s=16;s;s>>=1){
    a+=__shfl_down_sync(0xffffffff,a,s);
    b+=__shfl_down_sync(0xffffffff,b,s);
  }
  if(!(threadIdx.x%32)){atomicAdd(out+2*i,a);atomicAdd(out+2*i+1,b);}
}
"""
pr=P();ck(nv.nvrtcCreateProgram(c.byref(pr),source.encode(),b'split.cu',0,None,None))
opts=(c.c_char_p*2)(b'--gpu-architecture=compute_86',b'--std=c++17')
code=nv.nvrtcCompileProgram(pr,2,opts)
s=S();ck(nv.nvrtcGetProgramLogSize(pr,c.byref(s)));msg=c.create_string_buffer(s.value)
ck(nv.nvrtcGetProgramLog(pr,msg));print(msg.value);ck(code)
ck(nv.nvrtcGetPTXSize(pr,c.byref(s)));ptx=c.create_string_buffer(s.value)
ck(nv.nvrtcGetPTX(pr,ptx));mod=P();ck(cu.cuModuleLoadData(c.byref(mod),ptx))
from math import isqrt
def upload(a):
    n=a.itemsize*len(a);ptr=alloc(n)
    ck(cu.cuMemcpyHtoD_v2(ptr,P(a.buffer_info()[0]),S(n)))
    return ptr
L=320000
M=L**3-1
sf=array('B',[1])*(L+1)
div=[[] for i in range(L)]
for p in range(3,L,2):
    if div[p]:continue
    for n in range(p,L,2*p):div[n].append(p)
    for n in range(p*p,L+1,p*p):sf[n]=0
def cube(x):
    a=int(x**(1/3))
    while (a+1)**3<=x:a+=1
    while a**3>x:a-=1
    return a
rows=[]
for b in range(1,L,2):
    if b**5>M:break
    if not sf[b]:continue
    for a in range(1,isqrt(isqrt(M//b**5))+1,2):
        if not sf[a] or gcd(a,b)!=1:continue
        f=a**4*b**5
        for z in range(3 if a*b==1 else 1,cube(M//f)+1,2):
            N=z**3*f;y=z*a*b
            rows.append((32*int(a*b!=1)+y//10000,y,N,cube(N-1)+1))
rows.sort()
n=len(rows);assert n==419367
data=array('Q');fac=array('Q')
for group,y,N,B in rows:
    lo=4*n+len(fac);fac.extend(div[y]);hi=4*n+len(fac)
    data.extend((N,y,B,lo+(hi<<32)))
data.extend(fac)
ptr=upload(data);dsf=upload(sf);out=alloc(n*8);zero(out,n*2)
log('rows uploaded',n)
for i in range(0,n,1024):
    run('counts',min(1024,n-i),1,ptr,dsf,out,I(i));sync()
    if i%65536==0:log('offset',i)
vals=get(out,2*n,'I')
res=[[0]*3 for i in range(64)]
for i,(group,y,N,B) in enumerate(rows):
    q=res[group];q[0]+=1;q[1]+=vals[2*i];q[2]+=vals[2*i+1]
for i,row in enumerate(res):print('block',i,*row)
for h in range(2):
    sums=[sum(col) for col in zip(*res[32*h:32*h+32])]
    print('total',h,*sums)
    assert sums==[[159999,2892969387,2541857583],[259368,4603400815,3584576190]][h]
log('PASS')
