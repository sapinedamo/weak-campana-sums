"""Powerful outputs in prescribed full-integer rectangles. CUDA 12 on Windows.
Adapted from new18/gpu/sweep.py. Optional --reference-primes changes the
prime provider. Both modes require a GPU for the complete traversal."""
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
u=1<<23
s=np.ones(u,dtype=bool)
for p in [2]+plist:s[::p]=False
f=np.nonzero(s)[0].astype(np.int64)
hi=1<<113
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

struct Row{U l,h,mask;};
extern "C" __global__ void boxes(const Row *A,const Row *B,const uint4 *rect,I offset,
 I kind, I *stat, U *out,const I*e2,const I*f2,const I*e3,const I*f3){
 uint4 r=rect[offset+blockIdx.x];
 I a=r.x+threadIdx.x;
 if(a>=r.y)return;
 Row x=A[a]; I accepted=0;
 for(I b=r.z;b<r.w;b++){
   Row y=B[b];
   if(x.mask & y.mask)continue;
   bool more=x.h>y.h||(x.h==y.h&&x.l>y.l);
   if(x.l==y.l&&x.h==y.h)continue;
   if((kind==1&&!more)||(kind>=2&&more))continue;
   X z;
   if(kind!=2){
     z.l=x.l+y.l; z.h=x.h+y.h+I(z.l<x.l);
     if((z.l&3)!=2){
       ++accepted;
       if(maybe(z,e2,f2,e3,f3)){
         I k=atomicAdd(stat+2,1);
         if(k<500000)out[k]=(U(b)<<32)+a;
       }
     }
   }
   if(kind!=3){
     z.l=more?x.l-y.l:y.l-x.l;
     z.h=more?x.h-y.h-I(x.l<y.l):y.h-x.h-I(y.l<x.l);
     if((z.l&3)!=2){
       ++accepted;
       if(maybe(z,e2,f2,e3,f3)){
         I k=atomicAdd(stat+2,1);
         if(k<500000)out[k]=(U(b)<<32)+a+(1ull<<63);
       }
     }
   }
 }
 atomicAdd(stat,r.w-r.z);atomicAdd(stat+1,accepted);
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

import sys
from bisect import bisect_left,bisect_right
def primes(u):
    q=np.ones(u+1,dtype=bool);q[:2]=False
    for i in range(2,isqrt(u)+1):
        if q[i]:q[i*i::i]=False
    return list(map(int,np.flatnonzero(q)))
if '--reference-primes' in sys.argv:
    pp=primes(u)
    log('reference primes',len(pp))
else:
    sys.path.insert(0,str(Path.home()/'PrimeLabCUDA2'))
    import primelab
    pp,record=primelab.primes(1,u)
    assert record['backend']=='cuda' and not record['fallback']
    assert list(pp)==primes(u)
    pp=list(map(int,pp))
    log('primes',len(pp),{k:record.get(k) for k in ['backend','version','fallback','method','engine','batches','profile','lo','hi']})
assert len(pp)==564163
mask=[1<<j if j<64 else 0 for j,p in enumerate(pp)]
out=alloc(8*500000);stat=alloc(12)
def full(k,h,dy,side,lo=0):
    """Yield value, mask and retained factor."""
    assert h<=23*k
    high=1<<h;low=1<<lo
    pows=[p**k for p in pp if p**k<high]
    def rec(x,bit,star,j):
        if x>=low:yield x,bit,star
        for i in range(j,len(pows)):
            y=x*pows[i]
            if y>=high:break
            p=pp[i];e=k
            while y<high:
                keep=(p>=5 and e>=6 or p==5 and side=='r' and e==5) if k==5 else (p==3 or p>=7 and e>=7)
                yield from rec(y,bit|mask[i],star*(y//x) if keep else star,i+1)
                e+=1;y*=p
    for j in dy:
        if j<h:yield from rec(1<<j,int(j>0),1,1)
def pack(values):
    r=array('Q');add=r.extend
    for x,b in values:
        assert 0<x<1<<112
        add((x&((1<<64)-1),x>>64,b))
    return r
def decode(data,i):return data[3*i]+(data[3*i+1]<<64)
def visit(label,A,C,rects,kind,ref=None):
    # kind 0 = both unordered, 1 = both A>C, 2 = reverse difference, 3 = reverse sum.
    assert len(A)//3<2**31 and len(C)//3<2**31
    pairs=sum((f-e)*(h-g) for e,f,g,h in rects)
    sha=hashlib.sha256()
    for v in [A,C]:sha.update(memoryview(v))
    blocks=array('I')
    for e,f,g,h in rects:
        assert 0<=e<f<=len(A)//3 and 0<=g<h<=len(C)//3
        for j in range(g,h,1024):
            for i in range(e,f,256):
                blocks.extend((i,min(i+256,f),j,min(j+1024,h)))
    sha.update(memoryview(blocks))
    log('domain',label,len(A)//3,len(C)//3,len(rects),pairs,sha.hexdigest())
    da,dc,dr=map(send,[A,C,blocks])
    got=[];total=processed=0;nb=len(blocks)//4
    for j in range(0,nb,512):
        zero(stat,3)
        run('boxes',min(512,nb-j),1,da,dc,dr,I(j),I(kind),stat,out,e2,f2,e3,f3)
        sync();seen,tested,n=get(stat,3,'I')
        assert n<500000
        total+=seen;processed+=tested
        if n:got.extend(get(out,n,'Q'))
        if j%32768==0:log('progress',label,total,processed,len(got))
    assert total==pairs
    for obj in [da,dc,dr]:ck(cu.cuMemFree_v2(obj))
    got.sort();assert len(set(got))==len(got)
    found=[];fail=[]
    for v in got:
        a=decode(A,v&0xffffffff);b=decode(C,(v>>32)&0x7fffffff)
        z=abs(a-b) if v>>63 else a+b
        assert 0<z<1<<113
        if powerful(z):
            found.append((a,b,z))
            if gcd(a,b)==1:fail.append((a,b,z))
    log('complete',label,total,processed,len(got),len(found),len(fail),hashlib.sha256(repr(sorted(found)).encode()).hexdigest())
    if ref is not None:assert sorted(found)==sorted(ref)
    else:
        if fail:print('witness',fail[:5],flush=True)
        assert not fail
def small():
    def trial(n):
        d=2
        while d*d<=n:
            e=0
            while n%d==0:e+=1;n//=d
            if e==1:return False
            d+=1
        return n==1
    X=list(range(1,201));Y=list(range(1,128))
    data=lambda z:pack((x,0) for x in z)
    for kind in range(4):
        oracle=[(a,b,z) for a in X for b in Y if a!=b and (kind==0 or (kind==1)==(a>b)) for z in ([a+b,abs(a-b)] if kind<2 else [b-a] if kind==2 else [a+b]) if trial(z)]
        visit('ctrl'+str(kind),data(X),data(Y),[(0,len(X),0,len(Y))],kind,oracle)
    for z in [1<<64,1<<108,3**44,7**33,1000003**5,((1<<50)+13)**2]:
        visit('ctrlbig',data([1]),data([z+1]),[(0,1,0,1)],2,[(1,z+1,z)])
def lower():
    def allrows(k):return pack((x,b) for x,b,_ in full(k,77,[0]+list(range(k,77)),'f'))
    A=allrows(5);C=allrows(6)
    visit('lower77',A,C,[(0,len(A)//3,0,len(C)//3)],0)
if __name__=='__main__':
    small()
    if 'lower' in sys.argv:lower()
    if 'upper' in sys.argv:
        import domains
        domains.upper(full,pack,visit,sys.argv)
    log('FINISHED')
