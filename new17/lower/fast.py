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
template<bool Full> __device__ bool maybe(X x,const I* e2,const I* f2,const I* e3,const I* f3){
 if(!(x.l&1)){

    if(!x.l){x.l=x.h;x.h=0;}
    I k=__ffsll(x.l)-1;
    if(k){x.l=(x.l>>k)|(x.h<<(64-k));x.h>>=k;}
 }
"""
for p in plist:
    z=1<<128;a=pow(p,-1,z);b=(z-1)//p
    src+=('if(Full)' if p>5 else '')+'if(!strip(x,%dULL,%dULL,%dULL,%dULL))return false;\n'%(a%(1<<64),a>>64,b%(1<<64),b>>64)
src+=r"""
 I h=key2(x);
 for(I i=e2[h];i<e2[h+1];i++)if(factor(x,f2[i]))return true;
 h=key3(x);
 for(I i=e3[h];i<e3[h+1];i++)if(factor(x,f3[i]))return true;
 return false;
}


struct Row{U cl,ch,wl,wh; I lo,hi;};
static_assert(sizeof(Row)==40,"record width");

struct Masks {I ok,sq;};
extern "C" __global__ void prepare(const I *ys, const I *pr, const I *offset, Masks *table){
    I j=blockIdx.y%28, y=blockIdx.y/28, p=pr[j], pp=p*p;
    I k=blockIdx.x*256+threadIdx.x;
    if(k>=pp)return;
    I c=ys[y*28+j],cd=c%p;
    I live=0,sq=0;
    I t=k;
    for(I a=0;a<32;++a){
        I u=(t*t)%pp, v=(u*u)%pp;
        bool hit=v==c;
        if(t && (cd || t%p) && (hit || v%p!=cd))live|=1u<<a;
        if(hit)sq|=1u<<a;
        t=(t+450)%pp;
    }
    table[y*138796+offset[j]+k]={live,sq};
}
extern "C" __global__ void filter32(const Row* rows,const I* owner,const I* base,
    const I *yid, const Masks *table,I n,I* stat,I* pos){
    I i=blockIdx.x*256+threadIdx.x;
    if(i>=n*8)return;
    I j=owner[i>>3];
    Row r=rows[j];
    I x=r.lo+450u*((i>>3)-base[j])*256u+450u*(i&7)*32u;
    if(x>=r.hi)return;
    const Masks *t=table+yid[j]*138796;
    I ok=~0u, sq=0u;
"""
large=plist[2:]
assert len(large)==28 and sum(p*p for p in large)==138796
off=[sum(p*p for p in large[:i]) for i in range(28)]
for p,k in zip(large,off):
    src+='{Masks m=t[%d+x%%%d]; ok&=m.ok; sq|=m.sq;}\n'%(k,p*p)
src+=r"""
    I count=(r.hi-x+449)/450;
    if(count<32)ok&=(1u<<count)-1;
    I a=ok&~sq,b=ok&sq;
    if(a){
      I l=atomicAdd(stat+2,__popc(a));
      while(a){pos[l++]=i*32+__ffs(a)-1; a&=a-1;}
    }
    if(b){
      I l=atomicAdd(stat+3,__popc(b));
      while(b){pos[256*n-1-l++]=i*32+__ffs(b)-1; b&=b-1;}
    }
}
extern "C" __global__ void sweep(const Row* rows,const I* owner,const I* base,I n,
  I*stat,U*out,const I*e2,const I*f2,const I*e3,const I*f3,const I *pos){
    I i=blockIdx.x*256+threadIdx.x;
    I a=stat[2];
    if(i>=a+stat[3])return;
    I slot=pos[i<a?i:256*n-1-(i-a)];
    I j=owner[slot>>8]; Row r=rows[j];
    I x=r.lo+450u*(slot-base[j]*256);
    U xx=U(x)*x,fl=xx*xx,fh=__umul64hi(xx,xx);
    X d={fl-r.cl,fh-r.ch-(fl<r.cl)};
    if(x>=r.hi||!(d.l|d.h)||(d.l&3)){atomicAdd(stat,1);return;}
    bool hit=(i<a)?maybe<false>(d,e2,f2,e3,f3):maybe<true>(d,e2,f2,e3,f3);
    if(!hit)return;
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
stat=alloc(16);out=alloc(8*2000000)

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
M=450
primes_dev=send(array('I',large));offsets=send(array('I',off))
def examine(b,sign,rows):
    assert np.all(rows[:,4]==1) and not rows[:,5:8].any()
    ids={}
    ys=[]
    for row in rows:
        C,W,l,h=unpack(row)
        if C not in ids:ids[C]=len(ids)
        ys.append(ids[C])
    whole=np.array(ys,dtype='<u4')
    data=np.array([[C%(p*p) for p in large] for C in ids],dtype='<u4')
    inputs=transfer(data)
    sieve=alloc(138796*8*len(ids))
    run('prepare',64,28*len(ids),inputs,primes_dev,offsets,sieve)
    sync()
    ck(cu.cuMemFree_v2(inputs))
    left=right=0
    assert np.all(rows[:,8]%2==1) and np.all(rows[:,9]>rows[:,8]) and int(rows[:,9].max())+256*M<1<<32
    counts=(rows[:,9]-rows[:,8]+M-1)//M
    prefix=np.cumsum(counts,dtype=np.uint64)
    expected=int(prefix[-1])
    log('domain',b,M,len(rows),expected,hashlib.sha256(rows).hexdigest())
    a=tried=0
    hit=[];good=[];prim=[]
    while a<len(rows):
        e=min(len(rows),a+200000,int(np.searchsorted(prefix,tried+(1<<27),side='right')))
        assert e>a
        blocks=(counts[a:e]+255)//256
        base=(np.cumsum(blocks)-blocks).astype(np.uint32)
        owner=np.repeat(np.arange(e-a,dtype=np.uint32),blocks)
        assert 0<len(owner)<2**28 and len(owner)==int(base[-1]+blocks[-1])
        R=transfer(rows[a:e]);O=transfer(owner);B=transfer(base)
        Y=transfer(whole[a:e].copy())
        Z=alloc(len(owner)*256*4)
        zero(stat,4)
        run('filter32',(len(owner)*8+255)//256,1,R,O,B,Y,sieve,I(len(owner)),stat,Z)
        sync()
        er,n,left1,right1=get(stat,4,'I')
        assert left1+right1<=int(counts[a:e].sum()) and len(owner)*256<1<<32
        left+=left1;right+=right1
        if not b:
            seen=get(Z,len(owner)*256,'I')
            joined=list(seen[:left1])+list(seen[len(seen)-right1:])[::-1]
            mask={}
            for j,row in enumerate(rows):
                C,W,l,h=unpack(row)
                for i,x in enumerate(range(l,h,M)):
                    J=x**4-C
                    if all(x%(p*p) and (x%p or C%p) and (J%p or J%(p*p)==0) for p in large):
                        mask[int(base[j])*256+i]=int(any(J%p==0 for p in large))
            assert len(mask)==len(joined) and mask=={k:int(i>=left1) for i,k in enumerate(joined)}
        if left1+right1:
            run('sweep',(left1+right1+255)//256,1,R,O,B,I(len(owner)),stat,out,e2,f2,e3,f3,Z)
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
        for obj in (R,O,B,Y,Z):ck(cu.cuMemFree_v2(obj))
        tried+=int(counts[a:e].sum())
        a=e
        assert tried==int(prefix[e-1])
    assert expected==tried and len(set(hit))==len(hit)
    ck(cu.cuMemFree_v2(sieve))
    log('sieve',b,left,right)
    if not b:
        assert all((j,0) in [(k,(x-int(rows[k,8]))//M) for k,x in good] for j in range(len(rows)))
    log('COMPLETE',b,M,tried,len(hit),len(good),len(prim),hashlib.sha256(repr(sorted(hit)).encode()).hexdigest())
def controls():
    buf=bytearray()
    for x in (10000001,513333337,3999999901):
        while any(not x%p for p in [*plist,131,137,149]):x+=2
        for q in [1,3,5,*large,131,137*149]:
            for J in (4*q*q,8*q**3,4*q**2*131**3):
                C=x**4-J
                assert C>0
                # Only evaluate x and larger positions in the power kernel.
                buf+=C.to_bytes(16,'little')+(1).to_bytes(16,'little')+struct.pack('<II',x,x+450*72+1)
    examine(0,-1,np.frombuffer(buf,dtype='<u4').reshape(-1,10))
controls()
groups=domain.packets()
assert sorted(groups)==sorted(domain.schedule())
for b in (map(int,sys.argv[1:]) if len(sys.argv)>1 else [t for t in domain.schedule() if t<193]):
    assert 93<=b<=118
    M,raw=domain.pack(b,groups[b])
    assert M==450
    examine(b,-1,raw)
    del raw
log('FINISHED')
