"""GPU search for the weighted differences, sixth powers in descending bands. Windows x64, Python 3 and CUDA 12."""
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
u=1<<22
s=np.ones(u,dtype=bool)
for p in [2]+plist:s[::p]=False
f=np.nonzero(s)[0].astype(np.int64)
hi=1<<110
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
extern "C" __global__ void twist(const I* ys,const U* qs,const I* xs,I n,I*stat,U*out,
 const I*e2,const I*f2,const I*e3,const I*f3){
    I j=blockIdx.y,i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=n)return;
    I y=ys[j]; U a=(U)y*y*y;
    I x=xs[i]; U q=qs[i];
    U b=(U)x*x;
    X A={a*a,__umul64hi(a,a)},B={b*b,__umul64hi(b,b)};
    B.h=B.h*q+__umul64hi(B.l,(U)q); B.l*=q;
    X d={A.l-B.l,A.h-B.h-(A.l<B.l)};
    if((d.l&3)!=0||d.h>=(1ull<<48)){atomicAdd(stat,1);return;}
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
"""Integer enlargement of the root domain. Floors use bit lengths only."""
from math import gcd,isqrt
from bisect import bisect_right
def primes(n):
    s=bytearray([1])*(n+1)
    for i in range(2,isqrt(n)+1):
        if s[i]:s[i*i::i]=bytes(len(s[i*i::i]))
    return [p for p in range(2,n+1) if s[p]]
def lg(x):
    # binary interval, down- and upward rounded at each squaring
    n=x.bit_length()-1
    a=b=x<<(50-n)
    for j in range(10):
        a*=a;b*=b
        if a<2**101<=b:return (x**1024).bit_length()-1
        e=int(a>=2**101)
        n=2*n+e
        a=a>>(50+e);b=(b+2**(50+e)-1)>>(50+e)
    return n
def tab(pp,H,Pmin,Tmin):
    n=min(2100000,1<<((Pmin+315649)//315650))
    assert n<=pp[-1]+10000 and len(pp)>=10
    # Pmin is a strict upper bound on P, scaled by 10^6.
    entries=[]
    for p in pp[1:]:
        if p>n:break
        L=lg(p)
        if p==3:a=[1400000,2521000,2378000]
        else:a=[e*(156560 if e%p==0 else r)*L//1024 for e,r in zip([5,6,7],[63130,91090,107140])]
        if min(a)<Pmin:entries.append((min(a),p,[(p**(i+1),t)for i,t in enumerate(a) if t<Pmin]))
    entries.sort()
    assert [p for _,p,_ in entries if p>=23]==sorted(p for _,p,_ in entries if p>=23) and all(p>=23 for _,p,_ in entries[next(i for i,x in enumerate(entries) if x[1]>=23):])
    # H in eighths, T in 10^-4, right endpoints are outside.
    C=lg(10000)
    neg=[36509*H*128+1036509*(lg(t)-C-1)-3795100*1024 for t in range(1,10001)]
    def cap(P):return 1+bisect_right(neg,-P*1024)
    def gen(i,q,m,c):
        if m**4*q*10000>=cap(c)*(1<<111):return
        if q>1 and q%4==1 and q!=m*m:
            T=cap(c)
            assert T<10000 and neg[T-1]>-1024*c
            if T>Tmin:yield (q,m,c,T,cap(c+523000))
        for j in range(i,len(entries)):
            low,p,terms=entries[j]
            if c+low>=Pmin:break
            if p>=23 and m**4*q*p**5*10000>=cap(c+low)*(1<<111):break
            for a,r in terms:
                if c+r<Pmin:yield from gen(j+1,q*a,m*p,c+r)
    return sorted(gen(0,1,1,0))
def bases(H,K):
    lo,hi=208001,289560
    assert (lo-1)**6<2**106 and 2**108861<hi**6000
    free=bytearray([1])*hi
    for i in range(2,isqrt(hi)+1):free[::i*i]=bytes(len(free[::i*i]))
    return [y for y in range(lo,hi) if y%6 in (1,5) and free[y] and 2**H<=y**48<2**K]
def ranges(Y,rows,minT):
    s,t=Y[0]**6,Y[-1]**6
    for q,m,c,T,U in rows:
        lo=isqrt(isqrt(minT*s//(10000*q)))
        hi=isqrt(isqrt(min(T,2500)*t//(10000*q)))
        lim=isqrt(isqrt(min(U,2500)*t//(10000*q)))
        assert q<2**64 and q*hi**4<s and hi<2**28 and m<2**28
        for r in range(1,18,2):
            x=m*r
            if q%3==1 and x%3 and q*pow(x,4,9)%9!=1:continue
            cap=lim if q%3 and x%3==0 else hi
            b=lo+(x-lo)%(18*m)
            if b<=cap:yield q,b,18*m,(cap-b)//(18*m)+1
import json,sys
sys.path.insert(0,str(Path.home()/'PrimeLabCUDA2'))
import primelab
N=2100000
pp,rec=primelab.primes(1,N)
assert rec['backend']=='cuda' and rec['version']=='2.0.0' and not rec['fallback']
assert pp==primes(N)
log('prime control',len(pp),json.dumps(rec,sort_keys=True))
def examine(H,ys,qv,xv):
    nx=len(qv)
    assert 0<nx==len(xv)<2**31 and max(ys)<2**20 and len(ys)<65536
    digest=hashlib.sha256()
    for a in (ys,qv,xv):digest.update(memoryview(a))
    log('domain',H,len(ys),nx,len(ys)*nx,digest.hexdigest())

    if H:assert digest.hexdigest()=={864: '858d4107eee77ed9de0b5c77b5c60c971a1a2c6eacfcd79ace4a8f9bc221b99c', 856: '2930d33cab3f684ccf5c3710f17fda028a9aaa3c17a2ee08453196fbe7ee6ffe', 848: '3e821d5efdaea107cb252c055028ce71561587ba4f8ad7ce20af2f2e5b114a5a'}[H]
    Y=send(ys);Q=send(qv);V=send(xv)
    step=max(1,(1<<28)//nx)
    assert nx*step<2**32-2000000
    hit=[]
    for t in range(0,len(ys),step):
        r=len(ys)-t;j=max(0,r-step)
        zero(stat,2)
        run('twist',(nx+255)//256,r-j,shift(Y,j),Q,V,I(nx),stat,out,e2,f2,e3,f3)
        sync();er,cn=get(stat,2,'I')
        assert er==0 and cn<2000000
        hit.extend((int(v&0xffffffff),j+(v>>32)) for v in get(out,cn,'Q'))
        if t%(step*160)==0:log("progress",H,j,ys[j],len(hit))
    for obj in (Y,Q,V):ck(cu.cuMemFree_v2(obj))
    hit.sort()
    assert len(set(hit))==len(hit)
    good=[]
    for i,j in hit:
        q,x,y=int(qv[i]),int(xv[i]),ys[j]
        n=y**6-q*x**4
        assert n>0 and n%4==0 and n<2**112
        if powerful(n):good.append((q,x,y,gcd(x,y)))
    if H==0:
        def trial(n):
            d=2
            while d*d<=n:
                e=0
                while n%d==0:e+=1;n//=d
                if e==1:return False
                d+=1
            return n==1
        oracle=[(q,x,y,gcd(x,y)) for q,x in zip(qv,xv)for y in ys if trial(y**6-q*x**4)]
        assert good==oracle and any(g==1 for q,x,y,g in good)
    else:
        for row in good:print('record',H,*row,flush=True)
        assert not any(g==1 for q,x,y,g in good)
    log('COMPLETE',H,len(ys)*nx,len(hit),len(good),sum(g==1 for q,x,y,g in good),hashlib.sha256(repr(hit).encode()).hexdigest())
def scan(H,K,P,T):
    yy=array('I',bases(H,K))
    rows=allrows
    seg=list(ranges(yy,rows,T))
    size=sum(n for q,b,s,n in seg)
    log("shapes",H,len(rows),len(seg),max(q for q,*_ in rows))
    del rows
    qv=np.empty(size,dtype=np.uint64)
    xv=np.empty(size,dtype=np.uint32)
    i=0
    for q,b,s,n in seg:
        qv[i:i+n]=q
        if n==1:xv[i]=b
        else:xv[i:i+n]=np.arange(b,b+s*n,s,dtype=np.uint32)
        i+=n
    assert i==size and int(xv.max())<2**28
    del seg
    examine(H,yy,qv,xv)
aa=[(q,x) for q in (1,5,9,13,17,21,25,29,33,37) for x in range(1,24,2) if q*x**4<17**6]
aa.append((17**6-4,1))
examine(0,array('I',range(17,27,2)),array('Q',(q for q,x in aa)),array('I',(x for q,x in aa)))
windows=[(h,k,40000000,0) for h,k in [(864,871),(856,864),(848,856)]]
allrows=list(tab(pp,848,40000000,0))
for window in windows:
    scan(*window)
log('FINISHED')

