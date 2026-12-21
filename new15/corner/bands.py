"""GPU search for fourth and seventh powers in the upper bands. Windows x64, Python 3 and CUDA 12."""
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
__device__ bool maybe(X x,const I* e2,const I* f2,const I* e3,const I* f3){
 if(!(x.l&1)){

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

extern "C" __global__ void corner(const X* y,const U* xs,I n,I*stat,U*out,
 const I*e2,const I*f2,const I*e3,const I*f3){
    I j=blockIdx.y,i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=n)return;
    U x=xs[i], b=(x>>1)*(x+1);
    U bb=b*b,l=bb+b,h=__umul64hi(b,b)+(l<bb);
    X z=y[j],d={l+z.l,h+z.h+(l+z.l<l)};
    if(!(d.h|d.l)){atomicAdd(stat,1);return;}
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
log('prime control',len(pp),json.dumps(rec,sort_keys=True))

def examine(idx,ys,xs,sgn):
    n=len(xs)
    assert 0<n<2**31 and len(ys)<65536 and ((max(xs)**2-1)//2)<1<<64
    H=hashlib.sha256()
    if idx:
        H.update(memoryview(array('I',ys)))
        H.update(memoryview(xs))
    log('domain',idx,len(ys),n,len(ys)*n,H.hexdigest())
    offsets=array('Q')
    for y in ys:
        C=y**7 if idx else y
        assert (1+sgn*C)%4==0
        z=((1+sgn*C)//4)%(1<<128)
        offsets.extend([z%(1<<64),z>>64])
        assert 0<(xs[0]**4+sgn*C)//4<=(xs[-1]**4+sgn*C)//4<1<<128
    Y=send(offsets);V=send(xs)
    step=max(1,(1<<29)//n)
    hit=[]
    for j in range(0,len(ys),step):
        r=min(j+step,len(ys))
        assert (r-j)*n<2**32-2000000
        zero(stat,2)
        run('corner',(n+255)//256,r-j,shift(Y,j*4),V,I(n),stat,out,e2,f2,e3,f3)
        sync();er,cn=get(stat,2,'I')
        assert er==0 and cn<2000000
        hit.extend((v&0xffffffff,j+(v>>32))for v in get(out,cn,'Q'))
        if False:log('progress',idx,r,len(ys),len(hit))
    for obj in (Y,V):ck(cu.cuMemFree_v2(obj))
    hit.sort()
    assert len(set(hit))==len(hit)
    good=[]
    for i,j in hit:
        x,y=xs[i],ys[j]
        val=x**4+sgn*(y**7 if idx else y)
        if powerful(val):good.append((i,j))
    if not idx:
        pred=[(i,j) for i,x in enumerate(xs) for j,y in enumerate(ys) if powerful(x**4+sgn*y)]
        assert pred==good and all((i,i) in pred for i in range(len(xs)))
    else:
        for i,j in good:print('record',idx,xs[i],ys[j],gcd(xs[i],ys[j]),flush=True)
        assert all(gcd(xs[i],ys[j])>1 for i,j in good)
    log('COMPLETE',idx,len(ys)*n,len(hit),len(good),hashlib.sha256(repr(hit).encode()).hexdigest())
def root(k,p):
    l=0;h=1<<((k+1000*p-1)//(1000*p))
    target=1<<k
    while l+1<h:
        z=(l+h)//2
        if z**(1000*p)<target:l=z
        else:h=z
    return h
def domain(l,h,p,ex):
    a=root(l,p);b=root(h,p)
    v=np.ones(b-a,dtype=bool)
    assert b<150000**2
    for q in pp:
        d=q if ex%q==0 else q*q
        if d>=b:break
        v[-a%d::d]=False
    return np.flatnonzero(v).astype(np.uint64)+a
for sgn in (-1,1):
    xs=array('Q',range(5300000001,5300000065,2))
    examine(0,[2*x*x+sgn for x in xs],xs,sgn)

cuts='''0 129000 129125 119485 119721 623568 616350 608108 31482 647662 119243
1 129000 129125 119472 119722 624425 616294 608043 33622 647622 119244
2 120750 121000 108053 108668 832094 808210 791805 42792 838534 108206
0 128875 129000 119325 119621 625864 614685 606470 39454 646010 119143
1 128875 129000 119312 119622 626708 614628 606404 41631 645969 119144
2 120500 120750 107662 108467 841335 805015 788594 55475 835351 108004
0 128750 128875 119164 119522 628178 613019 604766 47584 644357 119043
1 128750 128875 119152 119522 629009 612961 604766 49656 644315 119044
2 120250 120500 107266 108266 850878 801818 785383 68198 832166 107803
0 128625 128750 119004 119422 630510 611353 603127 55596 642703 118944
1 128625 128750 118991 119423 631328 611294 603062 57841 642661 118944
2 120000 120250 106866 108065 860743 798619 782172 80962 828980 107601
0 128500 128625 118843 119323 632860 609686 601423 63766 641049 118844
1 128500 128625 118831 119323 633665 609626 601423 65908 641006 118845
2 119750 120000 106460 107863 870954 795419 779026 93690 825793 107400
0 128375 128500 118682 119223 635228 608018 599785 71813 639394 118744
1 128375 128500 118670 119224 636020 607957 599719 74134 639350 118745
2 119500 119750 106048 107662 881536 792218 775815 106536 822604 107199
0 128250 128375 118520 119123 637614 606349 598147 79880 637738 118644
1 128250 128375 118508 119124 638393 606287 598081 82237 637693 118645
2 119250 119500 105631 107461 892517 789016 772603 119425 819415 106997
0 128125 128250 118359 119024 640019 604680 596443 88108 636082 118545
1 128125 128250 118347 119025 640786 604617 596377 90504 636036 118545
2 119000 119250 105207 107260 903928 785812 769392 132356 816224 106796
0 128000 128125 118197 118924 642443 603010 594804 96215 634425 118445
1 128000 128125 118185 118925 643198 602946 594739 98647 634379 118446
'''
def scan(b,row):
    k,l,h,lo,hi,i,j,j0,u,j3,c3=map(int,row.split())
    sgn=1 if k else -1
    y3=root(c3,7)
    yy=[int(y) for y in domain(lo,hi,7,14) if (1+sgn*int(y))%4==0 and (int(y)%3!=0 or int(y)<y3)]
    xx=domain(l,h,4,6)
    v=((xx%9)**4)%9
    assert len(yy)>0 and set(map(int,np.unique(v)))=={1,4,7}
    total=0
    for j,r in enumerate([0,1,4,7]):
        ys=[y for y in yy if ((-sgn*y)%9 if (-sgn*y)%3==1 else 0)==r]
        if not ys:continue
        xs=array('Q',(xx if not r else xx[v==r]).tobytes())
        examine(b*10+j,ys,xs,sgn)
        total+=len(ys)*len(xs)
    log('BAND',b,k,l,h,len(yy),len(xx),len(yy)*len(xx),total)
for b,row in enumerate(cuts.splitlines(),1):
    if len(sys.argv)==1 or str(b) in sys.argv[1:]:scan(b,row)
log('FINISHED')
