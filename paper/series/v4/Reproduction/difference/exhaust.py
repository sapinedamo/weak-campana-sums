"""GPU search for odd fourth-full inputs and projected sixth-full inputs. Windows x64, Python 3 and CUDA 12."""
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
hi=1<<106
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
extern "C" __global__ void expand(const U* qs,const I* xs,I n,U* lo,U* hi) {
 I i=blockIdx.x*blockDim.x+threadIdx.x;
 if(i>=n)return;
 U x=xs[i],b=x*x,q=qs[i];
 U l=b*b,h=__umul64hi(b,b);
 lo[i]=l*q;hi[i]=h*q+__umul64hi(l,q);
}
extern "C" __global__ void screen(const U* lo,const U* hi,const I* mat,I n,I base,I valid,I* cnt,I* list){
 I i=blockIdx.x*blockDim.x+threadIdx.x;
 if(i>=n)return;
 X x={lo[i+base],hi[i+base]};
 I bits=valid;
@@FILTER@@
 if(bits==0)return;
 I place=atomicAdd(cnt,__popc(bits));
 while(bits){
   I j=__ffs(bits)-1;
   list[place++]=(i<<5)|j;
   bits&=bits-1;
 }
}
extern "C" __global__ void decide(const U* ys,const U* lo,const U* hi,const I* ts,I base,I* list,I total,I*stat,U*out,
 const I*e2,const I*f2,const I*e3,const I*f3){
 I t=blockIdx.x*blockDim.x+threadIdx.x;
 if(t>=total)return;
 I id=list[t],j=id&31,i=base+(id>>5);
 X A={lo[i],hi[i]},C={ys[j],ys[j+32]};
 U T=ts[i];
 U l=A.l*10000,h=A.h*10000+__umul64hi(A.l,10000ULL);
 U m=C.l*T,n=C.h*T+__umul64hi(C.l,T);
 if(h>n || (h==n && l>=m))return;
 X d={C.l-A.l,C.h-A.h-(C.l<A.l)};
 if((d.l&3)!=0||d.h>=(1ull<<42)||(!d.h&&!d.l)){atomicAdd(stat,1);return;}
 if(!maybe(d,e2,f2,e3,f3))return;
 I k=atomicAdd(stat+1,1);
 if(k<2000000)out[k]=((U)j<<32)+i;
}

"""
small=[p for p in plist if p<=47]
off=0;ex=[]
for p in small:
    m=p*p
    ex.append('bits &= mat[%d+((U)(I)x.l+(x.l>>32)*%d+(U)(I)x.h*%d+(x.h>>32)*%d)%%%d];'%(off,pow(2,32,m),pow(2,64,m),pow(2,96,m),m))
    off+=m
source=src.replace('@@FILTER@@','\n'.join(ex))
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
import json,sys
sys.path.insert(0,str(Path.home()/'PrimeLabCUDA2'))
import primelab
N=2500000
pp,rec=primelab.primes(1,N)
assert rec['backend']=='cuda' and rec['version']=='2.0.0' and not rec['fallback']
assert pp==primes(N)
log('prime control',len(pp),json.dumps(rec,sort_keys=True))
def release(*args):
    for x in args:ck(cu.cuMemFree_v2(x))
def gg(x):return (x+255)//256
def digest(a):return hashlib.sha256(memoryview(a)).hexdigest()
def copy(q,n):
    a=np.empty(n,np.uint64)
    ck(cu.cuMemcpyDtoH_v2(P(a.ctypes.data),q,S(n*8)))
    return a
def lg(i):return (int(i)**1024).bit_length()-1
L=np.array([0]+[lg(i) for i in range(1,10001)],dtype=np.int64)
def limit(H,c):
    weights=36509*H*1024+1036509*(L[1:]-L[10000]-1)-3795100*1024
    return np.minimum(10000,1+np.searchsorted(weights,-1024*c,side='right')).astype(np.uint32)
def gen():
    assert pp[-1]**5>2**106
    data=[]
    for p in pp[1:]:
        p=int(p)
        if p**5>=2**106:break
        lp=lg(p)
        w=[1400000,2521000,2378000] if p==3 else [e*(156560 if e%p==0 else r)*lp//1024 for e,r in zip([5,6,7],[63130,91090,107140])]
        data.append((p,p**5,w))
    rows=[]
    def visit(k,b,m,q,v):
        rows.append((b,m,q,v))
        for h in range(k,len(data)):
            p,P,w=data[h];x=b*P
            if x>=2**106:break
            u=q*p
            for e in range(3):
                if x>=2**106:break
                visit(h+1,x,m*p,u,v+w[e])
                u*=p;x*=p
    visit(0,1,1,1,0)
    rows.sort()
    log('allcores',len(rows))
    return rows
def domain(H,r,s,z):
    left=[(b,m,q,c) for b,m,q,c in cores if (b&3)==r and (b!=1 or not s) and b<z]
    cs=np.fromiter((c for b,m,q,c in left),dtype=np.int64)
    tt=limit(H,cs).tolist()
    ww=limit(H,cs+523000).tolist()
    vals=[]
    for (b,m,q,c),t,w in zip(left,tt,ww):
        if 10000*b>=t*z:continue
        assert q<2**64 and q*m**4==b
        a=(1+isqrt(isqrt((z*t-1)//(10000*b))))//2
        u=a if m%3==0 else (1+isqrt(isqrt((z*w-1)//(10000*b))))//2
        vals.append((m,q,a,u,t,w if m%3 else t))
    del left,cs,tt,ww
    m,q,count,lim,t,w=np.asarray(vals,dtype=np.uint64).T.copy()
    del vals
    j=np.cumsum(count,dtype=np.int64)
    assert j[-1]<2**30
    stop=int(j[-1])
    bounds=np.concatenate(([0],j))
    size=int(np.sum(count)-np.sum((count+1)//3-(lim+1)//3))
    lo=alloc(8*size); hi=alloc(8*size); ts=alloc(4*size)
    wrote=0
    for st in range(0,stop,4000000):
        a=np.arange(st,min(stop,st+4000000),dtype=np.int64)
        ids=np.searchsorted(j,a,side='right')
        loc=a-bounds[ids]
        good=(loc<lim[ids]) | (loc%3!=1)
        ids=ids[good]; loc=loc[good]
        qq=q[ids]
        xx=(2*loc.astype(np.uint64)+1)*m[ids]
        assert np.all(xx<1<<27)
        u=np.where(loc%3==1,w[ids],t[ids]).astype(np.uint32)
        N=len(u);assert wrote+N<=size
        if N:
            p1=send(qq);p2=send(xx.astype(np.uint32))
            run('expand',gg(N),1,p1,p2,I(N),U(lo.value+8*wrote),U(hi.value+8*wrote));sync()
            ck(cu.cuMemcpyHtoD_v2(U(ts.value+4*wrote),P(u.ctypes.data),S(4*N)))
            release(p1,p2);wrote+=N
    assert wrote==size
    return lo,hi,ts,size
def make(ys):
    valid=(1<<len(ys))-1
    data=[]
    for p in small:
        pm=[0]*p;sq=[0]*(p*p)
        for j,y in enumerate(ys):
            pm[y%p]|=1<<j;sq[y%(p*p)]|=1<<j
        data.extend(valid^(pm[a%p] if a%p==0 else pm[a%p]^sq[a]) for a in range(p*p))
    return send(array('I',data))
def split(ys):
    return np.array([[i&((1<<64)-1) for i in ys],[i>>64 for i in ys]],np.uint64)
def number(l,h,i):return int(l[i])+(int(h[i])<<64)
MAX=1<<23
queue=alloc(MAX*32*4)
def scan(key,ys,lo,hi,ts,n):
    st=time.monotonic()
    a=copy(lo,n);b=copy(hi,n)
    ha=hashlib.sha256(memoryview(a));ha.update(memoryview(b))
    tv=np.empty(n,np.uint32)
    ck(cu.cuMemcpyDtoH_v2(P(tv.ctypes.data),ts,S(n*4)))
    row=(*key,len(ys),n,n*len(ys),ha.hexdigest(),digest(split(ys)),digest(tv))
    log('domain',*row)
    if key[0]:assert list(map(str,row))==expect[key],(key,expect[key])
    hits=[];live=0
    for j in range(0,len(ys),32):
        sub=ys[j:j+32]
        yy=send(split(sub+[0]*(32-len(sub))).ravel())
        mat=make(sub)
        for k in range(0,n,MAX):
            z=min(n-k,MAX)
            zero(stat,2)
            run('screen',gg(z),1,lo,hi,mat,I(z),I(k),I((1<<len(sub))-1),stat,queue)
            sync();cnt=int(get(stat,1,'I')[0]);live+=cnt
            assert cnt<=z*len(sub)
            if not cnt:continue
            zero(stat,2)
            run('decide',gg(cnt),1,yy,lo,hi,ts,I(k),queue,I(cnt),stat,out,e2,f2,e3,f3)
            sync();er,cn=get(stat,2,'I');assert er==0 and cn<2000000
            hits.extend((int(v&0xffffffff),j+(v>>32)) for v in get(out,cn,'Q'))
        release(yy,mat)
        if j%640==0:log('progress',*key,j,len(hits),live)
    release(lo,hi,ts)
    hits.sort()
    assert len(hits)==len(set(hits))
    good=[];prim=[]
    for i,j in hits:
        x=number(a,b,i);y=ys[j]
        assert 0<x<y<1<<106 and 10000*x<int(tv[i])*y and (y-x)%4==0
        if powerful(y-x):
            g=gcd(x,y);good.append((x,y,g))
            if g==1:prim.append((x,y))
    if key[0]:
        for x,y in prim:print('record',*key,x,y,flush=True)
        assert not prim
    else:
        def trial(n):
            p=2
            while p*p<=n:
                e=0
                while n%p==0:n//=p;e+=1
                if e==1:return False
                p+=1
            return n==1
        truth=[(number(a,b,i),y) for i in range(n) for y in ys if 10000*number(a,b,i)<int(tv[i])*y and gcd(number(a,b,i),y)==1 and trial(y-number(a,b,i))]
        assert truth==prim and prim
    log("COMPLETE",*key,len(ys)*n,live,len(hits),len(good),len(prim),digest(repr(hits).encode()),digest(repr(good).encode()),round(time.monotonic()-st,3))
for r in [1,3]:
    xs=list(range(r,1400,4))
    ys=list(range(1000+r,1700,4))
    xm=split(xs)
    scan((0,r,0),ys,send(xm[0]),send(xm[1]),send(np.array([10000-i%7*400 for i in range(len(xs))],np.uint32)),len(xs))
expect={}
for line in Path("domains4.log").read_text().splitlines():
    row=line.split();expect[tuple(map(int,row[:3]))]=row[:6]+row[8:]
assert len(expect)==27
ll=sorted(set(map(int,Path('list.txt').read_text().split()))-set(map(int,Path('forced.txt').read_text().split())))
ll=[x for x in ll if (1<<97)<=x<1<<106];assert len(ll)==66836
cores=gen()
for H in map(int,sys.argv[1:]):
    assert 97<=H<=105
    for r,s in [(1,0),(3,0),(1,1)]:
        ys=[x for x in ll if x.bit_length()==H+1 and x%4==r and (isqrt(x)**2==x)==s]
        scan((H,r,s),ys,*domain(H,r,s,ys[-1]))
log('FINISHED')
