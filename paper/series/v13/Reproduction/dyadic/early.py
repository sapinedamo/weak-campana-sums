"""Two rectangular enumerations at orders 9 and positive even input.
Powerful outputs with full inputs. CUDA 12 on Windows.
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
assert free.value>1000000000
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
hi=1<<98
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


// A,C indices within tiles are 13 and 12 bits. The top bit marks a difference.
__device__ __forceinline__ bool keep(I r,I s,I t) {
  bool ok=true;
  ok&=(r*2863311531U>1431655765U)||(r*954437177U<=477218588U);
  ok&=(r*3435973837U>858993459U)||(r*3264175145U<=171798691U);
  ok&=(r*3067833783U>613566756U)||(r*438261969U<=87652393U);
  ok&=(r*3123612579U>390451572U)||(r*1455319497U<=35495597U);
  ok&=(r*3303820997U>330382099U)||(r*4218725273U<=25414007U);
  ok&=(s*4042322161U>252645135U)||(s*2258944737U<=14861478U);
  ok&=(s*678152731U>226050910U)||(s*35692249U<=11897416U);
  ok&=(s*3921491879U>186737708U)||(s*917450481U<=8119030U);
  ok&=(t*1332920885U>148102320U)||(t*1082679033U<=5106976U);
  ok&=(t*3186588639U>138547332U)||(t*3427929153U<=4469268U);
  ok&=(t*2437684141U>116080197U)||(t*1807086313U<=3137302U);
  return ok;
}
extern "C" __global__ void gate(const uint4 *A,const uint4 *C,I a0,I c0,I an,I cn,I kind,I* q,I* stat){
 I a=(blockIdx.x<<8)+threadIdx.x;
 I b=blockIdx.y;
 bool active= a<an&&b<cn;
 uint4 x=A[a0+(active?a:0)],y=C[c0+(active?b:0)];
 // kind 0: full rectangle. kind 1: symmetric triangle indexed by rank.
 // kind 2: difference only. The box generator gives a disjoint product.
 bool pair=active&&!(x.w&y.w&0x3fffffffU)&&(kind!=1||a0+a>c0+b);
 bool plus=pair&&kind!=2&&(((x.w>>30)+(y.w>>30))&3U)!=2;
 bool minus=pair&&(((x.w>>30)-(y.w>>30))&3U)!=2;
 plus=plus&&keep(x.x+y.x,x.y+y.y,x.z+y.z);
 minus=minus&&keep(x.x+225450225U-y.x,x.y+55190041U-y.y,x.z+1106427169U-y.z);
 I p=__ballot_sync(0xffffffffU,plus);
 I m=__ballot_sync(0xffffffffU,minus);
 I lane=threadIdx.x&31;
 I count=__popc(p)+__popc(m), base=0;
 if(lane==0&&count)base=atomicAdd(stat,count);
 base=__shfl_sync(0xffffffffU,base,0);
 I below=(1U<<lane)-1U;
 I key=(b<<13)|a;
 if(plus)q[base+__popc(p&below)]=key;
 if(minus)q[base+__popc(p)+__popc(m&below)]=key|0x80000000U;
}
extern "C" __global__ void check(const X*A,const X*C,I a0,I c0,I* q,I* stat,U*out,const I* e2,const I* f2,const I* e3,const I* f3){
 I i=(blockIdx.x<<8)+threadIdx.x;
 if(i>=stat[0])return;
 I r=q[i],a=a0+(r&8191),b=c0+((r>>13)&4095);
 X x=A[a],y=C[b],z;
 if(x.h==y.h&&x.l==y.l)return;
 if(r>>31){
   bool more=x.h>y.h||(x.h==y.h&&x.l>y.l);
   z.l=more?x.l-y.l:y.l-x.l;
   z.h=more?x.h-y.h-I(x.l<y.l):y.h-x.h-I(y.l<x.l);
 }else{
   z.l=x.l+y.l;z.h=x.h+y.h+I(z.l<x.l);
 }
 if(maybe(z,e2,f2,e3,f3)){
   I k=atomicAdd(stat+1,1);
   if(k<500000)out[k]=(U(b)<<32)+a+(U(r>>31)<<63);
 }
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

def columns(L):
    rows=np.frombuffer(L,dtype=np.uint64).reshape(-1,3)
    val=np.ascontiguousarray(rows[:,:2])
    tab=np.empty((len(rows),4),np.uint32)
    for j,m in enumerate([(3*5*7*11*13)**2,(17*19*23)**2,(29*31*37)**2]):
        tab[:,j]=(rows[:,0]%m+(rows[:,1]%m)*((1<<64)%m))%m
    tab[:,3]=((rows[:,0]&3)<<30)|(rows[:,2]&0x3fffffff)
    return val,tab
def execute(label,A,C,kind,ref=None):
    na=len(A)//3;nc=len(C)//3
    assert 0<na<2**31 and 0<nc<2**31
    assert max(max(A[1::3]),max(C[1::3]))<1<<33
    if kind==1:assert A is C
    def transferlists(L):
        values,masks=columns(L)
        raw=hashlib.sha256(memoryview(values)).hexdigest()
        return send(values.reshape(-1)),send(masks.reshape(-1)),raw
    da,ta,ha=transferlists(A)
    dc,tc,hc=(da,ta,ha) if A is C else transferlists(C)
    expected=na*(na-1)//2 if kind==1 else na*nc
    log('domain',label,kind,na,nc,expected,ha,hc)
    seen=surv=0
    hits=[];bad=[];replies=0
    digest=hashlib.sha256()
    for c0 in range(0,nc,4096):
        cn=min(nc-c0,4096)
        for a0 in range(c0 if kind==1 else 0,na,8192):
            an=min(na-a0,8192)
            zero(stat,3)
            run('gate',(an+255)//256,cn,ta,tc,I(a0),I(c0),I(an),I(cn),I(kind),queue,stat)
            sync()
            n=get(stat,1,'I')[0]
            assert n<=2*an*cn
            if kind==1 and a0==c0:
                assert an>=cn
                seen+=an*cn-cn*(cn+1)//2
            else:seen+=an*cn
            surv+=n
            if not n:continue
            run('check',(n+255)//256,1,da,dc,I(a0),I(c0),queue,stat,out,e2,f2,e3,f3)
            sync();n0,w=get(stat,2,'I')
            assert n==n0 and w<500000
            if w:
                vals=sorted(get(out,w,'Q'))
                assert len(set(vals))==w
                digest.update(array('Q',vals))
                replies+=w
                for v in vals:
                    i=v&0xffffffff;j=(v>>32)&0x7fffffff
                    assert a0<=i<a0+an and c0<=j<c0+cn and (kind!=1 or i>j)
                    a=decode(A,i);b=decode(C,j)
                    z=abs(a-b) if v>>63 else a+b
                    assert 0<z<1<<98
                    if powerful(z):
                        hits.append((a,b,z))
                        if gcd(a,b)==1:bad.append((a,b,z))
        if c0==0 or c0//4096%16==15:log('progress',label,c0+cn,seen,surv,replies)
    assert seen==expected
    for q in [da,ta]+([] if A is C else [dc,tc]):ck(cu.cuMemFree_v2(q))
    log('complete',label,seen,surv,replies,len(hits),len(bad),digest.hexdigest(),hashlib.sha256(repr(sorted(hits)).encode()).hexdigest())
    if ref is not None:assert sorted(hits)==sorted(ref)
    elif bad:print('witness',bad[:10],flush=True);raise RuntimeError(label)
def control():
    def trial(n):
        d=2
        while d*d<=n:
            e=0
            while n%d==0:e+=1;n//=d
            if e==1:return False
            d+=1
        return n==1
    X=list(range(1,302));Y=list(range(1,161))
    data=lambda z:pack((x,0) for x in z)
    aa=data(X);bb=data(Y)
    for k in (0,1,2):
        ref=[(a,b,z) for a in X for b in (X if k==1 else Y) if a!=b and (k!=1 or a>b) for z in ([abs(a-b)] if k==2 else [a+b,abs(a-b)]) if trial(z)]
        execute('ctrl'+str(k),aa,aa if k==1 else bb,k,ref)
    for z in [1<<64,1<<96,3**57,7**33,100003**5,((1<<48)+13)**2]:
        execute('big',data([1]),data([z+1]),2,[(1,z+1,z)])
queue=alloc(4*(1<<26))
if __name__=='__main__':
    control()
    A=pack((x,b) for x,b,_ in full(4,86,[0],'f',83))
    C=pack((x,b) for x,b,_ in full(6,78,[9],'f'))
    assert (len(A)//3,len(C)//3)==(2654187,10122)
    execute('early-nine',A,C,0)
    del A,C
    # Odd sixth powers. Ignoring all prime masks on this side is conservative.
    C=pack((y**6,0) for y in range(1,1<<15,2) if 1<<86<=y**6<1<<88)
    assert len(C)//3==2683
    total=0
    for j,k in [(4,5),(5,6),(6,8),(8,12),(12,86)]:
        A=pack((x,b) for x,b,_ in full(4,86,range(j,k),'f'))
        total+=len(A)//3
        execute('even-'+str(j),A,C,2)
        del A
    assert total==19821179
    log('FINISHED',2654187*10122+total*2683)
