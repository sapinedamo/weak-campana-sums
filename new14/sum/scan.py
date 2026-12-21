"""Bounded search, odd sixth power and order five. Windows x64, CUDA 12, Python and NumPy."""
import hashlib,sys,time
from pathlib import Path
from math import isqrt,gcd
from array import array
import numpy as np
if not __debug__:raise RuntimeError('assertions required')
def primes():
    n=750000
    s=bytearray([1])*(n+1)
    for p in range(2,isqrt(n)+1):
        if s[p]:s[p*p:n+1:p]=bytes(1+(n-p*p)//p)
    return [p for p in range(2,n+1) if s[p]]
RATES=[(819, 2260035, 96231, 274985), (818, 2254141, 92090, 282018), (817, 2248264, 88059, 289168), (816, 2242401, 84133, 296444), (815, 2236554, 80313, 303849), (814, 2230722, 76596, 311392), (813, 2224906, 72981, 319078), (812, 2219104, 69465, 326917), (811, 2213318, 66048, 334917), (810, 2207547, 62727, 343088), (809, 2201790, 59502, 351437), (808, 2196049, 56371, 359976), (807, 2190323, 53332, 368720), (806, 2184612, 50385, 377676), (805, 2178915, 47527, 386865), (804, 2173234, 44759, 396294), (803, 2167567, 42077, 405991), (802, 2161915, 39483, 415962), (801, 2156278, 36974, 426236), (800, 2150655, 34549, 436837), (799, 2145047, 32209, 447781), (798, 2139454, 29951, 459106), (797, 2133875, 27775, 470841), (796, 2128311, 25681, 483019), (795, 2122761, 23668, 495682), (794, 2117226, 21735, 508878), (793, 2111706, 19882, 522660), (792, 2106199, 18109, 537084), (791, 2100707, 16415, 552227), (790, 2095230, 14801, 568160), (789, 2089766, 13265, 585001), (788, 2084317, 11809, 602843), (787, 2078882, 10433, 621825), (786, 2073462, 9137, 642117), (785, 2068055, 7921, 663929)]
def digest(a,b):
    d=hashlib.sha256()
    d.update(a.astype('<u4').tobytes())
    d.update(b''.join(y.to_bytes(16,'little')for y in b))
    return d.hexdigest()
def domain(pp,last=785):
    assert (32*750000**5)**2>1<<205 and pp[:3]==[2,3,5]
    sq=bytearray([1])*140000
    for p in pp:
        if p*p>=140000:break
        sq[p*p::p*p]=bytes(1+(139999-p*p)//(p*p))
    assert 140000**48>1<<820
    Ys={i:[]for i in range(785,820)}
    for y in range(80001,140000,2):
        if y%3==0 or not sq[y]:continue
        i=(y**48).bit_length()-1
        if i in Ys:Ys[i].append(y**6)
    assert 80001**48<1<<785
    lg=[(p**64).bit_length()-1 for p in pp]
    for i,g,t,B in RATES:
        if i<last:break
        Y=Ys[i]
        high=Y[-1]-1;low=(Y[0]*t)//100000
        cnt=0
        small=array('I');pieces=[];nx=0;num=0
        def walk(q,d,c,k):
            nonlocal cnt,small,nx
            if c>=B*64 or 32*q*d**4>high:return
            cnt+=1
            l=isqrt(isqrt(low//(32*q)))+1
            u=isqrt(isqrt(high//(32*q)))
            l+=(d-l)%(2*d)
            if l<=u:
                assert u<1<<32 and q<1<<32 and q*u*u<1<<64 and 32*u*u<1<<64
                if u-l<160*d:
                    for x in range(l,u+1,2*d):
                        if q%3==1 and x%3 and (32*q*pow(x,4,9)+1)%9:continue
                        small.append(x);small.append(q)
                else:
                    x=np.arange(l,u+1,2*d,dtype=np.uint32)
                    if q%3==1:
                        r=(x%9).astype(np.uint64)
                        x=x[((r%3)==0)|(((r**4*(32*q%9)+1)%9)==0)]
                    if len(x):
                        nx+=len(x)
                        pieces.append(np.column_stack((x,np.full(len(x),q,dtype=np.uint32))))
            for j in range(k,len(pp)):
                p=pp[j];v=lg[j]
                if c+31565*v>=B*64 or 32*q*p*(d*p)**4>high:break
                w=(78280 if p==5 else 31565,54654,109592 if p==7 else 74998)
                for e,cost in enumerate(w,1):
                    if c+cost*v<B*64:walk(q*p**e,d*p,c+cost*v,j+1)
        for q,d,c in [(1,1,0),(3,3,140000),(9,3,252100),(27,3,237800)]:
            walk(q,d,c*64,2)
        if small:pieces.append(np.frombuffer(small,dtype=np.uint32).reshape(-1,2))
        A=np.vstack(pieces)
        assert len(A)==nx+len(small)//2
        yield i,cnt,A,Y
if __name__=='__main__' and '--cpu' in sys.argv:
    tot=0
    for i,n,A,Y in domain(primes()):
        count=len(A)*len(Y)
        tot+=count
        print('window',i,n,len(A),len(Y),count,digest(A,Y),flush=True)
    print('positions',tot)
    sys.exit(0)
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
import sys,json

sys.path.insert(0,str(Path.home()/'PrimeLabCUDA2'))
import primelab
pp,receipt=primelab.primes(1,750000)
assert pp==primes() and receipt['backend']=='cuda' and receipt['fallback'] is False and receipt['version']=='2.0.0'
log('match',len(pp),json.dumps(receipt,sort_keys=True))
plist=[p for p in pp if 3<=p<128]
def transfer(A):
    return send(array('I',A.tobytes()))
ps={2:plist[::-1][:24],3:[p for p in reversed(plist) if p%3==1][:14]}
print('characters',ps,flush=True)
u=1<<21
s=np.ones(u,dtype=bool)
for p in [2]+plist:s[::p]=False
f=np.nonzero(s)[0].astype(np.int64)
hi=1<<104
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
extern "C" __global__ void cross(const I *xs,const X *ys,I len,I*stat,U*out,
 const I*e2,const I*f2,const I*e3,const I*f3){
    I i=blockIdx.x*blockDim.x+threadIdx.x;
    I j=blockIdx.y;
    if(i>=len)return;
    U x=xs[2*i],q=xs[2*i+1];
    U b=x*x,r=q*b;b*=32;
    X A={b*r,__umul64hi(b,r)},C=ys[j];
    
    for(I t=1;t<2;t++){
        X d;
        if(t)d={A.l+C.l,A.h+C.h+(A.l+C.l<A.l)};
        else d={A.l-C.l,A.h-C.h-(A.l<C.l)};
        if(!(d.l&1)||d.h>=(1ull<<40)){atomicAdd(stat,1);continue;}
        if(!maybe(d,e2,f2,e3,f3))continue;
        I k=atomicAdd(stat+1,1);
        if(k<2000000)out[k]=((U)j<<33)+((U)i<<1)+t;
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
stat=alloc(8);out=alloc(8*2000000)

def test(h,A,C):
    assert 0<len(A)*len(C)<2**32-2000000 and len(C)<65536
    aa=send(array("I",A.astype('<u4').tobytes()))
    cc=send(array("Q",b''.join(x.to_bytes(16,'little') for x in C)))
    zero(stat,2)
    run('cross',(len(A)+255)//256,len(C),aa,cc,I(len(A)),stat,out,e2,f2,e3,f3)
    sync();er,cn=get(stat,2,'I')
    ck(cu.cuMemFree_v2(aa));ck(cu.cuMemFree_v2(cc))
    assert er==0 and cn<2000000
    hit=sorted((v>>1&0xffffffff,v>>33) for v in get(out,cn,'Q'))
    assert len(set(hit))==cn
    good=[];prim=[]
    for i,j in hit:
        x,q=map(int,A[i]);a=32*q*x**4;c0=C[j]
        assert a+c0<2**104
        if powerful(a+c0):
            good.append((i,j))
            if gcd(a,c0)==1 and a<c0:prim.append((a,c0))
    if h>=0:
        if prim:log("primitive",prim)
        assert not prim
    else:
        def exact(n):
            j=2
            while j*j<=n:
                e=0
                while n%j==0:n//=j;e+=1
                if e==1:return False
                j+=1
            return n==1
        oracle=[(i,j)for i,(x,q)in enumerate(A.tolist()) for j,c0 in enumerate(C) if exact(32*q*x**4+c0)]
        assert oracle==good and len(prim)>0
        log('control',len(A)*len(C),cn,len(good),len(prim))
    return cn,len(good),hashlib.sha256(repr(hit).encode()).hexdigest(),[(int(A[i,0]),int(A[i,1]),C[j])for i,j in good]
test(-1,np.array([(x,q)for x in range(1,14,2)for q in (1,3,5)],dtype=np.uint32),list(range(1,501,2)))
tot=ret=power=0
last=785 if len(sys.argv)==1 else int(sys.argv[1])
assert 785<=last<=819
for i,n,A,C in domain(pp,last):
    log('window',i,n,len(A),len(C),len(A)*len(C),digest(A,C))
    h=hashlib.sha256()
    num=0;good=[]
    for j in range(0,len(A),1000000):
        r,z,d,g=test(i,A[j:j+1000000],C)
        num+=r;good.extend(g);h.update(d.encode())
    log('records',num,len(good),0,h.hexdigest(),good)
    tot+=len(A)*len(C);ret+=num;power+=len(good)
log('COMPLETE',last,tot,ret,power)
