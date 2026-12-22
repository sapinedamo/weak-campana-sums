"""Check the reverse projection from the complete interval, independently of R17.
Inputs are list.txt and forced.txt from the archived projection.py --emit.
"""
from hashlib import sha256
from collections import Counter
from functools import lru_cache
from math import isqrt, log2
from fractions import Fraction
from pathlib import Path
if not __debug__: raise RuntimeError("keep assertions enabled")

# The directed logarithm and the upper root bracket follow new18/reverse/audit.py.
B=1<<80
D=1<<40
L=10**8
LOG_TWO=Fraction(693147180559945310,10**18)
q=Fraction(1,3)
assert 2*sum(q**k/k for k in range(1,50,2))+2*q**51/(51*(1-q*q))<LOG_TWO
def logdown(n,d=1):
    assert n>0 and d>0
    k=n.bit_length()-d.bit_length()
    if k>=0:d<<=k
    else:n<<=-k
    if d>n:n*=2;k-=1
    assert d<=n<2*d
    w=B*(n-d)//(n+d)
    u=w
    a=0
    for j in range(1,44,2):
        a+=u//j
        u=u*w*w//B**2
    return B*k+2*a*LOG_TWO.denominator//LOG_TWO.numerator
@lru_cache(8192)
def gain(t):
    assert 0<t<=D
    r=isqrt(t*D)+1
    a=2*D;b=3*D
    while b-a>1:
        k=(a+b)//2
        if (k**3-3*k*D**2)**2>4*D**5*(D+r):b=k
        else:a=k
    assert (b**3-3*b*D**2)**2>4*D**5*(D+r)
    return 6*L*logdown(45366*D*D,10000*b*b)
@lru_cache(None)
def charge(p,e):
    if p==3:return B*10**6*{6:247,7:226,8:259,9:373,10:350}.get(e,384)
    if e==6:return 0
    t={7:4864,8:8110,9:10435}.get(e,12093)
    return 1000*(19052 if e%p==0 else t)*e*logdown(p)

def certificate(C,E,forced):
    # First try the endpoint and the floor of the height.
    if (C.bit_length()-1)*B*17982055+E+gain(D)>2075321900*B:
        return "endpoint"
    P=(1168 if forced or isqrt(C)**2==C else 886 if C%4==3 else 0)*10**5*B
    c=logdown(C)
    # A real approximation proposes a cut only. The assertions certify it.
    t=min(D,int(D*2**((3.7951-P/(L*B)-.036509*log2(C))/1.036509))+2)
    assert t==D or c*3650900+P+103650900*logdown(t,D)>379510000*B
    assert c*17982055+E+gain(t)>2075321900*B,(C,E,t)
    if forced:
        assert C%4==1 and isqrt(C)**2!=C
        assert c*17982055+E+gain((D+2)//3)>2075321900*B
    return "split" if t<D else "exact_height"

def read(name):
    data=Path(name).read_bytes()
    v=list(map(int,data.split()))
    assert v==sorted(set(v))
    print(name,sha256(data).hexdigest(),len(v))
    return set(v)

lo,hi=1<<86,1<<106
keep=read("list.txt");forced=read("forced.txt")
assert len(keep)==157675 and len(forced)==2205 and forced<keep
assert all(lo<=c<hi for c in forced)
kept={c for c in keep if lo<=c<hi}
counts=Counter()
sieve=bytearray(1<<18)
assert len(sieve)**6>=hi
primes=[]
for p in range(2,len(sieve)):
    if sieve[p]:continue
    if p>2 and p**6<hi:primes.append((p,p**6))
    for i in range(p*p,len(sieve),p):sieve[i]=1

def visit(k,C,E,six):
    if C>=lo:
        counts['all']+=1
        if not six: counts['no_six']+=1
        elif C not in keep: counts[certificate(C,E,False)]+=1
        else:
            kept.remove(C)
            if C in forced:
                assert certificate(C,E,True)=='split'
                counts['forced']+=1
            else:counts['retained']+=1
    for j in range(k,len(primes)):
        p,x=primes[j];u=C*x
        if u>=hi:break
        e=6
        while u<hi:
            visit(j+1,u,E+charge(p,e),six or e==6)
            u*=p;e+=1

visit(0,1,0,False)
assert not kept and counts['forced']==len(forced)
for key in ['all','no_six','endpoint','exact_height','split','forced','retained']:
    print(key,counts[key])
assert counts['all']*2==sum(counts.values())
v=sorted(c for c in keep-forced if (1<<97)<=c<hi)
assert len(v)==66836
print('final',len(v),'squares',sum(isqrt(c)**2==c for c in v))
print('final sorted LF digest',sha256(''.join(str(c)+'\\n' for c in v).encode()).hexdigest())
