"""Independent cut certificates read the old R17 column on standard input.

No import of projection.py. Every omitted C is checked individually.
"""
import sys
from hashlib import sha256
from pathlib import Path
from fractions import Fraction
from functools import cache
from math import log2, isqrt
if not __debug__:raise RuntimeError('keep assertions enabled')
B=1<<80
D=1<<40
L=10**8
z=Fraction(1,3)
ln2=Fraction(693147180559945310,10**18)
assert 2*sum(z**j/j for j in range(1,50,2))+2*z**51/(51*(1-z*z))<ln2
@cache
def logdown(n,d=1):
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
    return B*k+2*a*ln2.denominator//ln2.numerator
def reflect(t):
    # Strictly increase the rational cube-root enclosure via bisection.
    r=isqrt(t*D)+1
    a=2*D;b=3*D
    while b-a>1:
        k=(a+b)//2
        if (k**3-3*k*D**2)**2>4*D**5*(D+r):b=k
        else:a=k
    return 6*L*logdown(45366*D*D,10000*b*b)
sieve=bytearray(290000)
primes=[]
for p in range(2,len(sieve)):
    if not sieve[p]:
        primes.append(p)
        for i in range(p*p,len(sieve),p):sieve[i]=1
def exact_cost(C):
    n=C
    E=0
    for p in primes:
        if p**6>n:break
        if n%p:continue
        e=0
        while n%p==0:e+=1;n//=p
        assert e>=6
        if p==3:
            E+=B*10**6*{6:247,7:226,8:259,9:373,10:350}.get(e,384)
        elif e>6:
            t={7:4864,8:8110,9:10435}.get(e,12093)
            if e%p==0:t=19052
            E+=1000*t*e*logdown(p)
    assert n==1
    return E
def verify(C,forced):
    P=(1168 if forced or isqrt(C)**2==C else 886 if C%4==3 else 0)*10**5*B
    c=logdown(C)
    E=exact_cost(C)
    # Floating point proposes only a cut. All comparisons below are integer.
    t=min(D,int(D*2**((3.7951-P/(L*B)-.036509*log2(C))/1.036509))+2)
    assert t==D or c*3650900+P+103650900*logdown(t,D)>379510000*B
    assert c*17982055+E+reflect(t)>2075321900*B
    if forced:
        assert C%4==1 and C<2**106
        assert c*17982055+E+reflect((D+2)//3)>2075321900*B
def fourth(X):
    return isqrt(isqrt(X))
def main():
    data=sys.stdin.buffer.read()
    digest=sha256(data).hexdigest()
    expected=(Path(__file__).resolve().parent/'../../new17/six/exports.log').read_text().splitlines()[-1]
    assert expected.split()[-1]==digest
    print('R17',digest)
    old={int(s.split()[0]) for s in data.splitlines()}
    def read(name):
        data=Path(name).read_bytes()
        values=list(map(int,data.split()))
        assert values==sorted(set(values))
        print(name,sha256(data).hexdigest())
        return set(values)
    keep=read('list.txt')
    force=read('forced.txt')
    assert len(old)==165738 and force<keep<old
    for C in old-keep:verify(C,False)
    for C in force:verify(C,True)
    print('old',len(old),'discards checked',len(old-keep),'forced checked',len(force))
    print('forced pairs',sum((fourth(C-1)+1)//2-(fourth(C//3)+1)//2 for C in force))
    for H in (87,88,89):
        rem=[C for C in keep-force if C>=1<<H]
        print('lower',H,'count',len(rem),'squares',sum(isqrt(C)**2==C for C in rem))
    for H in (106,107,108):
        u=[C for C in keep if C.bit_length()==H+1]
        assert all(isqrt(C)**2==C for C in u)
        print('band',H,len(u))
    for H in (106,107,108,109):
        rem=[C for C in keep-force if (1<<87)<=C<(1<<H)]
        print('joint',H,'count',len(rem),'squares',sum(isqrt(C)**2==C for C in rem))
if __name__=='__main__':main()
