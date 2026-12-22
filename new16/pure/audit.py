"""Independent integer CPU reconstruction of the reflected fourth-power domains.

Python 3.10 or newer with assertions enabled. No search implementation imports.
"""
from functools import cache
from hashlib import sha256
from fractions import Fraction as F
from pathlib import Path
from math import isqrt, ceil
import csv, gzip, struct

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
HERE=Path(__file__).resolve().parent
S=10**6
Q=1<<64
N=128
BOUND=118*N+64
ORDER7=1851181  # Lower charge in millionths, R15 new15/seven/local.log

@cache
def ceil_power(a,d):
    # Smallest integer with d-th power >= 2^a, by integer comparison.
    lo,hi=0,1<<((a+d-1)//d)
    while hi-lo>1:
        m=(hi+lo)//2
        if m**d >= 1<<a: hi=m
        else: lo=m
    assert (hi-1)**d<1<<a<=hi**d
    return hi

def seventh_powers():
    caps=[ceil_power(j,1000) for j in (106657,105125)]
    lo,hi=ceil_power(100,7),ceil_power(107,7)
    ok=bytearray([1])*hi
    for r in range(2,isqrt(hi-1)+1):
        for i in range(r*r,hi,r*r):ok[i]=0
    ys=[y for y in range(lo,hi) if ok[y] and y%4==3 and y%7 and y**7<caps[y%3==0]]
    print('integer caps',*caps)
    print('seventh powers',len(ys),'divisible by three',sum(y%3==0 for y in ys),
          'smallest/largest base',min(ys),max(ys))
    assert len(ys)==3063
    # Cross-check the independently generated list against the uncut R15 rows.
    old=gzip.decompress((HERE.parents[1]/'new15/corner/final.csv.gz').read_bytes())
    assert sha256(old).hexdigest()=='3c1346e224d848d1f206f542fb47a28ba39c7eeba00636fa73204be93f6795cd'
    prior=[]
    for line in csv.reader(old.decode().splitlines()[1:]):
        c,w,_,_,flag=map(int,line)
        if flag and (1<<100)<=c<caps[c%3==0]:
            assert flag==w==1
            prior.append(c)
    assert prior==[y**7 for y in ys]
    return ys

def root_upper(q,n,scale):
    # Smallest grid point STRICTLY above q^(1/n).
    target=q.numerator*scale**n//q.denominator
    if n==2: a=isqrt(target)
    else:
        a=0
        for k in reversed(range((target.bit_length()+n-1)//n)):
            if (a+(1<<k))**n<=target:a+=1<<k
    assert a**n<=target<(a+1)**n
    return F(a+1,scale)

def cubic(a,b):
    # Compare (z^3-3az)^2 against 4b on the 10^-8 grid after clearing denominators.
    d=10**8
    mul=3*d*d*a.numerator
    target=4*b.numerator*d**6*a.denominator**2
    def at_most(x):
        f=x*(x*x*a.denominator-mul)
        return f<=0 or f*f*b.denominator<=target
    x=0
    for k in range(40,-1,-1):
        if at_most(x+(1<<k)):x+=1<<k
    assert at_most(x) and not at_most(x+1)
    return F(x+1,d)

def log_upper(y):
    # Integer 96-bit upward mantissa and 32 fractional log bits.
    m=0
    while y>=2:
        m+=1
        y/=2
    while y<1:
        m-=1
        y*=2
    assert 1<=y<2
    b=ceil(y*(1<<96))
    for _ in range(32):
        b=-((-b*b)//(1<<96))
        carry=int(b>=1<<97)
        m=2*m+carry
        if carry:b=(b+1)//2
        assert 1<<96<=b<=1<<97
    return F(m+1,1<<32)

@cache
def reciprocal(k):
    x=root_upper(F(1<<(k+1)),128,Q)
    return ceil(6*S*log_upper(F(10000,22683)*cubic(1,4*x+2)))

@cache
def direct(k):
    t=root_upper(F(1,1<<k),128,Q)
    h=cubic(root_upper(t,3,10**12),1+t)
    y=root_upper(t,2,Q)
    w=1+2*y+root_upper(4*root_upper(t*t+t,2,Q)+4*y,2,Q)
    return (ceil(2126100+6*S*log_upper(h)-F(36509*k,N)),
            ceil(3199000+2*S*log_upper(w)-F(85820*k,N)))

@cache
def residues(c):
    # Construct admissible residue classes independently for 9 and 25.
    def local(p):
        for r in range(1,p*p):
            if c%p==0 and r%p==0:continue
            j=(r**4+c)%(p*p)
            if j==0 or j%p:yield r
    # 225, 100 and 126 are CRT idempotents for 2, 9 and 25.
    rs=sorted((225+100*a+126*b)%450 for a in local(3) for b in local(5))
    assert len(rs)==len(set(rs))
    return rs

@cache
def interval(i,div3):
    # Gaussian reciprocal is redundant because 4+u is larger than .05410 c.
    target=232274*i//N+div3*ORDER7-15828410
    k=10*N
    assert reciprocal(k-1)<=target and 54100*i//N<(4+10)*S
    while reciprocal(k)<=target:k+=1
    left=ceil_power(i+k,512)
    result=[]
    for penalty in (0,189000):
        # Linear scan, independent of the binary search in the row builder.
        last=k
        while i+last<BOUND:
            v,g=direct(last)
            if g<=177150*i//(7*N) or v<=36509*i//N:break
            rhs=v-58390+ceil(F(36509*last,N))
            if rhs<=360513*(i+last)//(10*N)+penalty:break
            last+=1
        result.append(ceil_power(min(i+last+1,BOUND),512))
    return left,result

def audit():
    bases=seventh_powers()
    # Validate that all bins relevant to the interval scan are monotone.
    a,b=direct(10*N)
    r=reciprocal(10*N)
    for k in range(10*N+1,BOUND-100*N+1):
        v,g=direct(k)
        t=reciprocal(k)
        assert v<=a and g<=b and t>=r
        assert v+ceil(F(36509*k,N))<=a+ceil(F(36509*(k-1),N))+1
        a,b,r=v,g,t
    print('validated monotone direct and reciprocal cuts on [10,18.5]')
    report={}
    for line in (HERE/'tailrows.log').read_text().splitlines():
        tag,b,sign,rows,n,h,cs=line.split()
        assert tag=='box' and sign=='1'
        report[int(b)]=(int(rows),int(n),h,int(cs))
    grand=[0,0,0]
    for b in range(100,107):
        digest=sha256()
        nc=nr=nt=0
        for y in bases:
            c=y**7
            if not (1<<b)<=c<(1<<(b+1)):continue
            nc+=1
            i=(y**896).bit_length()-1
            l,rights=interval(i,y%3==0)
            for residue in residues(c%225):
                h=rights[residue%3==0]
                # Count by floor differences, including l and excluding h.
                first=(l-1-residue)//450+1
                stop=(h-1-residue)//450+1
                if stop<=first:continue
                x=450*first+residue
                last=450*(stop-1)+residue
                assert l<=x<=last<h<=last+450 and x-450<l
                assert x**4>c and last**4+c<1<<119 and h<1<<30
                assert (x**4+c)%4==0
                assert x+450*(256*((stop-first+255)//256)-1)<1<<32
                nr+=1
                nt+=stop-first
                digest.update(c.to_bytes(16,'little')+struct.pack('<QQII',1,0,x,h))
        got=(nr,nt,digest.hexdigest(),nc)
        assert got==report[b],(b,got,report[b])
        print('matched',b,'C',nc,'progressions',nr,'positions',nt,'sha256',got[2])
        grand=[a+d for a,d in zip(grand,(nc,nr,nt))]
    assert grand[0]==3063
    print('total C, progressions, positions',*grand)

def arithmetic_checks():
    # Count unstripped cofactor candidates using an odd-only sieve.
    primes=[p for p in range(3,128,2) if all(p%d for d in range(2,isqrt(p)+1))]
    for bound in (106,117,119):
        limit=ceil_power(bound,5)
        flags=bytearray([1])*(limit//2)
        for p in primes:
            flags[p//2::p]=bytes(len(flags[p//2::p]))
        biggest=2*flags.rindex(1)+1
        assert limit<=1<<(22 if bound==106 else 24)
        print('rough',bound,flags.count(1),biggest)
    # Stress the 128-bit division test independently on both sides of
    # limb boundaries and on every residue at the largest multiples below 2^119.
    word=1<<64
    trials=0
    for p in primes:
        a=pow(p,-1,word*word)
        for anchor in (1,1<<32,1<<64,1<<96,1<<119):
            for z in range(max(1,anchor-p),min(anchor+p,1<<119)):
                lo,hi=z%word,z//word
                left=lo*(a%word)
                right=left//word+lo*(a//word)+hi*(a%word)
                w=left%word+word*(right%word)
                assert w*p%(word*word)==z
                assert (w<=((1<<128)-1)//p)==(z%p==0)
                if z%p==0:assert w==z//p
                trials+=1
    print('128-bit division controls',trials)
    # Enumerate each character table on every nonzero class rather than
    # reconstructing the exact bit packing used by the kernel.
    controls=0
    for k in (2,3):
        ps=[p for p in primes[::-1] if (p-1)%k==0][:(24 if k==2 else 14)]
        assert k**len(ps)<1<<32
        for p in ps:
            power=[pow(j,(p-1)//k,p) for j in range(p)]
            assert len(set(power[1:]))==k
            for a in range(1,p):
                for b in range(1,p):
                    z=a*a*b**3
                    assert power[z%p]==power[(b if k==2 else a*a)%p]
                    controls+=1
    print('character identities',controls)
    # All odd representatives modulo 450, for all possible c modulo 225.
    for c in range(225):
        brute=[]
        for r in range(1,450,2):
            if any((c%p==0 and r%p==0) or not r%(p*p) for p in (3,5)):continue
            z=r**4+c
            if all(z%p or not z%(p*p) for p in (3,5)):brute.append(r)
        assert residues(c)==brute
    print('CRT controls',225*225)

if __name__=='__main__':
    arithmetic_checks()
    audit()
