"""Alternate host enumeration and Mobius count, Python with NumPy."""
import csv,gzip,hashlib
from fractions import Fraction
from math import gcd,isqrt
from pathlib import Path
import numpy as np
assert __debug__
def endpoint(text,exponent):
    """Least t >= 2^(text/exponent) by exact integer comparisons."""
    r=Fraction(text)/exponent
    a,b=r.numerator,r.denominator
    target=1<<a
    low,high=0,1<<((a+b-1)//b)
    while high-low>1:
        mid=(high+low)//2
        if pow(mid,b)>=target:high=mid
        else:low=mid
    assert pow(high-1,b)<target<=pow(high,b)
    return high

def xblocks(a,b):
    """Only odd integers are represented, in consecutive half-size blocks."""
    first=a|1
    stop=isqrt(b-1)
    sieve=bytearray([1])*(stop+1)
    sieve[:2]=b'\0\0'
    for p in range(2,isqrt(stop)+1):
        if sieve[p]:
            sieve[p*p::p]=bytes((stop-p*p)//p+1)
    steps=[3]+[p*p for p in range(5,stop+1,2) if sieve[p]]
    chunk=1<<22
    for lo in range(first,b,2*chunk):
        n=min(chunk,(b-lo+1)//2)
        mask=bytearray([1])*n
        for k in steps:
            # Odd start lo. Advance to the first odd multiple of k.
            t=(-lo)%k
            if t&1:t+=k
            t//=2
            if t<n:mask[t::k]=bytes(1+(n-1-t)//k)
        out=np.flatnonzero(np.frombuffer(mask,dtype=np.uint8)).astype('<u8')
        out*=2
        out+=lo
        yield out

def exact_count(a,b):
    """Möbius inversion gives a separate count without a prime table."""
    R=isqrt(b-1)
    mu=[0]*(R+1)
    mu[1]=1
    # Sum_{d|k} mu(d) = [k=1], processing the divisors in increasing order.
    for j in range(1,R+1):
        if mu[j]:
            for k in range(j+j,R+1,j):mu[k]-=mu[j]
    def reduced(n):
        return n-n//2-n//3+n//6
    return sum(mu[j]*(reduced((b-1)//(j*j))-reduced((a-1)//(j*j)))
               for j in range(1,R+1) if gcd(j,6)==1 and mu[j])

def ep(n,d):
    a=endpoint(Fraction(n,1000),d)
    assert (a-1)**(1000*d)<1<<n<=a**(1000*d)
    return a
def main():
    raw=gzip.decompress((Path(__file__).resolve().parents[2]/'new15/corner/final.csv.gz').read_bytes())
    assert hashlib.sha256(raw).hexdigest()=='3c1346e224d848d1f206f542fb47a28ba39c7eeba00636fa73204be93f6795cd'
    rows=[tuple(map(int,r)) for r in list(csv.reader(raw.decode().splitlines()))[1:]]
    for k in range(3):
        assert all(w==1 and t[k]==1 for C,w,*t in rows if t[k] and C>=1<<(116 if k<2 else 100))
    for band,s in enumerate(Path('cuts.txt').read_text().splitlines(),1):
        k,l,h,L,H,*_,H3=map(int,s.split())
        a,b=ep(l,4),ep(h,4)
        d,e,e3=ep(L,7),ep(H,7),ep(H3,7)
        sign=1 if k else -1
        ys=[y for y in range(d,e) if y%7 and y%4==(-sign)%4 and (y%3 or y<e3) and all(y%(i*i) for i in range(2,isqrt(y)+1))]
        assert a**4>ys[-1]**7 and (b-1)**4+ys[-1]**7<1<<130
        groups=[[] for j in range(4)]
        for y in ys:
            t=(-sign*pow(y,7,9))%9
            groups[1+(t-1)//3 if t%3==1 else 0].append(y)
        dig=[hashlib.sha256(np.array(G,dtype='<u4').tobytes())for G in groups]
        counts=[0]*4
        for xx in xblocks(a,b):
            u=xx%9
            # Roots for 1,4,7 under fourth powering mod 9, respectively.
            for j,mask in enumerate([None,(u==1)|(u==8),(u==4)|(u==5),(u==2)|(u==7)]):
                values=xx if mask is None else xx[mask]
                dig[j].update(values)
                counts[j]+=len(values)
        assert counts[0]==sum(counts[1:])==exact_count(a,b)
        N=0
        for j,G in enumerate(groups):
            if not G:continue
            N+=len(G)*counts[j]
            print('domain',band*10+j,len(G),counts[j],len(G)*counts[j],dig[j].hexdigest(),flush=True)
        print('BAND',band,k,l,h,len(ys),counts[0],len(ys)*counts[0],N,flush=True)
if __name__=='__main__':main()
