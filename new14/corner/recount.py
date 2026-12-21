"""Exact CPU recount of the three x^4 +/- y^7 corner rectangles.
Run python3 recount.py with NumPy and assertions enabled.
Hash layouts are LE uint32 y in order, followed by LE uint64 x in order.
The rectangle is counted before coprimality or the mod-9 test.
"""
import csv
import gzip
import hashlib
from fractions import Fraction
from math import gcd,isqrt
from pathlib import Path
import numpy as np

boxes=[
    ('difference','129.125','129.29','119.63','119.85',-1),
    ('sum','129.125','129.32','119.63','119.88',1),
    ('sum_with_S','121','121.32','108.40','108.93',1),
]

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

def good_y(v,sign):
    return gcd(v,42)==1 and (v+sign)%4==0 and all(v%(p*p) for p in range(5,isqrt(v)+1,2))

def check_csv():
    f=Path(__file__).resolve().parent.parent/'sevenplus'/'coherent.csv.gz'
    content=gzip.decompress(f.read_bytes())
    assert hashlib.sha256(content).hexdigest()=='6b39c3aeb3f2490397268d3bbad52334ebcf03c318c6e7ee4ecdcd0d17ca0e41'
    rows=[list(map(int,r)) for r in csv.reader(content.decode().splitlines()[1:])]
    assert all(a[0]<b[0] for a,b in zip(rows,rows[1:]))
    return rows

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

expected={
    'difference':(46017103,410,'27d8d30a77e5a124b30ba2e34bb9d69e90b139a74f318a5d2961b98b3f50f4dc'),
    'sum':(54526151,465,'eacfb3d83dec0b8a02832a09c4728bba2bf8b33c5aa67d7ba2683d463ba5b3be'),
    'sum_with_S':(22130512,331,'d51a26846f90a0cccb3c838351e985ea71acac4766456292a8d4e6424575cbfa')
}

def main():
    if not __debug__:raise ValueError('Assertions must be enabled')
    rows=check_csv()
    total=0
    for field,(label,xa,xb,ya,yb,sign) in enumerate(boxes,2):
        a,b=endpoint(xa,4),endpoint(xb,4)
        c,d=endpoint(ya,7),endpoint(yb,7)
        y=[j for j in range(c,d) if good_y(j,sign)]
        got=[r for r in rows if r[field] and c**7<=r[0]<d**7]
        assert [(r[0],r[1],r[field]) for r in got]==[(j**7,1,1) for j in y]
        print(label,'x half-open',a,b,'y half-open',c,d,'coherent csv matched',len(got),flush=True)
        h=hashlib.sha256(np.array(y,dtype='<u4').tobytes())
        nx=0
        for x in xblocks(a,b):
            h.update(x)
            nx+=len(x)
        assert (nx,len(y),h.hexdigest())==expected[label]
        assert nx==exact_count(a,b)
        total+=nx*len(y)
        print(label,'nx',nx,'ny',len(y),'positions',nx*len(y),'sha256',h.hexdigest(),flush=True)

    print('Mobius counts agree. Total signed positions',total)

if __name__=='__main__':main()
