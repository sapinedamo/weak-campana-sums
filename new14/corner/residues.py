"""A local sieve for type 1, without a claim of global existence or nonexistence."""
from collections import Counter
from functools import cache
from math import prod, gcd
from pathlib import Path
import gzip,csv
import numpy as np
assert __debug__
P=[p for p in range(3,128,2) if all(p%i for i in range(2,p))]
roots={p:Counter(pow(i,4,p) for i in range(1,p))for p in P}
den=prod(p*p for p in P)
def local(c,sgn,p):
    if c%p==0:return p*(p-1)
    return p*p-1-(p-1)*roots[p][-sgn*c%p]
def allowed(c,sgn,p,x):
    return x%(p*p)!=0 and not (x%p==c%p==0) and (bool((x**4+sgn*c)%p) or (x**4+sgn*c)%(p*p)==0)
def blocks(c,sgn,lo,hi,block=1000000):
    """Yield odd x in [lo,hi) surviving local conditions for A=x^4. Call only for type 1."""
    assert sgn in (-1,1) and (1+sgn*c)%4==0 and 1<=lo<hi<2**62
    for a in range(lo|1,hi,2*block):
        b=min(a+2*block,hi)
        X=np.arange(a,b,2,dtype=np.int64)
        mask=np.ones(len(X),bool)
        for p in P:
            q=p*p
            step=p if c%p==0 else q
            mask[(-a*pow(2,-1,step))%step::step]=False
            if c%p:
                for z in range(1,p):
                    if (pow(z,4,p)+sgn*c)%p:continue
                    off=((z-a)*pow(2,-1,p))%p
                    sl=slice(off,None,p)
                    v=X[sl]%q
                    mask[sl]&=(((v*v%q)**2+sgn*(c%q))%q==0)
        yield X[mask]
def main():
    for p in P:
        for c in [1,3,7,p,2*p+1]:
            for s in [-1,1]:
                assert sum(allowed(c,s,p,x) for x in range(p*p))==local(c,s,p)
    with gzip.open(Path(__file__).with_name('final.csv.gz'),'rt') as f:
        data=[tuple(map(int,row)) for row in list(csv.reader(f))[1:]]
    for field,s in [(2,-1),(3,1),(4,1)]:
        typed=[r[0]for r in data if r[field]==1]
        num=[prod(local(c,s,p) for p in P)for c in typed]
        for c in (typed[0],typed[-1]):
            a=5000000000 if field!=4 else 1100000000
            b=a+4096
            z=[int(x) for group in blocks(c,s,a,b,521) for x in group]
            assert z==[x for x in range(a|1,b,2)if all(allowed(c,s,p,x) for p in P)]
        print(field,len(typed),'min mean max for uniform odd residues',min(num)/den,sum(num)/(len(num)*den),max(num)/den)
        print('exact mean fraction',sum(num),len(num)*den)
if __name__=='__main__':main()
