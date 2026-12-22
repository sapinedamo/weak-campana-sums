"""Count positions by scanning y and counting x through a prefix sieve."""
from collections import defaultdict
from math import gcd,isqrt,prod
from pathlib import Path

import sys
assert __debug__
mode=sys.argv[1] if len(sys.argv)>1 else ''
coeff=13 if mode=='13' else 1 if mode in ('pure','quarter') else 5
assert mode in ('','5','13','pure','quarter')
Y=defaultdict(list)
groups=defaultdict(list)
A=[]
for line in Path('shape'+mode+'.txt').read_text().splitlines():
    tag,*words=line.split()
    if tag=='C':
        j,y=map(int,words)
        Y[j].append(y)
    else:
        assert tag=='A'
        j,q,d,t,r,h,a,b=map(int,words)
        groups[d].append(len(A))
        A.append((j,q,d,t,r,h,a,b))
primes=[i for i in range(2,25000) if all(i%d for d in range(2,isqrt(i)+1))]
possible=[]
Yrange=range(208000,289560) if mode in ('pure','quarter') else range(135000 if mode else 174517,174519 if mode else 221434)
for y in Yrange:
    if y%coeff or gcd(y,6)>1 or any(y%(p*p)==0 for p in primes if p<539):continue
    if mode in ('pure','quarter'):
        if y**6<2**106:continue
    elif mode and not (2**530<=(coeff*y**6)**5<2**534):continue
    assert y in Y[((coeff*y**6)**16).bit_length()-1]
    possible.append(y)
assert possible==sorted(y for values in Y.values() for y in values)
print('independent C',len(possible))
out=[None]*len(A)
D=65536
for d,indices in groups.items():
    size=max(A[k][-1] for k in indices)//d+2
    assert size<25000**2
    bad=bytearray(size)
    for p in primes:
        g=p if (6*coeff*d)%p==0 else p*p
        if g<size:bad[::g]=bytes([1])*(1+(size-1)//g)
    step=1024
    counts=[0]
    for u in range(0,size,step):counts.append(counts[-1]+bad.count(0,u,u+step))
    def upto(x):
        v=x//d+1
        j=v//step
        return counts[j]+bad.count(0,j*step,v)
    for k in indices:
        j,q,d,t,r,h,a,b=A[k]
        assert d==prod(p for p in primes if q%p==0 or p==3 and t)
        assert q%4==1 and (coeff==1 or q%coeff!=0) and (d%3==0)==t
        assert all(p<(25000 if mode else 421) for p in primes if d%p==0)
        n=upto(b)-upto(a-1)
        pos=0
        for y in Y[j]:
            C=coeff*y**6
            lo=isqrt(isqrt(C*r//(D*q)))
            hi=isqrt(isqrt((C*h-1)//(D*q)))
            assert a-1<=lo<=hi<=b
            pos+=upto(hi)-upto(lo)
        out[k]=j,q,t,n,len(Y[j]),pos
for row in out:print(*row)
