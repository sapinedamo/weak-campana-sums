"""Independent row counts by squarefree inversion and residue periods."""
import sys
from math import isqrt,gcd
from functools import lru_cache
from collections import defaultdict
assert __debug__
N=65536
mu=[1]*N
prime=bytearray([1])*N
for d in range(2,N):
    if prime[d]:
        for m in range(d,N,d):
            prime[m]=0
            mu[m]=-mu[m]
        for m in range(d*d,N,d*d):mu[m]=0
@lru_cache(None)
def prefixes(p):
    groups={}
    mod=18*p
    for i in range(9):
        acc=[0]
        for t in range(mod):
            ok=gcd(t,6*p)==1 and (p%3==1 or (pow(i*i*t,4,9)+pow(p,7,9))%9==0)
            acc.append(acc[-1]+int(ok))
        groups[i]=acc
    return [(d*d,mu[d],groups[d%9]) for d in range(1,N) if mu[d] and gcd(d,6*p)==1]
def fourth(p,l,r):
    assert 0<l<r<=N*N
    m=18*p
    total=0
    for s,c,h in prefixes(p):
        if s>=r:break
        a,b=divmod((l+s-1)//s,m)
        v,w=divmod((r+s-1)//s,m)
        total+=c*((v-a)*h[-1]+h[w]-h[b])
    return total
def sixth(p,l,r):
    assert 0<l<r<N
    return sum(bool(mu[t]) and gcd(t,6*p)==1 for t in range(l,r))
by=defaultdict(lambda:[0,0,0,0])
heights=defaultdict(int)
for line in sys.stdin:
    p,h,i,j,x,X,z,Z=map(int,line.split())
    a,b=fourth(p,x,X),sixth(p,z,Z)
    by[p][0]+=1;by[p][1]+=a;by[p][2]+=b;by[p][3]+=a*b
    heights[h]+=a*b
    print(p,h,a,b,a*b)
for p in sorted(by):print('prime',p,*by[p],file=sys.stderr)
for j in (12740,12730,12720,12700,12690,12675):
    print('height',j,sum(n for h,n in heights.items() if h>=j),file=sys.stderr)
