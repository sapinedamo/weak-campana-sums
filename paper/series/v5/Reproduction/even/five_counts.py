"""Certified independent squarefree counts via Möbius inversion."""
from math import gcd,isqrt
from pathlib import Path
import sys
assert __debug__
M=(1<<15)+1
mu=[1]*M
prime=[True]*M
for p in range(2,M):
    if prime[p]:
        for n in range(p,M,p):
            mu[n]*=-1
            prime[n]=False
        for n in range(p*p,M,p*p):
            mu[n]=0
def count(t,q,accept):
    tot=0
    for d in range(1,isqrt(t-1)+1):
        if mu[d] and gcd(d,q)==1:
            z,r=divmod((t-1)//(d*d),q)
            tot+=mu[d]*(len(accept)*z+sum(1 for j in accept if (j*pow(d*d,-1,q))%q<=r))
    return tot
sx=[j for j in range(90) if j%2 and j%5 and j%9 in (1,8)]
sy=[j for j in range(30) if gcd(j,30)==1]
sums=[0,0,0];ns=[0,0,0]
from functools import lru_cache
count=lru_cache(None)(count)
sx,sy=tuple(sx),tuple(sy)
replay=[]
for line in Path(sys.argv[2] if len(sys.argv)>2 else 'five_windows.txt').read_text().splitlines():
    h,b,l,u,x0,x1,y0,y1=map(int,line.split())
    nx=count(x1,90,sx)-count(x0,90,sx)
    ny=count(y1,30,sy)-count(y0,30,sy)
    ns[h]+=nx;sums[h]+=nx*ny
    replay.append(f'{h} {b} {nx} {ny} {nx*ny}')
for h in [1,2]:
    print("Case",h,"x",ns[h],"pairs",sums[h])
if len(sys.argv)>1:
    records=Path(sys.argv[1]).read_text().splitlines()
    assert records[2:-2]==replay
    assert records[-2:]==[f'Total {h} {ns[h]} {sums[h]} 0 0' for h in [1,2]]
    print("All records match.")
