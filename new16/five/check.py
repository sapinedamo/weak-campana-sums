"""Independent counts and the exact nonprimitive identity."""
from pathlib import Path
from math import gcd,isqrt
a,b,c=map(int,Path('bounds.txt').read_text().split())
for x,i,k in ((a,8879,400),(b,9091,400),(c,9054,600)):
    assert (x-1)**k<1<<i<=x**k
ok=bytearray([1])*b
for r in range(2,isqrt(b)+1):
    ok[::r*r]=bytes(len(ok[::r*r]))
nx=sum(ok[x] for x in range(a,b) if x%2 and x%9 in [2,7])
ny=sum(ok[y] for y in range(1,c) if gcd(y,6)==1)
assert Path('top.log').read_text().splitlines()==['Small factors 90557',f'bases {nx} {ny} tests {nx*ny} powerful 1 primitive 0']
x=6284509;y=33607
assert 'hit 6284509 33607 33607' in Path('recover.log').read_text().splitlines()
assert a<=x<b and 0<y<c and ok[x] and ok[y] and gcd(x*y,6)==1 and x%9 in [2,7]
assert x==187*y and 32*x**4+y**6==y**4*(3*66883)**2 and gcd(x,y)>1
print('m=5 reflected top',nx,ny,nx*ny,'nonprimitive identity checked')

