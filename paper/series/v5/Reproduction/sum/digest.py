"""Verify the complete two base lists independently, using prime squares only."""
from hashlib import sha256
from pathlib import Path
import numpy as np
assert __debug__
s=bytearray([1])*65536
for d in range(2,256):
    if s[d]:
        for m in range(d*d,65536,d):s[m]=0
squares=[p*p for p in range(5,65536) if s[p]]
def bases(lo,hi):
    begin=lo|1
    ok=np.ones((hi-begin+1)//2,dtype=bool)
    for n in [3]+squares:
        if n>=hi:break
        # begin+2i=0 modulo n, where n is odd.
        i=(-begin*((n+1)//2))%n
        if i<len(ok):ok[i::n]=False
    return (begin+2*np.flatnonzero(ok).astype(np.uint64)).astype('<u4')
rows=Path('grid.txt').read_text().splitlines()
counts=Path('count.txt').read_text().splitlines()
assert len(rows)==len(counts)==232
prev=None
for line,check in zip(rows,counts):
    p,h,_,_,x,X,z,Z=map(int,line.split())
    if prev!=(x,X):
        allx=bases(x,X)
        prev=x,X
    if p%3==2:
        assert p in (11,23)
        # Allowed representatives modulo 9 obtained by direct fourth powers.
        y=allx%9
        t=2 if p==11 else 4
        assert (t**4+p**7)%9==0
        xs=allx[((y==t)|(y==9-t)) & (allx%p!=0)]
    else:xs=allx[allx%p!=0]
    zs=bases(z,Z)
    zs=zs[zs%p!=0]
    assert list(map(int,check.split()))==[p,h,len(xs),len(zs),len(xs)*len(zs)]
    print(p,h,sha256(xs.tobytes()+zs.tobytes()).hexdigest() if len(zs) else 'empty',flush=True)
