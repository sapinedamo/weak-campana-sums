"""Exact count of positions respecting the original order A<C."""
from pathlib import Path
import numpy as np
ns={'__name__':'replay'}
source=Path('scan.py').read_text().split("if __name__=='__main__'")[0]
exec(compile(source,'scan.py','exec'), ns)
def count(U,C,H):
    x=U[:,0].astype(np.uint64)
    b=x*x
    a=b*32
    b=b*U[:,1]
    mask=2**32-1
    u=a>>32;v=b>>32
    assert int(u.max())+int(v.max())+2<1<<32
    cross=u*(b&mask)+v*(a&mask)+(((a&mask)*(b&mask))>>32)
    z=u*v+(cross>>32)
    assert int(z.max())<1<<39
    where=np.searchsorted(H,z)
    n=len(U)*len(C)-int(where.sum())
    eq=np.nonzero(z==H[where])[0]
    for t in eq:
        X,Q=map(int,U[t]);A=32*Q*X**4
        assert A>>64==int(z[t])
        n-=int(A>=C[where[t]])
    return n
t=r=0
for i,_,A,C in ns['domain'](ns['primes']()):
    H=np.array([v>>64 for v in C],dtype=np.uint64)
    assert np.all(H[1:]>H[:-1])
    ordered=sum(count(A[j:j+200000],C,H) for j in range(0,len(A),200000))
    print(i,len(A)*len(C),ordered,flush=True)
    t+=len(A)*len(C);r+=ordered
assert t==69035641644
print('Total',t,'oriented',r)
