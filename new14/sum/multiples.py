"""Independent check of all outputs in which y divides x, before the primitive test."""
from pathlib import Path
from ast import literal_eval
from math import gcd
import numpy as np
from witnesses import icbrt,isqrt,powerful
ns={'__name__':'replay'}
src=Path('scan.py').read_text().split("if __name__=='__main__'")[0]
exec(compile(src,'scan.py','exec'),ns)
def detect():
    recs=[];tot=0
    for i,n,A,C in ns['domain'](ns['primes']()):
        Y=[isqrt(icbrt(c)) for c in C]
        assert all(y**6==c for y,c in zip(Y,C))
        active=np.zeros(140001,dtype=np.bool_)
        active[Y]=True
        ay=Y[0];by=Y[-1]
        assert ay>80000 and by<140000
        max_x=int(np.max(A[:,0]))
        assert max_x*(by-ay)<4*ay*by
        count=0
        for j in range(0,len(A),300000):
            U=A[j:j+300000]
            x=U[:,0]
            for offset in (0,2):
                z=(((x+by-1)//by)|1)+offset
                y=x//z
                take=active[y] & (z*y==x)
                for x0,q in U[take].tolist():
                    z0=(((x0+by-1)//by)|1)+offset
                    assert x0%z0==0
                    y0=x0//z0
                    m=y0*y0+32*q*z0**4
                    assert m*y0**4==y0**6+32*q*x0**4
                    while (v:=gcd(m,y0))>1:m//=v
                    if powerful(m):recs.append((i,x0,q,y0**6))
                    count+=1
        print('multiples',i,count,flush=True)
        tot+=count
    print('total with y dividing x',tot,'powerful',len(recs))
    for r in sorted(recs):print('output',*r)
    return sorted(recs)
def compare():
    pred=sorted(tuple(map(int,r.split()[1:]))for r in Path('multiples.log').read_text().splitlines()if r.startswith('output'))
    got=[]; other=[]
    for line in Path('scan.log').read_text().splitlines():
        if line.startswith('window '):i=int(line.split()[1])
        if line.startswith('records '):
            for x,q,c in literal_eval(line.split(' ',5)[-1].rsplit(' ',1)[0]):
                y=isqrt(icbrt(c))
                assert y**6==c
                if x%y==0:got.append((i,x,q,c))
                else:other.append((i,x,q,c))
    assert sorted(got)==pred
    print('matched',len(pred),'records, all with y dividing x.')
    print('other',other)
if __name__=='__main__':
    import sys
    if '--compare' in sys.argv:compare()
    else:detect()
