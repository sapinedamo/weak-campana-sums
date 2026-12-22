"""Recreate the ordered GPU inputs independently. Use --domain for the first pass."""
from pathlib import Path
from hashlib import sha256
from sympy import primerange, factorint
from math import gcd,isqrt,prod
import numpy as np
from collections import Counter
import sys
assert __debug__
p=Path(__file__).resolve().parent
rect=[tuple(map(int,l.split())) for l in (p/'wide.txt').read_text().splitlines()]
assert [(k,h) for k,h,*_ in rect]==[(1,i) for i in range(11400,11515)]+[(2,i) for i in range(12100,12153)]
def rebuild(a,b):
    # Enumerate only odd bases. Mark the odd multiples of prime squares.
    a|=1
    ok=np.ones((b-a+1)//2,dtype=bool)
    for q in [3]+[r*r for r in primerange(5,isqrt(b)+1)]:
        ok[((-a*(q+1)//2)%q)::q]=False
    return (a+2*np.flatnonzero(ok)).astype('<u4')
if '--domain' in sys.argv:
    totals=Counter()
    for k,h,i,x,X,y,Y in rect:
        a,b=rebuild(x,X),rebuild(y,Y)
        n=len(a)*len(b)
        totals[k]+=n
        print(k,h,len(a),len(b),n,sha256(a.tobytes()+b.tobytes()).hexdigest())
    print('totals',totals[1],totals[2])
    sys.exit()
dom=(p/'domain.log').read_text().splitlines()
lines=(p/'even.log').read_text().splitlines()
assert 'fallback=false' in lines[0] and lines[0].split()[-2]==sha256((p/'even.py').read_bytes()).hexdigest()
assert lines[2]=='rough 2521580 22137667' and lines[-1].startswith('FINISHED 168 ')
seen=[];hits=Counter();good=Counter();cnt=Counter();boxes=Counter();records=set();controls=[]
for l in lines:
    if l.startswith('record '):
        k,h,x,y=map(int,l.split()[1:])
        assert gcd(x,y)>1 and (k,x,y) not in records
        records.add((k,x,y))
        d=32*x**4-y**6 if k==1 else x**4-128*y**6
        assert 0<d<2**122
        f=factorint(d)
        assert min(f.values())>=2 and prod(u**e for u,e in f.items())==d
        good[k,h]+=1
    if not l.startswith('box '):continue
    _,k,h,nx,ny,N,T,P,digest,hitsha,elapsed=l.split()
    if h=='0':
        assert (nx,ny,N)==('41','4','164') and int(P)>=41
        controls.append(int(k));print('Control',k,N,T,P)
        continue
    seen.append(' '.join((k,h,nx,ny,N,digest)))
    k,h=int(k),int(h)
    boxes[k]+=1;hits[k]+=int(T);cnt[k]+=int(N)
    assert good[k,h]==int(P) and len(hitsha)==64
assert controls==[1,2] and seen[::-1]==dom[:-1] and dom[-1]==f'totals {cnt[1]} {cnt[2]}'
for k in [1,2]:
    print(k,boxes[k],cnt[k],hits[k],sum(good[i] for i in good if i[0]==k))
print('Checked all input digests and powerful records.')
