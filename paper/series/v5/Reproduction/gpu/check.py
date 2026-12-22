"""Independently reconstruct every ordered input, count and reported powerful output."""
import sys
from pathlib import Path
from hashlib import sha256
from collections import Counter
from math import gcd,isqrt,prod
from sympy import primerange,factorint
import numpy as np
assert __debug__
def bases(x,X,allow):
    a=x|1
    ok=np.ones((X-a+1)//2,dtype=bool)
    moduli=([9] if allow else [3])+[p*p for p in primerange(5,isqrt(X)+1)]
    for n in moduli:
        ok[(-a*pow(2,-1,n))%n::n]=False
    return (a+2*np.flatnonzero(ok)).astype('<u4')

# Rebuild by products instead of deleting multiples of forbidden primes.
bound=19271960
assert bound**5<1<<121<=(bound+1)**5
s=np.ones(bound+1,dtype=bool)
for p in range(2,isqrt(bound)+1):
    if s[p]:s[p*p::p]=False
ps=np.flatnonzero(s)[2:]
ps=ps[(ps>127)&((ps%8==1)|(ps%8==7))]
possible={1}
def extend(n,i):
    while i<len(ps):
        q=n*int(ps[i])
        if q>bound:break
        possible.add(q)
        if int(ps[i])*q<=bound:extend(q,i)
        i+=1
extend(1,0)
assert (len(possible),max(possible))==(839131,19271951)
print('split products',len(possible),max(possible))
del possible
source=sha256(Path('split5.py').read_bytes().replace(b'\r\n',b'\n')).hexdigest()
rects={'last':[(2,i) for i in reversed(range(11834,11859))],'even1':[(1,i) for i in reversed(range(11218,11400))],
       'even2':[(2,i) for i in reversed(range(11954,12100))],
       'extension':[(1,i) for i in reversed(range(11094,11218))]+[(2,i) for i in reversed(range(11859,11954))]}
totals=Counter()
for name in (sys.argv[1:] or list(rects)):
    rows=[list(map(int,l.split())) for l in Path(name+'.txt').read_text().splitlines()]
    lines=Path(name+'.log').read_text().splitlines()
    assert lines[0].split()[-2]==source and 'fallback=false' in lines[0]
    assert 'primes 1228861 cuda 2.0.0 ' in lines[2] and lines[3]=='rough 839131 19271951'
    assert lines[-1].split()[:2]==['FINISHED',str(len(rows))]
    assert [(k,h) for k,h,*_ in rows]==rects[name]
    boxes=[l.split() for l in lines if l.startswith('box ')]
    assert [z[1:7] for z in boxes[:2]]==[['1','0','41','4','164','80'],['2','0','41','4','164','97']]
    assert [z[7] for z in boxes[:2]]==['41','43'] and len(boxes)==2+len(rows)
    saved=Counter()
    seen=set()
    for l in lines:
        if l.startswith('record '):
            k,h,x,y=map(int,l.split()[1:])
            assert gcd(x,y)>1 and (k,x,y) not in seen
            seen.add((k,x,y))
            val=32*x**4-y**6 if k==1 else x**4-128*y**6
            fac=factorint(val)
            assert 0<val<1<<121 and min(fac.values())>=2 and prod(p**e for p,e in fac.items())==val
            saved[k,h]+=1
    for (k,h,i,j,x,X,y,Y),z in zip(rows,boxes[2:]):
        a,b=bases(x,X,k==1 and h<11338),bases(y,Y,False)
        assert list(map(int,z[1:6]))==[k,h,len(a),len(b),len(a)*len(b)]
        assert z[8]==sha256(a.tobytes()+b.tobytes()).hexdigest()
        assert saved[k,h]==int(z[7]) and len(bytes.fromhex(z[9]))==32
        for r,v in enumerate([1,*map(int,z[5:8])]):totals[k,r]+=v
    print(name,len(rows),'input digests and records checked',flush=True)
for k in [1,2]:
    print(k,*(totals[k,r] for r in range(4)))
