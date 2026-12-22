"""Check device logs, independent domain digests and all powerful records."""
from pathlib import Path
from collections import Counter
from hashlib import sha256
from math import gcd,prod
import json,sys
from sympy import factorint
assert __debug__
p=Path(__file__).resolve().parent
D={int(r[0]):r for r in map(str.split,(p/'recount.log').read_text().splitlines())}
L=(p/'sweep.log').read_text().splitlines()
assert 'fallback=false' in L[0] and sha256((p/'sweep.py').read_bytes()).hexdigest()==L[0].split()[-2]
rec=json.loads(L[4].split(' ',3)[3].rsplit(' ',1)[0])
assert rec['backend']=='cuda' and not rec['fallback'] and rec['version']=='2.0.0' and rec['hi']==2100000
from fractions import Fraction as F
assert 289559**6000 < 2**108861 < 289560**6000
assert 208000**6 < 2**106 and 289559**48<2**871
assert (1<<105)*1000>12*(1<<111)
x=F(12,1000)
lg=F((x.numerator**32768).bit_length()-(x.denominator**32768).bit_length()-1,32768)
assert F('3.7951')-F('.036509')*F(106)-F('1.036509')*lg <21*F('.31565')
assert 2100000>2**21 and F('1.60')*22<40 and 3**1600>2**2521
assert list(D)==[864,856,848] and sum(int(a[2]) for a in D.values())==24774
seen=set();records=Counter();comp=[];hashes=[];vals=Counter()
for line in L:
    if line.startswith('domain '):
        _,h,ny,nx,n,ha,_=line.split()
        if h=='0':continue
        a=D[int(h)]
        assert (ny,nx,n,ha)==(a[2],a[7],a[8],a[10])
        hashes.append(int(h))
    if line.startswith('record '):
        h,q,x,y,d=map(int,line.split()[1:])
        assert (q,x,y) not in seen and gcd(x,y)==d and d>1
        assert (1<<h)<=y**48<(1<<int(D[h][1]))
        seen.add((q,x,y))
        val=y**6-q*x**4
        assert 0<val<1<<110 and val%4==0
        f=factorint(val)
        assert prod(a**b for a,b in f.items())==val and min(f.values())>=2
        records[h]+=1;vals[d==y]+=1
    if line.startswith('COMPLETE '):
        h,n,nh,ng,np=map(int,line.split()[1:6])
        if h==0:
            assert (n,nh,ng,np)==(605,73,8,1)
            continue
        assert ng==records[h] and int(D[h][8])==n and np==0
        comp.append(h);print(h,n,nh,ng,np,flush=True)

assert comp==hashes==[864,856,848] and L[-1].startswith('FINISHED')
print('Independent input hashes checked',hashes)
print('Total positions',sum(int(a[8]) for a in D.values()))
print('Powerful records',len(seen),'including x divisible by y',vals[True])

