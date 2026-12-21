"""Reconcile the 34 boxes with the exact work list and check the mask rule."""
from pathlib import Path
from math import gcd
from collections import Counter
import hashlib,sys
assert __debug__
a=Path('rows.txt').read_bytes()
assert hashlib.sha256(a).hexdigest()=='06f15e2e0ea98e2c51fbfe39be4c36d19f7a5bfc374ec2835bc853abdc5c538e'
n=Counter();length=Counter();terms={}
for v in a.splitlines():
    b,s,C,W,l,h=map(int,v.split())
    assert 2**85<=W*l**4 and W*(h-1)**4+C<1<<99
    assert b==C.bit_length()<=81 and gcd(C,W)==1 and not (W+s*C)%4
    n[b,s]+=1;length[b,s]+=h-l
    assert (C,W,s) not in terms
    terms[C,W,s]=(l,h)
assert len(n)==34 and len(terms)==102345 and sum(length.values())==17263100026
for p in [3,5,7,11,13,17,19,23,29,31]:
    q=p*p
    for s in (-1,1):
        for C,W in [(1,1),(5,3),(p,1),(1,p),(13,19)]:
            shared=(W*C)%p==0
            bad=[0] if shared else [i for i in range(1,p) if (W*i**4+s*C)%p==0]
            ix={(j+(q if not j%2 else 0))//2 for i in bad for j in range(i,q,p)
                if shared or (W*j**4+s*C)%q}
            assert ix=={t for t in range(q) if ((2*t+1)%p==0 if shared else
                (W*(2*t+1)**4+s*C)%p==0 and (W*(2*t+1)**4+s*C)%q!=0)}
log=Path(sys.argv[1] if len(sys.argv)>1 else 'bottom.log').read_text().splitlines()
assert log[0]=='Small factors 90557'
seen=set();hits=Counter();out={s:[0]*4 for s in (-1,1)}
for v in log[1:-1]:
    if v.startswith('hit '):
        _,b,s,C,W,x,g=map(int,('0 '+v[4:]).split())
        assert g==gcd(C,W*x**4)>1 and terms[C,W,s][0]<=x<terms[C,W,s][1]
        hits[b,s]+=1
    else:
        assert v.startswith('box ')
        b,s,r,t,x,y,z=map(int,v.split()[1:])
        assert (b,s) not in seen and r==n[b,s] and t==length[b,s] and 0<x<=t and y==hits[b,s] and z==0
        seen.add((b,s));out[s]=[i+j for i,j in zip(out[s],[r,t,x,y])]
assert seen==set(n) and log[-1]=='total %d primitive 0'%sum(v[2]for v in out.values())
for s,v in out.items(): print(s,*v,0)
print(log[-1])
