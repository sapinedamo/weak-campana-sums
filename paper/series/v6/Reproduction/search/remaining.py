"""Export the residual necessary conditions after a successful replay of check.py."""
import csv
from pathlib import Path
from collections import Counter
from math import gcd
assert __debug__
removed=set()
for k in ('tail','mixed','multiple','higher'):
    for r in Path(k+'.out').read_text().splitlines():
        s,x,y,*v=r.split()
        assert int(v[-1])==0
        removed.add((s,int(x),int(y)))
assert len(removed)==585
with open('newremaining.csv') as f:
    c=csv.reader(f)
    next(c)
    pairs={(s,int(x),int(y)) for s,x,y,*_ in c if int(x)%729}
assert removed<=pairs and len(pairs)==2365
keep=pairs-removed
def prime(p):
    return p>=2 and all(p%d for d in range(2,p) if d*d<=p)
P={p**6:p for p in range(2,480) if prime(p)}
Y={1}|{3**e for e in range(6,12)}|{5**e for e in range(5,9)}|{7**6}
assert {y for s,x,y in keep}==Y
counts=Counter()
out=[]
for s,x,y in sorted(keep):
    assert x*y>1 and gcd(x,y)==1 and s in ('A','C')
    if x==1:
        assert y not in (5**5,3**10)
    if min(x,y)>1: assert x in P
    counts[(s,x>1,y>1)]+=1
    out.append([s,x,y,P.get(x,'')])
assert counts=={('A',True,False):230,('C',True,False):855,('A',False,True):9,
                ('C',False,True):9,('A',True,True):126,('C',True,True):551}
with open('residual.csv','w') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['even_input','X','Y','p_if_X_is_a_prime_sixth_power'])
    w.writerows(out)
