"""Count admissible positions independently via x classes modulo 594."""
from math import gcd,isqrt
from collections import Counter
from pathlib import Path
import sys
assert __debug__
A=594
classes = [x for x in range(A) if gcd(x,66)==1 and x%9 in (2,7)]
assert len(classes)==60
def positions(row):
    i,_,_,lo,hi,l,h=row
    n=Counter()
    for z in range(l,h):
        if gcd(z,66)==1 and not any(z%(d*d)==0 for d in range(2,isqrt(z)+1)):
            n[11**7*z**6%27]+=1
    total=0
    nx=0
    for x in classes:
        count=(hi-1-x)//A-(lo-1-x)//A
        nx+=count
        total+=count*(n[-x**4%27]+n[(9-x**4)%27])
    return i,sum(n.values()),nx,total,0
def reference():
    return [positions(list(map(int,row.split()))) for row in Path('grid.txt').read_text().splitlines()]
if __name__=='__main__':
    rows=reference()
    assert [r[0] for r in rows]==list(range(16280,16384))
    full=[]
    for path in sys.argv[1:]:
        data=Path(path).read_text().splitlines()
        assert data[0]=='cutoff 139 candidates 1432732'
        cur=[tuple(map(int,s.split())) for s in data[1:-1]]
        assert data[-1]==f'total {sum(v[3] for v in cur)} 0'
        full.extend(cur)
    assert sorted(full)==rows
    print(data[0])
    for r in rows:print(*r)
    print('total',sum(r[3] for r in rows),0)
