"""Independent counts of large odd endpoints, iterating y first."""
from pathlib import Path
from math import gcd,isqrt
import sys
assert __debug__
def cb(z):
    a=int(z**(1/3))
    while a**3>z:a-=1
    while (a+1)**3<=z:a+=1
    return a
def recount(d,g,h,k):
    assert d%2 and g==1
    M=(1<<h)-1
    B=cb(M+d)
    # sf[j] is the indicator for b=2j+1.
    sf=bytearray([1])*((B+1)//2)
    for p in range(3,isqrt(B)+1,2):
        q=p if d%p==0 else p*p
        sf[q//2::q]=bytes(len(range(q//2,len(sf),q)))
    total=sf.count(1,(k+1)//2)
    raw=passed=0
    classes=[sf[i::18] for i in range(18)]
    ends=[(k-2*j-1)//36+1 for j in range(18)]
    counts=[0]*18
    top=isqrt((M+d)//((k+1)**3))
    for y in range(top-(top%2==0),0,-2):
        bound=cb((M+d)//(y*y))
        if bound<=k:continue
        # The two possible signs differ in the endpoint bound by at most one b.
        bound2=cb((M-d)//(y*y))
        coprime=gcd(y,d)==1
        for j in range(18):
            b=2*j+1
            stop=(bound-b)//36+1
            counts[j]+=classes[j].count(1,ends[j],stop)
            ends[j]=stop
            raw+=counts[j]
            if not coprime:continue
            delta=d if (b+d)%4==0 else -d
            if d%3 and (b**3*y*y+delta)%9 not in (0,d%9,-d%9):continue
            passed+=counts[j]
            if delta>0:
                start=max(k+1,bound2+1)
                passed-=classes[j].count(1,(start-b+35)//36,stop)
    return (d,h,k,B,total,raw,passed)
rows={}
for line in Path('odd.txt').read_text().splitlines():
    result=recount(*map(int,line.split()))
    rows[result[0]]=result
    print(*result,flush=True)
if len(sys.argv)>1:
    tested=set()
    for line in Path(sys.argv[1]).read_text().splitlines():
        row=tuple(map(int,line.split()[:7]))
        assert row==rows[row[0]]
        tested.add(row[0])
    assert tested==set(rows)
