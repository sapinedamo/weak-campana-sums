"""Emit outward-rounded signed windows in the branch 3 | J, 5 not dividing J."""
import sys,csv,gzip
from pathlib import Path
sys.dont_write_bytecode=True
sys.path.insert(0,str(Path(sys.argv[1]).resolve()))
from refine import HERE,F,profiles,feasible
from tail import bands,floorroot2
assert __debug__
p=profiles()
with gzip.open(HERE/'remaining.csv.gz','rt') as f:
    r=csv.reader(f);next(r)
    pairs=[(s,*map(int,k)) for s,*k in r]
roots={j:floorroot2(j,256) for j in range(256*11,256*29)}
def first(H,X):
    l,r=0,1<<30
    while l+1<r:
        mid=(l+r)//2
        if (X*mid**5)**8<1<<H:l=mid
        else:r=mid
    assert (X*(r-1)**5)**8 < 1<<H <= (X*r**5)**8
    return r
for side in 'CA':
    rg=[k for k in pairs if k[0]==side and k[1]*k[2]%3]
    assert len(rg)==(1508 if side=='C' else 282)
    rg=sorted(rg,key=lambda t:(t[2]%5==0,t[2],-t[1]))
    for _,x,y,*_ in rg:
        assert x%2 and y%2 and x<2**63 and y<2**35 and x*y>1 and (x%5 or y%5)
        windows=bands(x,side=='A',p,roots,y)
        assert len(windows)==42
        for i,row in enumerate(windows):
            interval=row[0]
            if interval:
                v0,v1=interval
                u0,u1=(first(j,x) for j in (1152+i,1153+i))
                assert 0<v0<=v1<2**28 and u0<=u1<2**30
                print(side,x,y,i,u0,u1,v0,v1)
