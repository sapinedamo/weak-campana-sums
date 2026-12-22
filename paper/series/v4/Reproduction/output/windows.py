"""Generate both signs for 5 | J and 3 not dividing A at heights [144.06,148.242)."""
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
roots={j:floorroot2(j,256) for j in range(256*13,256*29)}
def first(H,X):
    l,r=0,1<<30
    while l+1<r:
        mid=(l+r)//2
        if (X*mid**5)**8<1<<H:l=mid
        else:r=mid
    assert (X*(r-1)**5)**8 < 1<<H <= (X*r**5)**8
    return r
for side in 'CA':
    rg=[k for k in pairs if k[0]==side and k[1]*k[2]%5 and k[1]*pow(k[2],-1,25)%25 in (1,7,18,24) and feasible(k,p,F('144.06'),F('148.242'),False)]
    assert len(rg)==(312 if side=='C' else 50)
    assert sum(bool(x%3) for _,x,y,*_ in rg)==(269 if side=='C' else 47)
    rg=sorted([v for v in rg if v[1]%3],key=lambda t:(t[2]%3!=0,t[2],-t[1]))
    for _,x,y,*_ in rg:
        assert x%2 and y%2 and x<2**63 and y<2**33 and x*y>1
        windows=bands(x,side=='A',p,roots,y)
        for i,row in enumerate(windows[:34]):
            interval=row[0]
            if interval:
                v0,v1=interval
                u0,u1=(first(j,x) for j in (1152+i,1153+i))
                assert 0<v0<=v1<2**28 and u0<=u1<2**30
                print(side,x,y,i,u0,u1,v0,v1)
