"""Emit rationally rounded eighth-bit windows for the joint branch of M 171.6.
Use python3 signed_windows.py /path/to/new18/five > windows.txt ."""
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
roots={j:floorroot2(j,256) for j in range(256*16,256*29)}
def first(H,X):
    # Ceil of (2^(H/8)/X)^(1/5)
    l,r=0,1<<30
    while l+1<r:
        mid=(l+r)//2
        if (X*mid**5)**8<1<<H:l=mid
        else:r=mid
    assert (X*(r-1)**5)**8 < 1<<H <= (X*r**5)**8
    return r
for side in 'CA':
    rg=[k for k in pairs if k[0]==side and k[1]*k[2]%5 and k[1]*pow(k[2],-1,25)%25 in (1,7,18,24) and feasible(k,p,F('144.06'),F('148.242'),True)]
    assert len(rg)==(135 if side=='C' else 23)
    rg=[k for k in rg if side=='A' or k[1]%3==0]+[k for k in rg if side=='C' and k[1]%3!=0]
    assert len(rg)==(135 if side=='C' else 23)
    for _,x,y,*_ in rg:
        assert y==1 or (x==1 and y in [7**e for e in range(6,10)])
        assert y%3==1 and (side=='C' or y%8==1) and x%2==1 and x<2**63
        windows=bands(x,side=='A',p,roots,y)
        for i,row in enumerate(windows[:34]):
            interval=row[int(x%3!=0)]
            if interval:
                v0,v1=interval
                u0,u1=(first(j,x) for j in (1152+i,1153+i))
                assert 0<v0<=v1<2**28 and u0<=u1<2**30
                print(side,x,y,i,u0,u1,v0,v1)
