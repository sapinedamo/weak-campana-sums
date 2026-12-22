"""Outer windows for high v3(A), Y>1 using the additional dyadic estimate."""
import sys,csv,gzip
from pathlib import Path
sys.dont_write_bytecode=True
sys.path.insert(0,str(Path(sys.argv[1]).resolve()))
from refine import HERE,F,profiles
from tail import bands,floorroot2
assert __debug__
p=profiles()
V=[936962,744287,636586,659967,864228,634831,565890,869835,702451]
p=[(s,q,v,a,o,t) for v,(s,q,c,a,o,t) in zip(V,p)]
with open(sys.argv[2]) as f:
    r=csv.reader(f); next(r)
    pairs=[(s,int(x),int(y)) for s,x,y,m,n in r if int(x)%729==0 and int(y)>1]
assert len(pairs)==9 and all(s=='C' for s,x,y in pairs)
roots={j:floorroot2(j,256) for j in range(256*11,256*29)}
def first(H,X):
    l,r=0,1<<30
    while l+1<r:
        mid=(l+r)//2
        if (X*mid**5)**8<1<<H:l=mid
        else:r=mid
    assert (X*(r-1)**5)**8<1<<H<=(X*r**5)**8
    return r
for side,x,y in sorted(pairs,key=lambda a:a[2]):
    for i,row in enumerate(bands(x,False,p,roots,y)):
        if row[0]:
            v0,v1=row[0]
            u0,u1=(first(j,x) for j in (1152+i,1153+i))
            print(side,x,y,i,u0,u1,v0,v1)
