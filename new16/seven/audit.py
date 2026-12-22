"""Check the projection contract independently of the numerical bounds."""
from pathlib import Path
import gzip,hashlib
base=Path(__file__).resolve().parent
def read(p):
    raw=gzip.decompress(p.read_bytes())
    lines=raw.decode().splitlines()
    assert lines[0]=='C,w,difference,sum,sum_with_S'
    rows={}
    for line in lines[1:]:
        c,w,*f=map(int,line.split(','))
        assert c not in rows and len(f)==3 and 0<=min(f)<=2 and 1<=max(f)<=2 and f[2]<=f[1]
        rows[c]=(w,*f)
    assert list(rows)==sorted(rows.keys())
    print(p.name,len(rows),hashlib.sha256(raw).hexdigest())
    return rows
src=read(base.parents[1]/'new15/corner/final.csv.gz')
dst=read(base/'projected.csv.gz')
assert all(src[c][0]==r[0] and all(t<=s for t,s in zip(r,src[c])) for c,r in dst.items())
for i in range(1,4):
    print(i,'dropped',sum(bool(r[i]) and not dst.get(c,(0,)*4)[i] for c,r in src.items()),'downgraded',sum(src[c][i]==2 and r[i]==1 for c,r in dst.items()))
