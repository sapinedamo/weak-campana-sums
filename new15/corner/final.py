"""Apply all proved endpoint cuts to the simultaneous projection."""
from bounds import *
from pathlib import Path
import gzip,hashlib,csv
def threshold(k,d):
    h=119 if k==2 else 128
    a=0;b=15*65536
    while a+1<b:
        j=(a+b)//2
        if caps(k,j,d)[0]>=h:b=j
        else:a=j
    t=ceil(1000*(max(h,caps(k,b,d)[0])-F(b,65536)))
    l=0;r=1<<121
    while l+1<r:
        i=(l+r)//2
        if i**1000 < 1<<t:l=i
        else:r=i
    print('threshold',k,d,b,t,r)
    return r
cap=[[threshold(k,d) for d in (0,55)] for k in range(3)]
raw=gzip.decompress(Path('../seven/projected.csv.gz').read_bytes())
assert hashlib.sha256(raw).hexdigest()=='50201b631cbf05e750820560f7d5c3f5fbe8615b5227ea1ec716c53f48c97034'
out=[raw.decode().splitlines()[0]]
R=[]
for row in list(csv.reader(raw.decode().splitlines()))[1:]:
    C,w,*f=map(int,row)
    if C<1<<81:continue
    t=[v if C<cap[k][C%3==0] else 0 for k,v in enumerate(f)]
    assert t[2]<=t[1]
    if any(t):
        R.append((C,w,*t))
        out.append(','.join(map(str,R[-1])))
for i in (2,3,4):
    L=[r for r in R if r[i]]
    print('status',i,len(L),sum(r[i]==1 for r in L),sum(r[i]==2 for r in L),len(set(r[1]for r in L)),min(L)[0],max(L)[0])
assert sorted(set(r[0]for r in R))==[r[0]for r in R]
print('union intersection distinct_multipliers',len(R),sum(bool(r[2] and r[3]) for r in R),len(set(r[1]for r in R)))
v=('\n'.join(out)+'\n').encode()
print('sha256',hashlib.sha256(v).hexdigest())
Path('final.csv.gz').write_bytes(gzip.compress(v,mtime=0))
