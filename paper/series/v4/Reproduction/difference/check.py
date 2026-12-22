"""Reconcile the two generators, two modular counts and device records. Does not re-run GPU arithmetic."""
from pathlib import Path
import sys,hashlib
assert __debug__
def rows(file):
    return [x.split() for x in Path(file).read_text().splitlines() if x.strip()]
def unique(xs):
    d={}
    for x in xs:
        k=tuple(map(int,x[:3]))
        assert k not in d
        d[k]=x
    return d
dom=unique(rows('domains.log'))
mask=unique(rows('masks.log'))
keys={(h,r,s) for h in range(97,106) for r,s in ((1,0),(3,0),(1,1))}
assert set(dom)==set(mask)==keys
def read(f):
    x=rows(f)
    assert x[-1][0]=='FINISHED' and sum(r[:3]==['prime','control','183072'] for r in x)==1
    assert ['rough','275481','2408993'] in x and not any(r[0]=='record' for r in x)
    a=unique(r[1:-1] for r in x if r[0]=='domain')
    b=unique(r[1:-2] for r in x if r[0]=='COMPLETE')
    assert set(a)==keys|{(0,1,0),(0,3,0)}==set(b)
    for k in keys:
        assert a[k]==dom[k][:6]+dom[k][8:]
        assert mask[k][:6]==dom[k][:6]
        assert int(a[k][3])*int(a[k][4])==int(mask[k][5])
        assert b[k][3:5]==mask[k][5:]
        assert int(b[k][4])>=int(b[k][5])>=int(b[k][6])>=int(b[k][7])==0
    for r,n in ((1,3765),(3,3740)):
        assert int(b[0,r,0][3])==61250 and int(b[0,r,0][7])==n
    return a,b
a,b=read('exhaustive4.log')
assert hashlib.sha256(Path('exhaust.py').read_bytes().replace(b'\r\n',b'\n')).hexdigest() in Path('exhaustive4.log').read_text().splitlines()[0]
if len(sys.argv)>1:
    assert (a,b)==read(sys.argv[1])
def summary(ks):
    return [sum(int(dom[k][i]) for k in ks) for i in (3,5,6,7)]+[sum(int(b[k][i]) for k in ks) for i in range(4,8)]
print('H C rectangle ordered cut mask hits powerful primitive')
for h in range(97,106):
    print(h,*summary([k for k in keys if k[0]==h]))
print('all',*summary(keys))
assert summary(keys)[:5]==[66836,2086428433509,2069305922018,1915690043056,727647182287]
assert sum(int(a[k][3]) for k in keys if k[2])==47760
# Compare the complete CPU replay in one group, including the ordered triples.
row=rows('sample.log')[-1]
k=(105,3,0)
assert row[:6]==dom[k][:6] and row[6]==dom[k][7]
assert row[8:]==b[k][6:8]+[b[k][9]]
assert hashlib.sha256(Path('exhaustive4.log').read_text().replace('\n','\r\n').encode()).hexdigest()=='4dfafaa8ad4c94c93e4d54ae1fdac5e071943d39ffa248ebe6da68a0c7f74da7'
