from pathlib import Path
a=Path('audit.log').read_text().splitlines()
r=Path('run.log').read_text().splitlines()
assert a[0]=='independent C 218203'
assert r[0]=='rough 119684 control 51'
assert r[1]=='C 218203 jobs 1054'
assert len(a)==1055 and len(r)==1060
tot={}
for x,y in zip(a[1:],r[2:-4],strict=True):
    assert y.split()[:8]==x.split()
    m,e,i,q,t,n,b,z,h,g=map(int,y.split())
    assert 0<=g<=h<=z<=n*b
    s=tot.setdefault((m,e),[0,0,0])
    s[0]+=z;s[1]+=h;s[2]+=g
for row in r[-4:]:
    m,e,n,h,g=map(int,row.split()[1:])
    assert tot[m,e]==[n,h,g] and g==0
    print(m,e,n,h,g)
print('Total',*map(sum,zip(*tot.values())))
