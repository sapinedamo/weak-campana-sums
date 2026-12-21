"""Check device versus CPU domains and the three flags, keeping controls separate."""
from pathlib import Path
import hashlib,json,gzip,csv,sys
assert __debug__
def sha(x):return hashlib.sha256(x).hexdigest()
l=Path(sys.argv[1] if len(sys.argv)>1 else 'bands.log').read_text().splitlines()
s=Path('bands.py').read_bytes()
assert l[0].split()[-2]==sha(s) and 'fallback=false' in l[0]
assert s.decode().split("cuts='''")[1].split("'''")[0]==Path('cuts.txt').read_text()
p=json.loads(l[4].split(' ',3)[3].rsplit(' ',1)[0])
assert p['version']=='2.0.0' and not p['fallback'] and p['backend']=='cuda' and p['hi']==150000
assert l[2]=='rough 5789596 50859007' and l[-1].startswith('FINISHED ')
assert [v.rsplit(' ',1)[0] for v in l[9:] if v.startswith(('domain ','BAND '))]==Path('recount.log').read_text().splitlines()
r=[v.split() for v in l if v.startswith('COMPLETE')]
assert all(t[1:5]==['0','1024','32','32'] and t[5]==sha(repr([(i,i)for i in range(32)]).encode()) for t in r[:2])
domains=[v.split() for v in l[9:] if v.startswith('domain ')]
bands=[v.split() for v in l if v.startswith('BAND ')]
assert len(bands)==26 and len(domains)==len(r)-2==104
for d,t in zip(domains,r[2:]):
    assert d[1]==t[1] and d[4]==t[2] and int(d[2])*int(d[3])==int(t[2]) and t[4]=='0'
tot=[0]*3
for k in range(3):
    b=[v for v in bands if int(v[2])==k]
    assert int(b[0][4])==[129125,129125,121000][k] and int(b[-1][3])==[128000,128000,119000][k]
    assert all(u[3]==v[4] for u,v in zip(b,b[1:]))
    t=[a for a in r[2:] if int(a[1])//10 in {int(z[1]) for z in b}]
    assert len(t)==4*len(b)
    x=sum(int(v[7])for v in b);y=sum(int(v[8])for v in b);z=sum(int(a[3])for a in t)
    assert y==sum(int(a[2])for a in t)
    print(k,len(b),x,y,z,0)
    tot=[a+b for a,b in zip(tot,[x,y,z])]
print('total',*tot,0)
v=gzip.decompress(Path('final.csv.gz').read_bytes())
assert sha(v)=='3c1346e224d848d1f206f542fb47a28ba39c7eeba00636fa73204be93f6795cd'
R=[list(map(int,r))for r in list(csv.reader(v.decode().splitlines()))[1:]]
assert len(set(t[0]for t in R))==len(R)==77318
assert all(t[0]>=2**81 and 0<=t[4]<=t[3]<=2 for t in R)
for i,(n,m) in enumerate([(55325,24683),(56789,24538),(10603,6707)],2):
    assert (sum(t[i]>0 for t in R),sum(t[i]==1 for t in R))==(n,m)
print('All device and host domains, controls and projection counts agree.')
