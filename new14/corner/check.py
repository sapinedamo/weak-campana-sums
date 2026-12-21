"""Compare stored host and device domains, positive controls, and final projection."""
from pathlib import Path
import hashlib,json,gzip,csv
assert __debug__
def sha(v):return hashlib.sha256(v).hexdigest()
def check():
    l=Path('corner.log').read_text().splitlines()
    assert l[0].split()[-2]==sha(Path('corner.py').read_bytes()) and 'fallback=false' in l[0]
    rec=json.loads(l[4].split(' ',3)[3].rsplit(' ',1)[0])
    assert rec['backend']=='cuda' and not rec['fallback'] and rec['version']=='2.0.0' and rec['hi']==150000
    assert l[2]=='rough 5789596 50859007'
    assert l[-1].startswith('FINISHED')
    a=[r.split() for r in Path('recount.log').read_text().splitlines() if 'sha256' in r]
    d=[r.split() for r in l if r.startswith('domain ') and r.split()[1]!='0']
    t=[r.split() for r in l if r.startswith('COMPLETE')]
    assert len(t)==5 and len(d)==len(a)==3
    assert all(r[1:5]==['0','1024','32','32'] and r[5]==sha(repr([(i,i)for i in range(32)]).encode()) for r in t[:2])
    for j,(r,k,q)in enumerate(zip(a,d,t[2:]),1):
        assert k[1]==q[1]==str(j) and [r[4],r[2],r[6],r[8]]==k[2:6] and q[2]==r[6] and q[4]=='0'
        print(r[0],q[2],q[3],q[4])
    assert sum(int(r[2])for r in t[2:])==51546871917
    b=gzip.decompress(Path('final.csv.gz').read_bytes())
    assert sha(b)=='b67cfcc4217077490eb1bb6f871207a3179a37c15779dee93e4b0e4f586febb1'
    rows=[tuple(map(int,r))for r in list(csv.reader(b.decode().splitlines()))[1:]]
    assert len(set(r[0]for r in rows))==len(rows)==103728
    for j,(n,u) in enumerate([(75985,31845),(76346,31838),(15835,8988)],2):
        A=[r for r in rows if r[j]]
        assert len(A)==n and sum(r[j]==1 for r in A)==u and all((r[0]**100)<1<<(11973 if j<4 else 10867) for r in A)
    print('Matched all controls, three input digests and the three candidate counts.')
check()
