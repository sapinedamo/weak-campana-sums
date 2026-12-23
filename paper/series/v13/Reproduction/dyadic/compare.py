"""Compare all scientific fields with the two preceding device transcripts."""
from pathlib import Path
from hashlib import sha256
import json,sys
if not __debug__:raise RuntimeError('assertions required')
base=Path(__file__).resolve().parent
old=Path(sys.argv[1]) if len(sys.argv)>1 else base.parents[4]/'new14/biga'
def norm(line):
    k=line.split()[0]
    if k=='match':
        r=json.loads(line.split(' ',2)[-1].rsplit(' ',1)[0])
        assert r['backend']=='cuda' and r['fallback'] is False and r['hi']==18000
        del r['compute_ms']
        return line.split(' ',2)[:2],r
    if k in ('cuda','window','records','COMPLETE'):return line.rsplit(' ',1)[0]
    return line
for name,source,windows,expected in [('n9','grid',120,[10267780727,13092,46]),('m1213','other',224,[2993957223,2449,0])]:
    new=(base/(name+'.log')).read_text().splitlines()
    prior=(old/(source+'.log')).read_text().splitlines()
    assert len(new)==len(prior)==9+2*windows
    assert [norm(s) for s in new]==[norm(s) for s in prior]
    assert new[0].split()[-2]==sha256((old/(source+'.py')).read_bytes()).hexdigest()
    assert new[5].startswith('window -1 ') and int(new[6].split()[4])>0
    t=[0]*3
    for s,r in zip(new[8:-1:2],new[9:-1:2]):
        assert s.startswith('window ') and r.startswith('records ') and r.split()[4:6]==['0','[]']
        t[0]+=int(s.split()[4]);t[1]+=int(r.split()[1]);t[2]+=int(r.split()[3])
    assert t==expected==[int(n) for n in new[-1].split()[1:4]]
    print(name,windows,*t,'all windows and return digests matched')
assert (base/'plus.log').read_bytes()==(old/'plus.log').read_bytes()
assert (base/'plus.log').read_text().splitlines()[-1]=='total 40198285 primitive 0'
print('supplement',40198285,'joint total',10267780727+2993957223+40198285)
