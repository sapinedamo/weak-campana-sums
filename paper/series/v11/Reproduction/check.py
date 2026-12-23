"""Check internal references, fixed outputs and CPU arithmetic without a GPU."""
from pathlib import Path
from hashlib import sha256
import csv, json, sys, subprocess
if not __debug__:raise RuntimeError("enable assertions")
here=Path(__file__).resolve().parent
folder=here.parent
root=here.parents[3]
def sha(p):return sha256(p.read_bytes()).hexdigest()
if (folder/'SHA256SUMS').exists():
    for l in (folder/'SHA256SUMS').read_text().splitlines():
        h,f=l.split('  ',1)
        assert sha(folder/f)==h,f
    print('PASS file digests')
if (folder/'Audit.tsv').exists():
    def rows(name):
        with (folder/name).open() as stream:return list(csv.DictReader(stream,delimiter='\t'))
    statements=rows('Audit.tsv')
    nodes={(r['Paper'],r['Label']):set() for r in statements}
    assert len(nodes)==len(statements)
    for row in rows('References.tsv'):
        p=row['Paper']
        assert (p,row['Target']) in nodes
        nodes[p,row['Source']].add((p,row['Target']))
    while nodes:
        free={x for x,y in nodes.items() if not y}
        assert free
        nodes={x:y-free for x,y in nodes.items() if x not in free}
    print('PASS listed internal graph',len(statements))
for run,old,counts in [('difference','seven/diff',[266942043851,153847,202]),('sum','sevenplus/sum7',[267837593011,157674,111])]:
    data=(here/'sevenparity'/(run+'.log')).read_text().splitlines()
    original=(root/'new14'/(old+'.log')).read_text().splitlines()
    assert len(data)==len(original)==425
    assert sha(root/'new14'/(old+'.py'))==data[0].split()[-2]
    msg=json.loads(data[1].split(' ',2)[2].rsplit(' ',1)[0])
    assert msg['backend']=='cuda' and msg['fallback'] is False
    assert all(a.rsplit(' ',1)[0]==b.rsplit(' ',1)[0] for a,b in zip(data[2:],original[2:]))
    totals=[0,0,0]
    for k in range(208):
        a=data[8+2*k].split();b=data[9+2*k].split()
        assert a[0]=='window' and int(a[1])==680+k
        assert b[0]=='records' and b[4:6]==['0','[]']
        assert len(a[5])==len(b[2])==64
        for j,w in enumerate([a[4],b[1],b[3]]):totals[j]+=int(w)
    assert counts==totals==list(map(int,data[-1].split()[1:4]))
    print('PASS',run,totals)
for script,log in [('boxes/check','boxes/check'),('boxes/charges','boxes/charges'),('boxes/domains','boxes/domains'),('dihedral/reciprocal','dihedral/reciprocal'),('dihedral/check_profiles','dihedral/check_profiles'),('six/six_rows','six/six_rows'),('orientation/verify','orientation/verify'),('../../v10/Reproduction/witt/signed_witt_v6','../../v10/Reproduction/witt/signed_witt_v6')]:
    dest=here/(script+'.py')
    val=subprocess.check_output([sys.executable,'-B',str(dest)],cwd=root,text=True)
    assert val.strip()==(here/(log+'.log')).read_text().strip(),script
    print('PASS',script,flush=True)
subprocess.run([sys.executable,'-B',str(here/'sevenparity/audit.py'),str(here/'sevenparity/even.log')],cwd=root,check=True)
