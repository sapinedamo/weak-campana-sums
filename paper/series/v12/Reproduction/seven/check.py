"""Reconcile (2,4,7) revisits separately from the CPU replay. No CUDA starts here."""
from pathlib import Path
from hashlib import sha256
import json, sys, subprocess
from compact import make
if not __debug__:raise SystemExit('Enable assertions')
here=Path(__file__).resolve().parent
root=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else here.parents[4]
def digest(f):return sha256(f.read_bytes()).hexdigest()
def cpu(name):
    return subprocess.check_output([sys.executable,'-B',str(root/name)],cwd=root,text=True).strip().splitlines()
old=root/'new16'
assert cpu('new16/check_gpu.py')==(old/'gpu.log').read_text().splitlines()[:-2]
assert cpu('new17/lower/check.py')==(root/'new17/lower/check.log').read_text().splitlines()
assert (here/'prepare.log').read_bytes()==(old/'low/prepare.log').read_bytes()
def norm(path,program,finish=True,compact=False):
    raw=path.read_text().splitlines()
    assert raw[0].startswith("cuda b'") and 'fallback=false' in raw[0]
    want=sha256(make(program.read_bytes())).hexdigest() if compact else digest(program)
    assert raw[0].split()[-2]==want
    assert raw[-1].startswith('FINISHED ')==finish
    rows=[]
    for line in raw[1:]:
        p=line.split()
        if p[0]=='prime':
            assert p[:3]==['prime','control','13848']
            if p[3].startswith('{'):
                rec=json.loads(line.split(' ',3)[-1].rsplit(' ',1)[0])
                assert (rec['version'],rec['backend'],rec['fallback'],rec['lo'],rec['hi'])==('2.0.0','cuda',False,1,150000)
            else:assert p[3:-1]==['cuda','2.0.0','False']
            rows.append('prime control 13848 cuda 2.0.0')
        elif p[0]=='FINISHED':
            assert line==raw[-1] and float(p[1])>0
        elif p[0] in ('domain','COMPLETE','BAND','sieve','generator'):
            assert float(p[-1])>=0
            rows.append(' '.join(p[:-1]))
        else:
            assert p[0] in ('box','characters','rough',"b''"),line
            rows.append(line)
    return rows
def report(name,rows,upper=False):
    completed=[r.split() for r in rows if r.startswith('COMPLETE ') and r.split()[1]!='0']
    for r in completed:
        assert int(r[4 if upper else 6])==0 and len(bytes.fromhex(r[-1]))==32
    n=sum(int(r[2 if upper else 3]) for r in completed)
    print(name,'domains',len(completed),'tested',n,'primitive',0)
    return n
def same(name,folder):
    p=old/folder/name
    orig=norm(p.with_suffix('.log'),p.with_suffix('.py'))
    fresh=norm(here/(name+'.log'),p.with_suffix('.py'))
    assert orig==fresh,name
    return report(name,fresh)
p=old/'upper/bands.py'
baseline=norm(p.with_suffix('.log'),p)
first=norm(here/'bands.part.log',p,False)
second=norm(here/'tailbands.log',p)
# A memory interruption after two cells in band 7 left the first six bands complete.
# Keep the full rerun of band 7, discarding the duplicate cells from the first run.
a=next(i for i,v in enumerate(baseline) if v.startswith('domain 10 '))
b=next(i for i,v in enumerate(baseline) if v.startswith('domain 70 '))
assert first==baseline[:b+4] and first[-1].startswith('COMPLETE 71 ')
assert second==baseline[:a]+baseline[b:]
full=first[:b]+second[a:]
assert full==baseline
n=report('upper',full,True)
total=0
for name,folder in [('grid','low'),('reflect_gpu','middle'),('pure','pure'),('sweep','middle')]:
    total+=same(name,folder)
assert n==225600096016 and total+n==765348515415
print('combined',total+n,'includes',n,'upper screened out of',336618454865)
lower=root/'new17/lower'
def difference(oldname,newname,code,keys):
    program=lower/(code+'.py')
    master=norm(lower/(oldname+'.log'),program)
    fresh=norm(here/(newname+'.log'),program,newname!='otherpart',newname=='lastpure')
    if newname=='otherpart':
        # No result for group 112 from the interrupted process is used.
        assert fresh[-1].startswith('domain 112 ') and fresh[-1] in master
        assert fresh[-2].startswith('COMPLETE 111 ')
        fresh=fresh[:-1]
    def chunks(lines):
        ix=[i for i,x in enumerate(lines) if x.startswith('domain ') and x.split()[1]!='0']
        blocks={int(lines[i].split()[1]):lines[i:j] for i,j in zip(ix,ix[1:]+[len(lines)])}
        assert len(blocks)==len(ix)
        return lines[:ix[0]],blocks
    header,blocks=chunks(master)
    first,rerun=chunks(fresh)
    assert first==header and list(rerun)==keys
    assert all(rerun[k]==blocks[k] for k in keys)
    return report(newname,fresh)
ns=difference('special','special','scan',list(range(293,311))+list(range(193,215)))
np=difference('pure','oddpure','fast',list(range(93,101))+[118])
assert ns==46981398312+270537328701
nextra=difference('pure','otherpart','fast',list(range(101,112)))
nextra+=difference('pure','lastpure','fast',list(range(112,118)))
assert ns+np+nextra==3297710960676
def outcomes(names):
    rows=[r.split() for name in names for r in (here/(name+'.log')).read_text().splitlines() if r.startswith('COMPLETE ') and r.split()[1]!='0']
    return (len(rows),)+tuple(sum(int(row[k]) for row in rows) for k in (3,4,5,6))
rr=outcomes(['special','oddpure','otherpart','lastpure'])
assert rr==(66,3297710960676,1004728,82,0)
print('difference domains, positions, returns, powerful, primitive',*rr)
print('positions replayed, counting each recorded task once and excluding controls',total+n+ns+np+nextra)
