"""Reconcile CPU domain files with CUDA logs, including both planted controls per run."""
from pathlib import Path
from collections import Counter
from hashlib import sha256
from subprocess import run,check_output
import sys,csv,gzip
assert __debug__
here=Path(__file__).resolve().parent
def verify(where,script,domains,a,b,signs):
    p=here/where
    log=(p/(script+'.log')).read_text().splitlines()
    assert log[0].split()[-2]==sha256((p/(script+'.py')).read_bytes()).hexdigest()
    assert 'fallback=false' in log[0] and log[-1].startswith('FINISHED ')
    assert not [v for v in log if v.startswith('record ')]
    inp=[t.split() for t in (p/domains).read_text().splitlines() if t.startswith('box ')]
    assert [(int(t[1]),int(t[2])) for t in inp]==[(i,s) for i in range(a,b) for s in signs]
    if where=='low':
        assert (p/domains).read_bytes()==(p/'prepare.log').read_bytes()
        for t in inp:
            del t[5:8]
    else:
        assert [t.split() for t in log if t.startswith('box ')]==inp
    jobs=[t.split() for t in log if t.startswith('domain ')]
    out=[t.split() for t in log if t.startswith('COMPLETE ')]
    assert len(jobs)==len(out)==2+len(inp)
    for j,s in enumerate((-1,1)):
        assert jobs[j][1:5]==['0',str(s),'48','144']
        assert out[j][1:4]==['0',str(s),'144'] and int(out[j][5])>=48
    by={}
    for d,x,y in zip(inp,jobs[2:],out[2:]):
        assert x[1:6]==d[1:6] and y[1:4]==[d[1],d[2],d[4]] and y[6]=='0'
        assert 0<=int(y[5])<=int(y[4])<=int(y[3])
        s=int(y[2]);t=by.setdefault(s,[0]*5)
        for i,m in enumerate([x[3]]+y[3:7]):t[i]+=int(m)
    if script=='pure':assert sum(int(r[6]) for r in inp)==3063
    for s,t in by.items():print(script,s,*t)
    return sum(t[1] for t in by.values())
def main():
    u=here/'upper'
    k=check_output([sys.executable,'-B','check.py'],cwd=u).decode()
    print(k,end='')
    total=int(k.strip().splitlines()[-1].split()[2])
    for t in [('low','grid','rows.log',81,85,(-1,1)),('middle','sweep','middle.log',85,93,(-1,1)),
              ('middle','reflect_gpu','reflected.log',93,100,(1,)),('pure','pure','tailrows.log',100,107,(1,))]:
        total+=verify(*t)
    print('GPU domain positions excluding controls',total)
if __name__=='__main__':main()
