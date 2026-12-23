"""Check historical outputs or rerun one or both passes in a temporary directory."""
import argparse
import ast
import hashlib
from pathlib import Path
from math import gcd,isqrt
import re
import shutil
import subprocess
import sys
import tempfile

from e1_inputs import ROOT, expected

if not __debug__:
    raise RuntimeError("Run Python with assertions enabled")

CONTROL={(81,32,49),(14641,243,14884)}
CONTROL_LOW=(6489,35,2)
# Directory, C++ source, CUDA host, first log, second log and job numbers.
BATCHES=[
    ("r9","box","screen","low","gpu",[45,46,55]),
    ("r10","box","screen_fixed","low","gpu",[0,1,2,3]),
    ("r10/seven","box","screen","low","gpu",[7,8]),
    ("r11","box","screen","low","gpu",[0,1,2,3,5,6,7,8]),
    ("r11","extra","extra","low","gpu",[10,11]),
    ("r12","sweep","upper","low","run",[0,1,3,4,5,6]),
    ("r12","gaps","target","low2","run2",[13])
]

def verify_control():
    """Direct factorization and direct construction of the powerful outputs."""
    bound=2**33
    def values(k):
        # The largest possible prime factor is below 2^9.
        primes=[p for p in range(2,512) if all(p%d for d in range(2,isqrt(p)+1))]
        out=[1]
        for p in primes:
            part=p**k
            initial=len(out)
            while part<bound:
                out.extend(out[j]*part for j in range(initial) if out[j]*part<bound)
                part*=p
        assert len(out)==len(set(out))
        return out
    a,c=values(4),values(5)
    assert (len(a),len(c))==(1669,635)
    powerful=set()
    d=1
    while d**3<2*bound:
        t=d**3
        powerful.update(s*s*t for s in range(1,isqrt((2*bound-1)//t)+1))
        d+=1
    exact={(u,v,n) for u in a for v in c if gcd(u,v)==1
           for n in (u+v,abs(u-v)) if n in powerful}
    assert exact==CONTROL

def verify_tables():
    # Independently check the moduli on all unstripped outputs.
    for sub,cpp,_,_,_,_ in BATCHES:
        data=(ROOT/sub/(cpp+'.cpp')).read_text()
        text=re.search(r'moduli\[\]=[{]([0-9,]+)[}]',data)[1]
        m=list(map(int,text.split(',')))
        assert len(m)==19 and m[:8]==[p*p for p in (2,3,5,7,11,13,17,19)]
        for i,q in enumerate(m[8:]):
            residues={pow(j,2 if i<7 else 3,q) for j in range(q)}
            assert {0,1,2,3,5,q-1}<=residues

def read_low(data):
    rows={}
    for line in data.splitlines():
        if (m:=re.fullmatch(r'(?:job=(\d+) )?k=(\d+) l=(\d+) b=(\d+) #A=(\d+) #C=(\d+) pmax=(\d+) high_primes=(\d+)',line)):
            job=int(m[1] or m[2]+m[3])
            first=tuple(map(int,m.groups()[1:]))
            matches=set()
        if (m:=re.fullmatch(r'match (\d+) [+-] (\d+) J=(\d+) cutoff=5',line)):
            matches.add(tuple(map(int,m.groups())))
        if (m:=re.fullmatch(r'low=(\d+) low_roots=(\d+) low_hits=(\d+) secs=.+',line)):
            counts=tuple(map(int,m.groups()))
            assert job not in rows
            assert matches==(CONTROL if job in (45,0) else set())
            assert counts[0]>=counts[1]>=counts[2]==len(matches)
            if matches:assert counts==CONTROL_LOW
            rows[job]=first,counts
    return rows

def read_gpu(data):
    rows={}
    job=None
    for line in data.splitlines():
        if line.startswith('job '):
            job=int(line.split()[1])
        elif line.startswith('case '):
            case=tuple(map(int,line.split()[1:]))
            if job is None:job=case[0]*10+case[1]
            prev=(0,0,0,0)
        elif line.startswith(('prefix ','dense ')):
            v=tuple(map(int,line.split()[1:5]))
            assert prev[0]<v[0]<=case[-1] and all(x<=y for x,y in zip(prev,v))
            prev=v
        elif line.startswith('result '):
            m=line.split(maxsplit=9)
            assert tuple(map(int,m[1:4]))==case[:3]
            counts=tuple(map(int,m[4:9]))
            answers=ast.literal_eval(m[9].rsplit(' ',1)[0])
            assert set(answers)==(CONTROL if job in (45,0) else set())
            assert counts[0]>=counts[1]>=counts[2]>=counts[3]>=counts[4]==len(answers)
            assert all(x<=y for x,y in zip(prev[1:],counts))
            if answers:assert counts[:2]==(106042,23596) and counts[-2:]==(2,2)
            else:assert prev==(case[-1],*counts[:3]),(job,prev,counts)
            assert job not in rows
            rows[job]=case,counts
            job=None
    return rows

def shell(args, cwd):
    return subprocess.check_output(args,cwd=cwd,text=True)

def replay(args):
    verify_control()
    verify_tables()
    headers={}
    for line in (ROOT/'e1_inputs.log').read_text().splitlines()[1:-1]:
        name,a,c,n,p,sha=line.split()
        assert sha==expected(name)
        headers[name]=tuple(map(int,[a,c,p,n]))
    wanted=set(args.jobs)
    if args.controls:
        assert not wanted
        wanted={'9-45','10-0','11-0','12-0'}
    seen=set()
    for sub,cpp,host,low,high,keys in BATCHES:
        path=ROOT/sub
        jobs=[(key,sub.split('/')[0][1:]+'-'+str(key)) for key in keys]
        todo=[(key,name) for key,name in jobs if not wanted or name in wanted]
        if not todo:continue
        lo=read_low((path/(low+'.log')).read_text())
        hi=read_gpu((path/(high+'.log')).read_text())
        if sub=='r10/seven':
            assert lo==read_low((path/'independent-low.log').read_text())
        with tempfile.TemporaryDirectory() as d:
            if args.mode!='check':
                shutil.copyfile(path/'receipt.json',Path(d)/'receipt.json')
                shell([sys.executable,'-B',path/'portable.py'],d)
                subprocess.run(['g++','-O3','-march=native','-std=c++17','-fopenmp',path/(cpp+'.cpp'),'-lgmp','-o','box'],cwd=d,check=True)
            for key,name in todo:
                seen.add(name)
                control=key in (45,0)
                a,c,p,n=headers['control' if control else name]
                head,upp=hi[key]
                assert head[3:]==(a,c,n)
                if name=='12-0':
                    # The historical low log of this batch omits its control.
                    first,lowcounts=(*head[:3],a,c,p,n),CONTROL_LOW
                else:first,lowcounts=lo[key]
                assert first==(*head[:3],a,c,p,n)
                prefix='g' if sub=='r9' else 't'
                cargs=list(map(str,first[:3])) if sub=='r9' else [str(key)]
                if args.mode in ('low','both'):
                    got=read_low(shell(['./box',*cargs,'low'],d))[key]
                    assert got==(first,lowcounts)
                if args.mode in ('gpu','both','build'):
                    stream=Path(d)/(prefix+'_'+str(key)+'.bin')
                    shell(['./box',*cargs,stream],d)
                    h=hashlib.sha256()
                    with stream.open('rb') as f:
                        for data in iter(lambda:f.read(1<<20),b''):h.update(data)
                    assert h.hexdigest()==expected(name)
                    if args.mode!='build':
                        gpu=shell([sys.executable,'-B',path/(host+'.py'),prefix,','.join(cargs)],d)
                        assert read_gpu(gpu)[key]==(head,upp)
                    stream.unlink()
                print(name,*lowcounts,*upp,flush=True)
    assert (seen==wanted if wanted else len(seen)==26)
    print(args.mode,len(seen),'rows verified')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--mode',choices=['check','build','low','gpu','both'],default='check')
    p.add_argument('--controls',action='store_true')
    p.add_argument('jobs',nargs='*')
    replay(p.parse_args())
