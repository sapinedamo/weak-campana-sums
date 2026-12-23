"""Audit the six papers, computational records and selected exact tests.
Python 3.11+, numpy, sympy, and a GNU C++ compiler. No device jobs start here.
"""
from pathlib import Path
from hashlib import sha256
import csv, re, subprocess, sys, argparse, os
if not __debug__:raise RuntimeError('enable Python assertions')
here=Path(__file__).resolve().parent
rel=here.parent
args=argparse.ArgumentParser()
args.add_argument('--root',default=here.parents[3],type=Path)
args.add_argument('--witt',type=Path,help='Optional external checkout of revision 61a7dd962dd6')
args.add_argument('--full-host',action='store_true',help='Rebuild all (2,4,7) CPU domains and the independent nonprimitive search')
opt=args.parse_args()
root=opt.root.resolve()
series=root/'paper/series'
def sha(f):return sha256(f.read_bytes()).hexdigest()
def table(name):
    with (rel/(name+'.tsv')).open() as f:return list(csv.DictReader(f,delimiter='\t'))
def run(f,*flags,reference=None,wd=None):
    s=subprocess.check_output([sys.executable,'-B',str(f.resolve()),*map(str,flags)],cwd=wd or root,text=True)
    if reference:assert s.strip()==reference.read_text().strip(),f
    print('PASS',f.parent.name+'/'+f.name,flush=True)
    return s
manifest=rel/'SHA256SUMS'
if manifest.exists():
    for row in manifest.read_text().splitlines():
        h,name=row.split('  ',1)
        assert sha(rel/name)==h,name
    print('PASS manifest',flush=True)
statements=table('Audit')
main=table('Main')
assert [r for r in statements if r['Environment'].startswith('intro')]==main
assert [r for r in statements if r['Environment']=='hyp']==table('Assumptions')
idx={(r['Paper'],r['Label']):(r['Number'],r['Page']) for r in statements}
assert len(idx)==len(statements)==len(table('Review'))
assert len(main)==37 and len(table('Build'))==6
G={k:set() for k in idx}
edges=table('References')
for row in edges:
    p=row['Paper']
    a=(p,row['Source']);b=(p,row['Target'])
    assert b in G and b!=a
    G[a].add(b)
aug=table('Dependencies')
for row in aug:
    a=(row['Paper'],row['Label']);b=(row['Uses paper'],row['Uses label'])
    assert idx[a]==(row['Result'],row['Page']) and idx[b]==(row['Uses result'],row['Uses page'])
    if row['Role'] not in ('context','alternative'):G[a].add(b)
# Include the optional forward routes as well; context and motivation are not proof steps.
for row in aug:
    if row['Role']=='alternative':
        G[row['Paper'],row['Label']].add((row['Uses paper'],row['Uses label']))
def reach(k):
    seen=set()
    todo=[k]
    while todo:
        cur=todo.pop()
        for t in G[cur]-seen:
            seen.add(t);todo.append(t)
    return seen
assert ('V','frontb') not in reach(('V','fronta'))
assert ('II','fronte') not in reach(('V','fronta'))
assert ('II','frontb') not in reach(('V','fronta'))
assert not any(k[0]=='II' for k in reach(('III','fronth')))
while G:
    done={x for x,y in G.items() if not y}
    assert done,'cyclic references'
    G={x:y-done for x,y in G.items() if x not in done}
print('PASS graph',len(idx),'nodes',len(edges),'internal records',len(aug),'scope annotations',flush=True)
for d,name in [('profiles','admit'),('queues','check_invariants'),('gaps','verify'),('gaps','crosscheck'),('progressions','affine')]:
    run(here/d/(name+'.py'),reference=here/d/(name+'.log'))
run(here/'progressions/replay.py','--root',root)
if opt.witt:run(here/'witt/check.py',opt.witt.resolve(),reference=here/'witt/check.log')
run(here/'seven/host.py','--root',root, *(['--full'] if opt.full_host else []),reference=here/'seven/host.log')
run(here/'seven/blocks.py',root,reference=here/'seven/blocks.log')
run(here/'seven/check.py',root,reference=here/'seven/check.log')
for d,name in [('unit-gap','degree24'),('unit-gap','degree48'),('unit-gap','cutoffs'),('unit-gap','check_records'),('paper/series/v8/Reproduction/III','order_density'),('paper/series/v8/Reproduction/III','signed_orders')]:
    run(root/d/(name+'.py'),reference=here/'gaps'/(name+'.log'),wd=root/d)
def noncube_rows(path):
    return [tuple(map(int,m)) for m in re.findall(r'bits \[(\d+),(\d+)\) noncubes tested=(\d+) signs=(\d+) after=(\d+) coprime=(\d+) hits=(\d+)',path.read_text())]
l=[]
for f in ['first','middle','last']:
    m=noncube_rows(here/'gaps'/(f+'.log'))
    assert len(m)==1
    l.append(m[0])
assert [(a,b,n) for a,b,n,*_ in l]==[(0,81,483942057),(81,84,486210855),(84,88,1480732302)]
assert all(t==2*n and 0<c<=z<t and h==0 for a,b,n,t,z,c,h in l)
assert sum(t for a,b,n,t,*_ in l)==4901770428
prior=root/'unit-gap/records'
u,v=noncube_rows(prior/'audit.log')[-2:]
assert (u[:2],v[:2])==((0,83),(83,84))
assert all(l[0][k]+l[1][k]==u[k]+v[k] for k in (2,3,4,6))
assert l[-1]==noncube_rows(prior/'upper.log')[0]
assert sum(x[2] for x in l)==2450885214
print('PASS noncube bands, alternate split and coverage',flush=True)
base=series/'v10/Reproduction'
for f in [base/'fifth/verify.py',base/'witt/signed_witt_v6.py',series/'Reproduction/Progressions/earlier/gains.py']:
    run(f,reference=f.with_suffix('.log'))
gpu=series/'v6/Reproduction/gpu'
def complete(f):return [x.split()[:-1] for x in f.read_text().splitlines() if x.startswith('complete ')]
f=base/'fifth/fifth_gpu.log'
assert sha256((gpu/'fifth.py').read_bytes().replace(b'\r\n',b'\n')).hexdigest() in f.read_text().splitlines()[0]
a=complete(f)
assert len(a)==3 and a==complete(gpu/'fifth.log') and list(map(int,a[-1][1:9]))==[24,16091,179066769394,53137684274,125929085120,891652,757618,0]
print('PASS fifth power transcript and controls',flush=True)
run(series/'v11/Reproduction/check.py')
print('PASS. No global comparison or fresh device execution is certified by this checker.')
