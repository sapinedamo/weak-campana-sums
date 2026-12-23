"""Check the released transcripts, index and within-manuscript links. Python 3.10+."""
import csv, hashlib, subprocess, sys
from pathlib import Path
if not __debug__:
    raise SystemExit("Enable assertions")
here=Path(__file__).resolve().parent
release=here.parent
root=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else release.parents[2]
for line in (release/'SHA256SUMS').read_text().splitlines():
    a,name=line.split('  ',1)
    assert hashlib.sha256((release/name).read_bytes()).hexdigest()==a,name
def tsv(name):
    with (release/name).open() as f:
        return list(csv.DictReader(f,delimiter='\t'))
rows=tsv('Audit.tsv')
graph={(x['Paper'],x['Label']):set() for x in rows}
assert len(rows)==len(graph)==251
assert [x for x in rows if x['Environment']=='hyp']==tsv('Assumptions.tsv')
assert [x for x in rows if x['Environment'].startswith('intro')]==tsv('Main.tsv')
for e in tsv('References.tsv'):
    graph[e['Paper'],e['Source']].add((e['Paper'],e['Target']))
while graph:
    done={x for x,y in graph.items() if not y}
    assert done, graph
    graph={x:y-done for x,y in graph.items() if x not in done}
print('PASS index and explicit internal graph',len(rows),flush=True)
subprocess.run([sys.executable,'-B',str(here/'paired/compare.py')],check=True)
gpu=root/'paper/series/v6/Reproduction/gpu'
def completed(file):
    return [line.split()[:-1] for line in file.read_text().splitlines() if line.startswith('complete ')]
f=here/'fifth/fifth_gpu.log'
assert hashlib.sha256((gpu/'fifth.py').read_bytes().replace(b'\r\n',b'\n')).hexdigest() in f.read_text().splitlines()[0]
results=completed(f)
assert len(results)==3 and results==completed(gpu/'fifth.log')
assert results[-1][1:9]==list(map(str,[24,16091,179066769394,53137684274,125929085120,891652,757618,0]))
lines=[r.split() for r in (here/'fifth/smallq29.log').read_text().splitlines() if r.startswith('q ')]
assert [int(t[1]) for t in lines]==[11,31,41,61,71,101,131,151,181,191]
assert all(t[7]=='0' for t in lines)
assert [sum(int(t[j]) for t in lines) for j in (3,5)]==[95604241008,2061910]
print('PASS signed fifth-power transcripts and ten small squarefree parts')
w=(here/'five/windows.log').read_text().splitlines()
assert sum(line.startswith('matched ') for line in w)==76
assert 'all factors windows signed values survivors gmp squares 15796 37168014 204391873736951 250722600 17 0' in w
print('PASS window records only. Signed positions were not replayed by this check.')
