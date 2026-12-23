"""Reconcile the explicit reference ledger with the annotated proof routes.
Run with Python 3.10+ in a V9 tree. This checks the records rather than proof validity.
"""
import csv
from graphlib import TopologicalSorter
from pathlib import Path
from collections import Counter, defaultdict
if not __debug__: raise RuntimeError("Keep assertions enabled")
root=Path(__file__).resolve().parents[1]
def read(s):
    with open(root/(s+'.tsv'),encoding='utf8') as f:return list(csv.DictReader(f,delimiter='\t'))
audit=read('Audit')
nodes={(x['Paper'],x['Label']):x for x in audit}
assert len(nodes)==len(audit)
for (p,label),row in nodes.items():
    path=next(root.glob(p+'_*.tex'))
    lines=path.read_text(encoding='utf8').splitlines()
    i=int(row['Line'])-1
    text='\n'.join(lines[i:]).split('\\end{'+row['Environment']+'}',1)[0]
    assert '\\label{'+label+'}' in text and '\\begin{'+row['Environment']+'}' in lines[i],(p,label)
def edges(name,left,right):
    return {(x['Paper'],x[left],x[right]) for x in read(name)}
links=edges('References','Source','Target')
nav=edges('Navigation','From','To')
assert nav<=links
steps=set()
for x in read("Main"):
    seq=x['Selected steps and inputs']
    if seq.startswith('Finite intervals'):continue
    for pair in seq.split(' | '):
        n,k=pair.split();p=x['Paper']
        assert nodes[p,k]['Number']==n
        steps.add((p,x['Label'],k))
deps=edges('Dependencies','Result','Cites or uses')
assert deps==(links-nav)|steps
for name,edgeset in [('explicit',links),('annotated',deps)]:
    g={k:set() for k in nodes}
    for p,k,t in sorted(edgeset):
        assert (p,t) in g
        g[p,k].add((p,t))
    order=list(TopologicalSorter(g).static_order())
    pos={x:i for i,x in enumerate(order)}
    assert all(pos[y]<pos[x] for x in g for y in g[x])
    print(name,len(g),'nodes',len(edgeset),'unique edges, acyclic')
print('hypotheses',sum(x['Environment']=='hyp' for x in audit),'headlines',len(read("Main")))
print('Excluded navigation links',len(nav))
