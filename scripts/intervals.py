"""Extract the 14-case comparison from the two TeX sources. Run from any directory."""
import re,csv
from pathlib import Path
root=Path(__file__).resolve().parents[1]
def table(v):
    s=(root/'paper'/('Weak_Campana_Sums_R%d.tex'%v)).read_text().split(r'\label{front13}',1)[1]
    b=s.split(r'With $S$\\\midrule',1)[1].split(r'\bottomrule',1)[0].strip().splitlines()
    assert len(b)==14
    out={}
    for row in b:
        signature,case,d,f=row.strip().split(r'\\')[0].replace('$','').replace(r'\varnothing','∅').replace(r'\ ',' ').split('&')
        if signature: sig=signature
        if f=='=':f=d
        for x in (d,f):assert x=='∅' or re.fullmatch(r'\[\d+,[0-9.]+\)',x)
        out[sig,case.replace('-','−')]=(d,f)
    return out
u=table(14);v=table(15)
assert list(u)==list(v) and len(u)==14
with (root/'data'/'intervals.csv').open('w',encoding='utf8',newline='') as t:
    w=csv.writer(t,lineterminator='\n')
    w.writerow(['signature','case','R14_without_S','R14_with_S','R15_without_S','R15_with_S'])
    for k in u:
        w.writerow([*k,*u[k],*v[k]])
        print('| '+' | '.join([*k,*u[k],*[('**'+y+'**' if x!=y else y)for x,y in zip(u[k],v[k])]])+' |')
