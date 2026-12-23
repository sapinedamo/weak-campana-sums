"""Recheck the equality case and its two coefficient domains."""
import sys
from pathlib import Path
assert __debug__
assert sys.argv[1:]==[]
from audit import row,lines,pairs,tail
data=lines('eq.log')
assert data[0]=='HIT 24 1 1 1 5 1'
assert [r for r in lines('extend.log') if r.startswith('d 24 ')]==[
 'd 24 g 1 H 72 upper on log2(u) 7119199 in 1e-5',
 'd 24 g 4 H 50 upper on log2(u) 4935159 in 1e-5']
assert lines('extend.log')[:-2]==lines('bounds.log')
assert lines('extend.py')==[line.replace('range(1,24)','range(1,25)') for line in lines('bounds.py')]
assert lines('eq.cpp')==[line.replace('assert(d==24?hits>0:hits==0);','assert(d==24||hits==0);') for line in lines('pairs.cpp')]
records=iter(lines('eq_tail.log'))
for g,h,k,rec in zip([1,4],[72,64],[65536,8192],data[1:],strict=True):
    r=row(rec)
    assert (r['d'],r['g'],r['H'],r['K'],r['hits'])==(24,g,h,k,int(g==1))
    assert pairs(24,g,k)==r['pairs']
    for f in ([1] if g==1 else [1,2]):
        a=row(next(records))
        assert (a['d'],a['g'],a['H'],a['K'],a['f'],a['hits'])==(24,g,h,k,f,0)
        assert tail(24,g,h,k,f)==tuple(a[c] for c in ('b','y','first','other'))
        print(g,h,k,f,r['pairs'],a['first']+a['other'])
assert not list(records)
assert 1+24==5**2 and 1+2*24==7**2
