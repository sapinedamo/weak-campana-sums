"""Verify cutoffs with rational arithmetic and read the archived counters."""
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
assert __debug__
root=Path(__file__).resolve().parent
@lru_cache(None)
def log2(p):
    d=65536
    return F((p**d).bit_length()-1,d)
def price(p,e):
    w='.068' if (p,e)==(3,6) else '.02254' if e==6 else '.03599'
    return F(w)*e*log2(p)
K=F('27.114362')
s=F('.126446215')
assert F('.12644')<s and K<F('27.11437')
def budget(H):
    return K-s*(2*F(H)-F('2.585'))
assert 6**200<2**517 and F('5.82')**2-6*F('5.82')+1<0
first=sum(price(p,e) for p,e in [(5,6),(7,6),(3,7),(11,6),(13,6)])
assert first>budget(101)
assert (3*5*7*11*13*17)**6>2**101
assert budget(106)<F('.634628')<price(5,6)+price(7,6)
def profiles(B):
    assert price(131,6)>B and F('.03599')*13*log2(3)>B
    return {(p,e) for p in range(3,131,2)
            if all(p%d for d in range(3,p,2)) for e in range(6,13)
            if e%5 and price(p,e)<B}
pairs=profiles(F('.634628'))
assert len(pairs)==12
print('Edge higher orders',sorted(pairs))
assert K-6*F('.416524523')*log2(5)<s*(180-F('2.585'))
R=1-1/F('2.9999')+1/F('1.193')-1/F('2.760')
for w in map(F,['.553','.465']):
    assert F('1.193')*w<F('.8')<F('1.2')<F('2.760')*w
for inv,c in [(F(0),'.072743'),(F(1,6),'.022543'),(F(1,7),'.036')]:
    t=1-F(24,25)/(1-inv**2)
    lo=sum(t**j/j for j in range(1,7))
    assert 2*F('1.018')*lo/R>F(c)
D=F('.072743')*5*log2(5)
for p,H in zip((7,3,11,13),('103.669','102.090','100.240','98.260')):
    D+=log2(p)*(7*F('.036') if p==3 else 6*F('.022543'))
    assert D>budget(H)
    print('Fifth order at five with higher orders through',p,'gives h <',H)
high=budget('105.58')
assert high<F('.740843')<price(7,6)+price(3,7)
assert pow(3,4,25)!=1 and price(47,6)>high
assert {(p,e) for p,e in profiles(high) if p!=5 and pow(p,4,25)==1}=={(7,6),(7,7),(43,6)}
assert 7*F('.068')*log2(7)>high
print('If 5 divides J at h >= 105.58, only (7,6) and (43,6) remain before testing.')
for p,e,low in [(7,6,'96.425'),(3,7,'96.348'),(11,6,'96.077'),(3,8,'96.122')]:
    upper=price(p,e)+F(1,65536)
    assert F('.12644')*max(F(180),2*F(low)-log2(6))+upper<F('24.437')
print('Four lower cutoffs checked.')
def rows(name):
    lines=(root/(name+'.log')).read_text().splitlines()
    assert lines.pop(0)=='Small factors 316402'
    assert all(t.endswith(' powerful 0 primitive 0') for t in lines)
    print(name,len(lines),'rows,',sum(int(t.split()[-5]) for t in lines),'tested')
    return [t.split() for t in lines]
ed=rows('edge')
assert len(ed)==24 and {(int(t[2]),int(t[4]),int(t[8])) for t in ed}=={(p,e,j) for p,e in pairs for j in (0,1)}
assert all(int(t[6])==int(t[2])**(int(t[4])-5) for t in ed)
assert sum(int(t[-5]) for t in ed)==279106646
ma=rows('many')
assert len(ma)==12 and {t[0] for t in ma}=={f'{a}+{b}' for a in range(6) for b in range(a+1) if a+b>=5}
assert sum(int(t[-5]) for t in ma)==28338392
cuts=rows('bands')
assert [(t[1],t[2],int(t[-5])) for t in cuts]==[('100','2+2',42303746),('100','3+1',56504884),('100','4+0',13769130),('103','2+1',95868143),('103','3+0',32049196),('105','1+1',178646409),('105','2+0',178475160)]
assert log2(6)>F('2.58')
def up(x):
    return log2(x)+F(1,65536)
for delta,a,b in [(0,5427,1165),(1,591,123)]:
    extra=delta*F('.27276')*up(3)
    assert F('.13524')*up(a)+extra<F('1.6778')
    assert F('.13524')*up(b)+extra<F('1.3778')
assert F('.07198')*up(5427)<F('1.3778')
print('Lower bound for radical multipliers checked.')
assert log2(3)>F('1.58')
for label,p,total in [('twist',7,134837430),('twist43',43,24252)]:
    tw=rows(label)
    assert len(tw)==2 and {(int(t[2]),int(t[4]),int(t[6]),int(t[8])) for t in tw}=={(p,6,p,j) for j in [0,1]}
    assert sum(int(t[-5]) for t in tw)==total
