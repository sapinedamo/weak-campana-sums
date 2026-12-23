"""Run with python3 admit.py, standard library only.

Exact slot partitions, zero-weight savings, masses and normalization checks.
The input table is transcribed below to keep this test independent of the
local integration code. It tests formulas, not the spectral theorem, the Witt
identities, a height cut, an integer exclusion or a projected candidate list.
"""
from fractions import Fraction as F
from math import gcd
from itertools import product

if not __debug__:
    raise RuntimeError('Run with assertions enabled')

# Explicit decimal strings keep every breakpoint exact.
direct = [
    ('direct', '5', '1.134', '2', '.831'),
    ('G-m5', '5', '1.119148', '2', '.833925'),
]
reciprocal = [
    ('G-III','4.9999','1.3333','3.9998','0'),
    ('G-II','4.9999','1.3175','3.9524','0'),
    ('G-IV','4.917','1.328','3.624','.125'),
    ('G-alt','4.79744','1.28360','3.57364','.125'),
    ('G-n7','4.901','1.2362','3.7083','.38576'),
    ('seven','4.7','1.334','3.99','.374'),
    ('seven-new','4.646','1.33334','3.99999','.125'),
    ('seven-sum','4.84','1.33334','3.99999','.125'),
]
h3 = [
    ('1.347','2.352','.73090'),('1.400','2.456','.70274'),
    ('1.430','2.540','.69288'),('1.438','3.568','.66021'),
    ('1.365','2.400','.72000'),('1.408','2.710','.67500'),
    ('1.419','2.835','.67000'),('1.350','2.500','.70000'),
    ('1.430','3.680','.66000'),
]
cases = direct + reciprocal + [
    ('H-'+str(i),'5',*row) for i,row in enumerate(h3,1)
]

def partition(p,L,a,b):
    """Return exact left/right endpoints and tuples of local orders."""
    div = []
    x = 1
    while x<L:
        div.append(x)
        x *= p
    cuts = sorted({F(1),F(p)} | {
        t/q for t in (a,b,L) for q in div if 1<t/q<p})
    def row(z):
        return tuple(1+int(a<=q*z<b) for q in div if q*z<L)
    for l,r in zip(cuts,cuts[1:]):
        w = row(l)
        assert w == row((l+r)/2)
        yield (1/l-1/r),w

def examine(p,L,a,b):
    words = []
    score = mass = contact = F(0)
    for dx, w in partition(p,L,a,b):
        words.append(''.join(map(str,w)))
        for i,order in enumerate(w):
            mass += order*dx/p**i
            contact += (order-1)*dx/p**i
        if len(w)<2:
            continue
        # Savings in upper units. At p=3 use the weaker 21 rule on 22.
        pair = {2:{(1,1):0,(1,2):1,(2,1):1,(2,2):2},
                3:{(1,1):F(1,2),(1,2):1,(2,1):1,(2,2):1}}
        score += pair[p][w[:2]]*dx/p
        for j in range(2,len(w)):
            score += dx/p**j
    assert mass==1-1/L+1/a-1/b and contact==1/a-1/b
    return score, words

def check(L,a,b):
    assert 4<=L<=5 and 1<=a<=L/3 and a<b and 2<=b<=4
    q2,w2 = examine(2,L,a,b)
    q3,w3 = examine(3,L,a,b)
    assert q2 == F(1,2)-1/L+1/(2*a)-1/b
    assert q3 == F(1,3)-1/L-max(F(0),1/max(F(1),b/3)-1/a)/6
    # Independently recover the original four-term dyadic expression.
    assert q2 == ((1-1/min(a,b/2))/2+max(0,1/a-2/b)
                  +(1/max(a,b/2)-F(1,2))/2+(1-4/L)/4)
    if b/3<=a:
        assert q3 == F(1,6)+1/(6*a)-1/L+max(0,F(1,6)-1/(2*b))
    return q2,q3,w2,[x for x in w3 if len(x)==2]

for name,L,a,b,v in cases:
    L,a,b,v = map(F,(L,a,b,v))
    assert 0<=2*v<=F(5,2)
    q2,q3,w2,w3 = check(L,a,b)
    if name.startswith('H-'):
        assert L==5 and L/4<a<L/3 and 1<b/2<2 and b/3<a
        assert w3 == (['12'] if b>3 else [])+['11','21']
    elif b==2:
        assert 1<a<L/4 and w2==['111','211','21'] and w3==['11','21']
    else:
        assert 1<L/4<a<b/2<2 and 1<b/3<a<L/3
        assert w2==['121','12','22','21'] and w3==['12','11','21']
    print(name,'two',','.join(w2),'three-pairs',','.join(w3),'R*Q2',q2,'R*Q3',q3)

# Synthetic boundary cases include coincidences of dyadic and ternary cuts.
n = 0
for L,a,b in product((F(4),F(9,2),F(5)),(F(i,12) for i in range(12,21)),
                     (F(j,12) for j in range(24,49))):
    if a<=L/3:
        check(L,a,b)
        n+=1
print('PASS',len(cases),'manuscript profiles and',n,'boundary cases')

# Exact verification in d on each test interval [0,D]. The difference between
# both sides of the 22 inequality is affine between these breakpoints.
n=0
for p,c,D in product((2,3,5,7,11,13),(F(i,8) for i in range(17)),
                     (F(j,8) for j in range(25))):
    for d in {F(0),D,F(1),(1-c)/p}:
        if 0<=d<=D:
            assert p*(D-d)+min(1,c+p*d)+D-max(0,d-1)>=min(1,c+p*D)+min(1,D)
    n+=1
print('PASS pair 22 on',n,'parameter intervals')

rows = [(0,1),(1,-1),(1,0),(2,-1),(1,1),(1,-2)]
for i,(x,y) in enumerate(rows):
    assert gcd(x,y)==1 and x*x+x*y+y*y==(1 if i<3 else 3)
    assert any(abs(x*b-y*a)==1 for a,b in product(range(-2,3),repeat=2))
assert 4>3 and 16>5 # short height signs after clearing logarithms
for p in (2,3):
    assert all((z*z-z-1)%p for z in range(p))
    assert p*p>=4
bands=[(1,2,2),(2,3,1),(3,4,2)]
R,R2=(sum((F(1,l)-F(1,r))*o**k for l,r,o in bands) for k in (1,2))
assert (R,R2)==(F(4,3),F(5,2))
print('PASS six primitive flags, two inert primes and relative masses',R,R2)
for count in (8,12):
    assert count*(-1)+(24-count)==24-2*count
    print('fibre size 24, real',count,'signed coefficient',24-2*count)
