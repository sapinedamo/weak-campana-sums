"""Reproduce the variable-gap calculations in Spectral Gaps and Powerful Neighbours.

Run with Python 3.10+ and assertions enabled. The only dependency is the
unit-gap/degree48.py verifier in the accompanying research repository. Supply
its directory as argument, or place this file anywhere under that repository.
"""
from pathlib import Path
import sys
from fractions import Fraction as F
if not __debug__:
    raise RuntimeError("Run without -O.")
here = Path(__file__).resolve()
points = ([Path(sys.argv[1])] if len(sys.argv)>1 else []) + [
    parent/'unit-gap' for parent in here.parents] + [here.parent]
base = next((p for p in points if (p/'degree48.py').is_file()), None)
if base is None:
    raise FileNotFoundError("Supply the path of the unit-gap directory.")
sys.path.insert(0, str(base))
from degree48 import (I, save2, p2, lam, sequences, L3, s, s34, slope, log, R,
                      root_upper, Phi)

# Reconstruct 15 x 3 x 8 exact word certificates.
data = '''3/8 3/2 88 102 80 539/5160
3/8 1 88 102 80 -121/5160
7/16 3/2 88 103 80 357/3440
1/2 1 88 104 80 -16/645
5/8 1/2 90 96 78 -63/430
3/4 0 80 76 56 -563/2580
7/8 0 80 78 60 -1163/5160
1 0 80 80 64 -10/43
5/16 2 81 101 80 1241/5160
1/4 2 76 100 80 53/215
3/16 2 69 97 80 1321/5160
1/8 2 62 94 80 137/516
1/16 2 54 87 80 959/3440
0 3/2 63 96 80 93/688
0 7/6 49 96 80 223/3440'''
loss = {}
for row in data.splitlines():
    c,D,w1,w2,w3,expected = map(F,row.split())
    tests = sequences if c else dict(zip(sequences, ('223301','112203','11220')))
    terms = [min(save2(word,seq,c,D,k) for k in range(8)) for word,seq in tests.items()]
    assert [128*x for x in terms] == [w1,w2,w3], (row,terms)
    total = lam*D-sum(p2[word]*v for word,v in zip(tests,terms))
    assert total == expected
    loss[c,D]=total
assert [L3(F(d)) for d in ('1/2','4/3','9/8','2','5/3','17/12','61/36')] == list(
    map(F, ('44/1935','29/129','59/344','17/43','40/129','127/516','491/1548')))
print("All 360 dyadic certificates and seven ternary losses passed.")
assert 48*loss[F(3,8),F(3,2)]-24*lam<F('-1.1255')
for m,(c,D) in enumerate([('7/16','3/2'),('1/2','1'),('5/8','1/2'),
                          ('3/4','0'),('7/8','0'),('1','0')],1):
    val=m*s+48*loss[F(c),F(D)]-16*lam*max(3-m,0)
    print("Dyadic numerator",m,val)
    assert val.hi < F(['-1.8382','-2.5509','-2.9334','-5.0089','-3.9867','-2.9645'][m-1])
assert (7*s-2*s34+36*loss[1,0]-F(3,2)/R).hi<F('-2.9425')
for ell in range(1,6):
    assert 48*loss[F(6-ell,16),2]-ell-lam*(48-2*ell)<F('-1.2232')
assert 12*loss[0,F(3,2)]+36*loss[0,F(7,6)]-6<F('-2.0441')
assert (s+12*L3(F(1,2))+36*L3(F(2))-32*lam).hi<F('7.6858')
assert (2*s-slope(F(1,2))+36*L3(F(5,3))-1/R-16*lam).hi<F('7.8957')
assert 12*L3(F(17,12))+36*L3(F(61,36))-24*lam<F('8.2326')
assert (I(46*lam)/(s-1)).hi < F('32.12')
assert (slope(F(1))-s).hi < F('.192836')
def cost(h,sigma):
    Y=F(2**h-1)
    error=18*log(1+root_upper(F("11.4")/Y,18))+6*root_upper(32/Y,6)+F(32,2**h)
    return F("4.8745")*log(2)+F("8.4665")*log(3)+48*Phi+error+sigma/Y-h*(sigma-1)*log(2)
for h,upper in [(80,'.27781'),(79,'.56715'),(77,'1.14985')]:
    print(h,cost(h,s))
    assert cost(h,s).hi < F(upper)
assert ((3*slope(F(5,6))-2*s34-s)*log(3)).lo>F('.291')
assert (4*(s34-s)*log(5)).lo>F('.560')
assert (4*(s34-s)*log(7)).lo>F('.678')
assert (5*(slope(F(4,5))-s)*log(5)).lo>F('.678')
for k,h,b in zip([4,5,6,7,8,9,10,11,12,15,20,30,50,100],
                 [68,64,62,60,60,59,59,59,59,58,58,58,58,58],
                 [25946,23900,22935,22396,22061,21838,21682,21568,21482,21322,
                  21199,21112,21068,21050]):
    sigma=slope(1-F(1,k))
    upper=sigma-s+2*(s34-s)
    raw=upper-(k-1)*(slope(1-F(1,2*(k-1)))-sigma)
    bk=I(max(0,raw.lo),max(0,raw.hi))
    margin=cost(h,sigma)+bk*log(3)
    beta=I(46*lam)/(sigma-1)
    print("k,h,margin,beta",k,h,margin,beta)
    assert margin.hi < F('-.016')
    assert beta.hi < F(b,1000)
    if k in (12,15):
        assert (cost(h,sigma)+upper*log(3)).hi < F('-.3214' if k==12 else '-.0267')
    if k<=6:
        ell=18-k
        assert lam*(36-ell)<(sigma.lo-1)*ell
print("All variable-gap profiles passed.")
