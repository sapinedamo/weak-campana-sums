"""Rational certificate for the upper slice of the odd difference."""
from fractions import Fraction as F
from collections import Counter
from math import gcd, isqrt
from pathlib import Path
import re
if not __debug__: raise RuntimeError("Keep Python assertions enabled.")
def recount(X,B,Y,Z):
    def sf(n):
        return all(n%(p*p) for p in range(5,isqrt(n)+1,2))
    terms=Counter()
    for i in range(1,54,2):
        if i*i%9==1:terms[i**4%27]+=(B-i)//54-(X-1-i)//54
    nums=Counter()
    for y in range(Y,Z+1):
        if gcd(y,6)==1 and sf(y):
            s=1 if y%4==1 else -1
            cl=((1+s*(y**3))//2)%9
            nums[(s,cl)] += sum(n for t,n in terms.items() if (t-y**6)%27 in (0,9))
    print('congruence counts',sorted(nums.items()),'total',sum(nums.values()))
    return nums

def audit(path,X,B,Y,Z):
    rows=path.read_text().splitlines()
    nums=Counter()
    chunks=range(X,B+1,16_000_000)
    want={(x,s,b) for x in chunks for s in (-1,1) for b in (0,1)}
    sums=Counter()
    for row in rows:
        if row.startswith('total '):continue
        hit=re.fullmatch(r'x=(\d+) sign=(-?1) mod9=([01]) marks=(\d+) trials=(\d+) passed=(\d+) coprime=(\d+) powerful=0',row)
        assert hit,row
        x,s,b,m,t,p,c=map(int,hit.groups())
        want.remove((x,s,b))
        assert t>=p>=c>0 and m>0
        nums[(s,b)]+=t
        sums.update(marks=m,trials=t,passed=p,coprime=c)
    assert not want
    assert recount(X,B,Y,Z)==nums
    print('verified',dict(sums))
    return sums
import sys
sys.path.insert(0,sys.argv[1])
from bounds import cut
a=F('144.29');b=F('144.30');c=F('137.86')
assert cut(0,422518)[1]<a
assert max(cut(0,421984)[0],a)-F(421984,65536)<F('137.852')
lo=a-F(422518,65536)
X,B,Y,Z=72261091719,72386419204,8237724,8254027
assert (X-1)**(a.denominator*4)<1<<a.numerator
assert (B+1)**(b.denominator*4)>=1<<b.numerator
# Round log2(C) down to 32 binary places, then take directed square roots.
k,v=divmod(int(lo*(1<<32)),1<<32)
q=1<<192
for bit in range(32):q=isqrt(q << (192+((v>>bit)&1)))
assert Y**6 << 192 <= q<<k
assert Z**(c.denominator*6)>=1<<c.numerator
audit(Path("slice.log"),X,B,Y,Z)
