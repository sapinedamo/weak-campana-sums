"""Rational certificate for the upper slice of the odd difference."""
from fractions import Fraction as F
from collections import Counter
from math import gcd, isqrt
from pathlib import Path
import re
if not __debug__: raise RuntimeError("Keep Python assertions enabled.")
# X, B, Y, Z, minimum a, upper bound for u, q, H, F_0 bound.
tiles=(
 (72386419205,72450419204,8248307,8265478,'144.300','6.446','0.225521','1.437883','3.1437'),
 (72450419205,72511964055,8254026,8265478,'144.305','6.445','0.2255731','1.4379209','3.14392'),
 (72511964056,72574818110,8259272,8265478,'144.310','6.4445','0.2255992','1.4379413','3.1441'),
)
def lt(v,exp):
    return v**exp.denominator < 2**exp.numerator
def gt(v,exp):
    return v**exp.denominator > 2**exp.numerator
def bound():
    for i,(X,B,Y,Z,a,u,q,h,t) in enumerate(tiles):
        a,u,q,h,t=map(F,[a,u,q,h,t])
        assert gt(1/q,F(0)) and lt(1/q,u/3)
        assert h**3-3*q*h>2
        assert lt(h,t/6)
        assert F('2.164100652')+t<F('.036783508')*a
        assert gt(X,a/4) and lt(Y,(a-u)/6) and gt(Z,F('137.872')/6)
        if i==0:assert lt(X-1,a/4)
        else:assert X==tiles[i-1][1]+1
        print('u <',float(u),'if a >=',float(a))
    assert gt(tiles[-1][1]+1,F('144.315')/4)
    l,r=F('345.28'),F('345.29')
    assert ((l+1)**2/(4*l))**25<2**161<((r+1)**2/(4*r))**25
    g,h=F('3.63754'),F('2.000322')
    assert (g**3-3*g)**2>4*(1+r) and (h**3-3*h)**2>4*(1+1/l)
    assert (g*h/F('4.5366'))**600<2**409
    assert F('21.21045')+F('4.09')<F('.1835246')*F('137.86')
    print('c < 137.86 if u <= 6.44')
    print('integer boundaries verified')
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
def small_check(exe):
    """Compare against an unfiltered small rectangle with many single-factor hits."""
    import subprocess
    output=subprocess.check_output([exe,'5000','50000','5','257'],text=True)
    # Deliberately use every d, without squarefree or residue restrictions.
    # Repeated representations disappear in this set.
    maximum=50_000**2+257**3
    power=set()
    for d in range(1,1400):
        for r in range(1,isqrt(maximum//(d**3))+1):
            power.add(d**3*r**2)
    assert 1400**3>maximum
    totals=Counter()
    for x in range(5001,50001,2):
        if x*x%9!=1:continue
        for y in range(5,258,2):
            if y%3==0 or any(y%(i*i)==0 for i in range(2,isqrt(y)+1)):continue
            m,n=x*x,y**3
            if (m*m-n*n)%27 not in (0,9):continue
            s=1 if (m+n)%4==2 else -1
            w=(m+s*n)//2
            key=s,w%9
            totals[key,'trials']+=1
            if w in power:
                totals[key,'passed']+=1
                if gcd(x,y)==1:
                    totals[key,'coprime']+=1
                    other=m-s*n
                    while other%2==0:other//=2
                    assert other not in power
    for (s,b),k in totals:
        assert b in (0,1)
        line=next(t for t in output.splitlines() if f'sign={s} mod9={b} ' in t)
        # For this small rectangle the four bit tests have no false positives.
        assert f'{k}={totals[(s,b),k]} ' in line and line.endswith('powerful=0')
    print('small comparison',sum(t for (_,k),t in totals.items() if k=='passed'),'single-factor hits')

if __name__=='__main__':
    import sys
    bound()
    if len(sys.argv)>1:small_check(sys.argv[1])
    totals=Counter()
    for i,row in enumerate(tiles):
        path=Path(__file__).with_name(f'tile{i}.log')
        totals+=audit(path,*row[:4])
    assert totals['trials']==49_317_261_726
    print('total audited',dict(totals))
