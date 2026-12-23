"""Rational checks for the inverse order-five bands and independent endpoints.
Run python3 -B verify.py /path/to/repository. No third-party dependencies.
"""
import sys
from pathlib import Path
from math import isqrt
if not __debug__:
    raise RuntimeError('run without optimization')
top=Path(__file__).resolve().parent
sys.path.insert(0,str(Path(sys.argv[1]).resolve()/'new14/biga'))
from core import F, lg, gain, S0, S1, cbrt, upperroot

def root(x):
    return F(isqrt((F(x)*(1<<160))//1)+1,1<<80)
def inverse(t):
    G=upperroot(1,1+root(t))
    return 6*lg(F('4.5366')/G**2).lo
def direct(t):
    return 6*lg(upperroot(cbrt(t),1)).hi
def display(x):
    return round(float(x),8)
slope,cap=F('.18080513'),F('18.541523')
for h,q,p,b in [
        (94,'.319',0,'.92'),(96,'.31',0,'.78'),
        ('98.840','.19748','.54',0),('98.840','.28337',0,None),
        ('99.184','.281',0,0)]:
    h,q=F(h),F(q)
    l=F('.03650')*h+F(p)+F('1.03650')*lg(q).lo-F('1.722')
    r=slope*h+inverse(q)-cap
    assert l>0 and (b is None or r+F(b)>0)
    print('inverse m5 height ratio, direct margin, uncharged excess cap',display(h),display(q),display(l),display(-r))
assert slope*F('98.840')+inverse(F('.19755'))>cap
L,a,b=map(F,('4.9999','1.3175','3.9524'))
def rate(k,w,v):
    return 3*(gain(L,a,b,F(w),S0,F(k,2))+gain(L,a,b,F(v),S1,F(k,2)))
s=rate(6,'.40264','.27746')
for k,p,bound in [(7,7,'.92'),(8,5,'.92'),(7,5,'.78')]:
    z=(rate(k,'.4078','.2973')-s)*k*lg(p)
    assert z.lo>F(bound)
    print('inverse m5 order, least prime, charge',k,p,display(z.lo))
assert F('100.562')<98*F('1.03650')
assert 5*F('.063')*lg(5).lo>F('.54')
assert 4*lg(7691999).hi+5<F('98.840')+lg(F('.19755')).lo
assert 4*lg(8936001).lo+5>F('99.184')+lg(F('.28337')).hi
assert 6*lg(90983).hi<F('98.840') and 6*lg(94675).lo>F('99.184')
# Count the edge pairs before the shared-prime test, then after it.
from bisect import bisect_right,bisect_left
X=range(7692001,8936000,2)
Y=[y for y in range(90985,94674,2) if y%3]
small=[p for p in range(3,132,2) if all(p%d for d in range(2,isqrt(p)+1))]
assert len(small)==31
def right(a): return isqrt(isqrt(a//3200000))
raw,actual=0,0
for y in Y:
    lo=max(7692000,right(19755*y**6))
    hi=min(8935999,right(28337*y**6-1))
    # Inclusion and exclusion on the odd common prime divisors up to 131.
    factors=[p for p in small if y%p==0]
    def odd(d):return (hi//d+1)//2-(lo//d+1)//2
    def count(i,d):
        if i==len(factors):return odd(d)
        return count(i+1,d)-count(i+1,d*factors[i])
    raw+=odd(1)
    actual+=count(0,1)
assert (len(X),len(Y),raw,actual)==(622000,1230,460199475,420209213)
print('inverse m5 pairs before and after masks',raw,actual)
for i in range(3):
    q=F(90+2*i,100)
    threshold=F('.02963')*(83+i)+F('3.479')
    assert direct(q)<threshold
    print('m15 lower ratio, direct margin',display(q),display(threshold-direct(q)))
# Independent seven-full branch. All comparisons use upper real terms.
assert F('.05410')*83>F('4.480')
assert F('.05410')*83>-F('.142')+lg(4*(1+root(2))**2).hi
assert 2*upperroot(1,(1+root(2))**2)<F('4.5366')
assert F('.232274')*83>F('15.82841')
assert F('.05410')*83+F('.1058')>F('1.05410')*F('4.25')
r=F(1,16)
q=root(root(F(1,2)))*r
assert F('.036509')*83>direct(q)-F('.867')
print('seven-full checks at height 83 and split 17/4 passed')
# Check the counts via the canonical extraction of a full kth power.
# The odd auxiliary factor has every positive order between k+1 and 2k-1.
def full(k,shift):
    cap=1<<(86-shift)
    size=1<<15
    assert size**(k+1)>cap
    flags=bytearray([1])*size
    for n in range(2,isqrt(size)+1):
        if flags[n]: flags[n*n::n]=bytes((size-1-n*n)//n+1)
    ps=[n for n in range(3,size,2) if flags[n]]
    def visit(d,start):
        bound=(cap-1)//d
        x=1
        while x**k<=bound:
            yield (d*x**k)<<shift
            x+=2
        for j in range(start,len(ps)):
            p=ps[j]
            t=p**(k+1)
            if t>bound:break
            for _ in range(k-1):
                if t>bound:break
                yield from visit(d*t,j+1)
                t*=p
    return visit(1,0)
A=[x for x in full(4,15) if x>=1<<83]
C=sorted(full(6,0))
assert len(A)==len(set(A))==189948 and len(C)==len(set(C))==85473
def m15(a):
    h=a.bit_length()-1
    return bisect_left(C,a)-bisect_right(C,a*(90+2*(h-83))//100)
count=sum(map(m15,A))
assert count==194100154
print('m15 all A, C and pairs',len(A),len(C),count)
assert (top/'edge.log').read_text().splitlines()[-1]==f'Tests {actual} powerful 0 coprime 0'
assert (top/'m15.log').read_text().splitlines()[-1]==f'all fourth-full m=15 tests {count} powerful 309 primitive 0'
