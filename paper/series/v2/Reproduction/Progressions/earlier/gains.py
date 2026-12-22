"""Outward enclosures for the elementary real-variable constants in IV and VI.
Logarithms are bounded by rational interval endpoints. The assumed scalar
spectral cost and the dyadic improvements are inputs, not consequences.
"""
from fractions import Fraction as Q
def logq(x):
    # Reduce to [1,2] and bound the positive odd series there.
    x=Q(x)
    assert x>0
    if x<1: return -logq(1/x)
    if x>2: return logq(2)+logq(x/2)
    t=(x-1)/(x+1)
    assert 0<=t<=Q(1,3)
    return 2*sum(t**i/i for i in range(1,81,2))
# Every call below has argument in [1/64,64]. Each call errs by <10^-37.
L2=logq(2)
def gain(bands,w,S,d):
    norm=tot=Q(0)
    for lo,hi,i in bands:
        norm+=i*(1/lo-1/hi)
        cuts=[d/w,(2-d)/w] if i==2 else [1/w]
        xs=sorted([lo,hi]+[x for x in cuts if lo<x<hi])
        for a,b in zip(xs,xs[1:]):
            mid=(a+b)/2
            lines=[(w,0),(0,d),(-w,2)] if i==2 else [(w/2,0),(-w/2,1)]
            m,c=min(lines,key=lambda t:t[0]*mid+t[1])
            tot+=m*logq(b/a)+c*(1/a-1/b)
    return (tot-w*S)/norm
def display(key,val,places=10):
    # Absolute error 10^-20 dominates propagated log errors in these formulas.
    scale=10**places
    lo=(val-Q(1,10**20))*scale
    hi=(val+Q(1,10**20))*scale
    print(key,lo//1, -(-hi//1),'units of 10^-'+str(places))
def iv(k):
    b=[(Q(1),Q(12,5),1),(Q(12,5),Q(48,5),2),(Q(48,5),Q(11),1)]
    return 12*gain(b,Q(1,6),L2,1-Q(1,k))
s,s4,s6=map(iv,[3,4,6])
w=Q(11,43)
e=s4-s
for k in [3,4,6]:display('s(k=%d)'%k,iv(k))
for r in [2,3,4,5,6,8,10]:
    display('gamma(%d)'%r,22*w/(iv(2*r)-1))
assert 22*w/(s4-1)<Q('12.409')-Q('0.0000001')
assert max(0,3*e-3*(s6-s4))<Q('.083')
assert Q('2.9645')-6*e-Q('1.1255')>Q('1.20')*L2
assert Q('2.9425')-7*e-Q('1.1255')>Q('1.20')*L2
h=115
Y=2**h-1
def upper_root(x,n):
    lo,hi=0,10**15
    while hi-lo>1:
        m=(lo+hi)//2
        if Q(m,10**15)**n>=x:hi=m
        else:lo=m
    return Q(hi,10**15)
E=18*logq(1+upper_root(Q('11.4')/Y,18))+6*upper_root(Q(32,Y),6)+Q(32,2**h)
C=Q('4.8745')*L2+Q('8.4665')*logq(3)+48*Q('.145624')+E+s/Y
margin=C+e/Y+Q('.083')*logq(3)+44*w*logq(5)-Q('1.20')*L2-120*(s4-1)*L2
display('dyadic upper margin',margin)
assert margin<Q('-.435')
for k,bands,ws in [(4,[(Q(1),Q('1.125'),1),(Q('1.125'),Q('2.845'),2),(Q('2.845'),Q('2.999'),1)],['.55','.463']),(3,[(Q(1),Q(3),2)],['.55','.46'])]:
    total=2*sum(gain(bands,Q(ww),i*L2/2,1-Q(1,k)) for i,ww in enumerate(ws))
    display('Gaussian k=%d'%k,total)
    assert total>Q('1.0888' if k==4 else '1.00606')
