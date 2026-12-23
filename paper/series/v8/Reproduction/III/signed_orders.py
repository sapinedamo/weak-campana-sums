#!/usr/bin/env python3
"""Rational certification of §10 of Spectral gaps and powerful neighbours.

Run with Python >= 3.9 and assertions enabled. Uses the analytic lemma
Gamma > 2.41509 established in the article. No experimental quadrature.
"""
from fractions import Fraction as Q
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Run without -O")

# Enclose all logs by integer multiples of 10^-24. Normalise first.
SCALE = 10**24

def bounds_unit(x):
    assert 1 <= x <= 2
    z = (x - 1) / (x + 1)
    s = 2 * sum(z**j / j for j in range(1, 64, 2))
    r = 2 * z**65 / (65 * (1-z*z))
    return Q((s*SCALE).__floor__(), SCALE), Q(((s+r)*SCALE).__ceil__(), SCALE)

@lru_cache(None)
def log(x):
    x = Q(x)
    assert x > 0
    shift = 0
    while x < 1:
        x *= 2
        shift -= 1
    while x > 2:
        x /= 2
        shift += 1
    lo, hi = bounds_unit(x)
    a, b = bounds_unit(Q(2))
    return lo + min(shift*a,shift*b), hi + max(shift*a,shift*b)

def upper(c, x):
    return max(c * z for z in log(x))

def f(c,x):
    return upper(c*x,x) if x else Q(0)

a,b,L = map(Q,('1.15','2.40','2.50'))
R = 1-1/L + 1/a-1/b
lam = (1/a-1/b)/R
J = (Q(1,2)-1/L+1/(2*a)-1/b)/R
assert lam < Q('.431') and J > Q('.112')
bands = [(Q(1),a,1),(a,b,2),(b,L,1)]
recip = [(1/v,1/u,Q(i)) for u,v,i in bands]
cost = Q(0)
for l,h,i in recip:
    c = i*i/2
    cost += f(c,h)+f(-c,l)+f(-c,h-l)-c*(h-l)*Q('2.41509')
    for r,t,j in recip:
        if h <= r:
            c = -i*j/2
            cost += f(c,t-l)+f(-c,r-l)+f(-c,t-h)+f(c,r-h)
        c = i*j/4
        cost += f(c,h+t)+f(-c,h+r)+f(-c,l+t)+f(c,l+r)
        cost += upper(i*j*max(0,min(h,t/2)-max(l,r/2)),2)
phi = cost/(2*R)
assert phi < Q('-.447')

def gain(i,w):
    total = -upper(i*w/2,2)
    for u,v,o in bands:
        d = Q(1) if o == 1 else Q('.975')
        x = min(v,max(u,d/w))
        z = min(v,max(u,(2-d)/w))
        total += Q(o,2)*(-upper(-w,x/u)+d*(1/x-1/z)+2*(1/z-1/v)-upper(w,v/z))
    return 2*total/R

g0,g1 = gain(0,Q('.617')),gain(1,Q('.519'))
assert g0 > Q('.792') and g1 > Q('.419')
k = Q('1.211')
assert 3*k/2 < 6*Q('.431')
even,odd = Q('9.360'),Q('10.097')
common = upper(12,2)-12*Q('.447')+upper(Q('1.5')+6*Q('.431'),3)
c2 = common + upper(3*k-Q('.419')+8*Q('.319')-3,2)
co = common + upper(12*Q('.319'),2)
assert c2 < even and co < odd
for name,val in [('lambda',lam),('J',J),('Phi upper',phi),
                 ('axes lower',g0),('diagonals lower',g1),
                 ('even upper',c2),('odd upper',co)]:
    print(name,format(float(val),'.12f'))
for p,j,bound in [(2,64,'1'),(3,64,'.009'),(2,92,'.017'),(3,92,'.000014'),
                  (2,101,'.0045'),(2,128,'.000087'),(2,145,'.0000072')]:
    d = (even if p==2 else odd)+upper(-(k-1)*j,p)-log(Q(bound))[0]
    assert d < 0
    print('p, j, q upper, log margin',p,j,bound,format(float(-d),'.12f'))
for p,j,C in [(2,145,even),(3,92,odd)]:
    margin = -upper(-k*j,p)-C-Q('112.129')
    assert margin>0
    print('conditional threshold, p, j, margin',p,j,format(float(margin),'.12f'))
print('All signed-sum inequalities passed.')
