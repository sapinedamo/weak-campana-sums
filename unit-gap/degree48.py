#!/usr/bin/env python3
"""Independent rational certificate for the unit gap in R18, Sections 34 and 37.

No input files, floating-point decisions or external libraries. This checks the
numerical implications of the displayed local bounds and the spectral estimate.
It does not establish the spectral theorem or enumerate the final finite range.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


class I:
    """Closed rational interval."""

    def __init__(self, lo, hi=None):
        self.lo = F(lo)
        self.hi = self.lo if hi is None else F(hi)
        assert self.lo <= self.hi

    def __add__(self, other):
        y = box(other)
        return I(self.lo + y.lo, self.hi + y.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-box(other))

    def __rsub__(self, other):
        return box(other) + (-self)

    def __mul__(self, other):
        y = box(other)
        values = [a*b for a, b in product((self.lo,self.hi),(y.lo,y.hi))]
        return I(min(values), max(values))

    __rmul__ = __mul__

    def __truediv__(self, other):
        y = box(other)
        assert y.lo > 0
        return self * I(1/y.hi, 1/y.lo)

    def __str__(self):
        # Pure integer conversion. The displayed bounds are rounded outwards.
        scale = 10**12
        a = int((scale*self.lo)//1)
        b = -int((-scale*self.hi)//1)
        def f(x):
            return ("-" if x<0 else "") + f"{abs(x)//scale}.{abs(x)%scale:012d}"
        return f"[{f(a)}, {f(b)}]"


def box(x):
    return x if isinstance(x, I) else I(x)


@lru_cache(None)
def reduced_log(x):
    assert 1 <= x <= 2
    z = (x-1)/(x+1)
    s = sum(2*z**j/j for j in range(1, 50, 2))
    # The tail after the term of degree 49 is bounded geometrically.
    tail = 2*z**51/(51*(1-z*z))
    d = 10**24
    return I(F((s*d)//1,d), F(-((-(s+tail)*d)//1),d))


def log(x):
    x = box(x)
    def one(y):
        assert y > 0
        k = y.numerator.bit_length() - y.denominator.bit_length()
        if y < F(2)**k:
            k -= 1
        return reduced_log(y/(F(2)**k)) + k*reduced_log(F(2))
    return I(one(x.lo).lo, one(x.hi).hi)


def atan_inv(n):
    # Alternating series through degrees 23 and 25.
    s = sum(F((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(12))
    return I(s, s+F(1,25*n**25))


def gamma_euler():
    # For k >= n, log(1+1/k)-1/(k+1) is the integral from 0 to 1
    # of (1-t)/((k+t)(k+1)). Summation gives the tail enclosure below.
    n = 100000
    d = 10**20
    a = sum(d//i for i in range(1,n+1))
    return I(F(a,d), F(a+n,d))-log(n)-I(F(1,2*n+2),F(1,2*n))


def root_upper(x, order):
    lo, hi = 0, 10**20
    scale = hi
    assert 0 < x < 1
    while hi-lo > 1:
        mid = (lo+hi)//2
        if F(mid,scale)**order >= x:
            hi = mid
        else:
            lo = mid
    assert F(lo,scale)**order < x <= F(hi,scale)**order
    return I(F(lo,scale),F(hi,scale))


pi = 16*atan_inv(5)-4*atan_inv(239)
gamma0 = gamma_euler()+log(2*pi)
one, a, b, last = F(1), F(12,5), F(48,5), F(11)
bands = ((one,a,1),(a,b,2),(b,last,1))
inv = [(1/y,1/x,F(j)) for x,y,j in bands]
R = sum((h-l)*j for l,h,j in inv)
R2 = sum((h-l)*j*j for l,h,j in inv)
lam = (1/a-1/b)/R
B = sum(j*log(y/x) for x,y,j in bands)
assert (R,lam) == (F(215,176),F(11,43))
assert R2 == R*(1+2*lam)


def xlog(x):
    return x*log(x) if x else I(0)


C = sum(i*i/2*(xlog(h)-xlog(l)-xlog(h-l)-(h-l)*gamma0)
        for l,h,i in inv)
Dplus = I(0)
contact = I(0)
for (l,h,i),(r,t,j) in product(inv, repeat=2):
    if h <= r:
        C -= i*j/2*(xlog(t-l)-xlog(r-l)-xlog(t-h)+xlog(r-h))
    Dplus += i*j/4*(xlog(h+t)-xlog(h+r)-xlog(l+t)+xlog(l+r))
    for p,q in ((2,2),(2,4),(2,8),(3,3),(3,9)):
        contact += i*j/2*log(p)*max(0,min(h,t/q)-max(l,r/q))

Phi = (C+Dplus+contact)/(2*R)+R2*log(12)/(8*R)
slack = R*Phi-contact+B*R/4
assert slack.lo > 0 and Phi.hi < F("0.145624")
for name, x in (("C",C),("D+",Dplus),("Scalar contact",contact),
                ("Phi",Phi),("Unstable margin R Phi - contact + BR/4",slack)):
    print(name, x)


def slope(d):
    # Lower envelope of a finite family of affine functions on each band.
    counter = I(0)
    for l,h,j in bands:
        lines = [(F(1,12), F(0)),(F(-1,12), F(1))] if j==1 else [
            (F(1,6),F(0)),(F(-1,6),F(2)),(F(0),d)]
        edges = sorted({l,h} | {x for m,c in lines for n,e in lines
                                if n!=m and l<(x:=(c-e)/(n-m))<h})
        for x,y in zip(edges,edges[1:]):
            m,c = min(lines, key=lambda z: z[0]*(x+y)/2+z[1])
            counter += m*log(y/x)+c*(1/x-1/y)
    return 12*(counter-log(2)/6)/R


s = slope(F(2,3))
s34 = slope(F(3,4))
assert s.lo > 1 and s34.lo > s.hi
print("s",s)
print("s_3/4",s34)


def words(p):
    # Reconstruct the support windows on the base interval 1 <= u < p.
    edges = {one,F(p)}
    for u,v,_ in bands:
        for y in (u,v):
            while y >= p:
                y /= p
            edges.add(y)
    out = {}
    edges = sorted(edges)
    for lo,hi in zip(edges,edges[1:]):
        word = ""
        t = (lo+hi)/2
        while t < last:
            word += str(1+int(a<=t<b))
            t *= p
        out[word] = out.get(word,0)+(1/lo-1/hi)/R
    return out


@lru_cache(None)
def propagated(j,x):
    # Lemma 34.2 only at p=2.
    best = x[j]
    for h,q in enumerate(x):
        if h==j or not q:
            continue
        z = []
        for k,r in enumerate(x):
            a_k = F(2)**(k-h)
            b_k = min(one,a_k)/2
            z.append(F(0) if k in (h,j) else max(F(0),min(r,a_k*q)-b_k))
        a_j = F(2)**(j-h)
        best = max(best,min(a_j*q,min(one,a_j)/2+propagated(j,tuple(z))))
    return best


def save2(word, seq, c, D, k):
    assert "".join(str(seq.count(str(i))) for i in range(len(word)))==word
    low, high = k*D/8,(k+1)*D/8
    indices = range(len(word))
    state = [0]*len(word)
    total = F(0)
    for i in map(int,seq):
        x = tuple((F(0),c,c+low)[t] for t in state)
        y = tuple((F(0),F(0),low)[t] for t in state)
        for _ in range(3):
            X = tuple(propagated(h,x) for h in indices)
            Y = tuple(propagated(h,y) for h in indices)
            x = tuple(max(X[h],c+Y[h]) if state[h] else X[h] for h in indices)
            y = tuple(max(Y[h],X[h]-c) if state[h] else Y[h] for h in indices)
        if state[i]==0:
            gain = min(x[i],c+y[i])
        else:
            z = tuple(max(F(0),y[h]+min(one,F(2)**(h-i))*(c-F(1,2)))
                      if state[h] and h!=i else F(0) for h in indices)
            gain = D-high+min(propagated(i,z)+low,y[i])
        total += gain/(2**i)
        state[i] += 1
    return total


p2 = words(2)
p3 = words(3)
assert p2 == {"1122":F(88,645),"1221":F(56,645),"122":F(8,43)}
assert p3 == {"122":F(11,215),"121":F(21,215),"12":F(212,645),"22":F(44,645)}
sequences = {"1122":"322103","1221":"322110","122":"22110"}


def L2(c,D):
    return lam*D-sum(p2[word]*min(save2(word,seq,c,D,k) for k in range(8))
                     for word,seq in sequences.items())


def L3(D):
    f = min(D,F(1,2)+(D-F(1,2))/3,F(2,3))
    savings = {"122":min(4*D/9,F(1,9)+f/3),
               "121":min(D/3,F(2,9)), "12":F(1,6), "22":F(1,3)}
    return lam*D-sum(p3[word]*gain for word,gain in savings.items())


L = {(3,1):L2(F(3,8),F(1)),(5,2):L2(F(5,8),F(1,2))}
for c in (6,7,8):
    L[c,0] = L2(F(c,8),F(0))
assert tuple(L.values()) == (F(-121,5160), F(-63,430), F(-563,2580),
                             F(-1163,5160), F(-10,43))
assert [L3(d) for d in (F(1,2),F(4,3),F(9,8))] == [F(44,1935),F(29,129),F(59,344)]
dyadic = {"n>=2":I(48*L[3,1]),"m=3":3*s+48*L[5,2]}
for m in (4,5,6):
    dyadic[f"m={m}"] = m*s+48*L[m+2,0]
# Drop the positive dyadic bonus, since even without it m>=7 is harmless.
dyadic["m>=7"] = 7*s-2*s34+36*L[8,0]
ternary = {"m=n=0":I(12*L3(F(1,2))+36*L3(F(4,3))),
           "n>=2":I(48*L3(F(9,8))),
           "m>=3":3*s-2*s34+36*L3(F(4,3))-1/R}
for p,tab in ((2,dyadic),(3,ternary)):
    for k,v in tab.items():
        print(f"Deficit p={p}, {k}",v)
assert max(v.hi for v in dyadic.values()) < F("-1.1255")
assert max(v.hi for v in ternary.values()) < F("8.4665")
Y = F(2**81-1)
error = 18*log(1+root_upper(F("11.4")/Y,18))+6*root_upper(32/Y,6)+F(32,2**81)
numerator = F("4.8745")*log(2)+F("8.4665")*log(3)+48*Phi+error+s/Y
target = 81*(s-1)*log(2)
assert numerator.hi < F("20.560") and target.lo > F("20.569")
for name,x in (("C_81",numerator),("81(s-1) log 2",target),
               ("81-bit contradiction margin",target-numerator)):
    print(name,x)
print("All degree-48 unit-gap numerical checks passed.")

# Backup route. Keep only z in [3,9/2) in the simple-centre gain at p=3.
# This changes 1/R to 2/(3R), so adding log(3)/(3R) is safe for all cases.
backup = numerator+log(3)/(3*R)
backup_margin = 83*(s-1)*log(2)-backup
assert backup_margin.lo > F("0.217")
print("83-bit fallback margin",backup_margin)

# Classification only. Omit both J2 (already omitted in the dyadic list)
# and J3. This does not use a shifted joint improvement on simple centres.
no_bonus = numerator + log(3)/R
margin = 85*(s-1)*log(2) - no_bonus
assert no_bonus.hi < F("21.46") and margin.lo > F(".12")
print("No simple-centre bonuses, upper estimate",no_bonus)
print("85-bit margin without either bonus",margin)
