#!/usr/bin/env python3
"""Verify the numerical specialization of the ASH comparison in Sections 25 and 32.

Only integer and exact rational arithmetic is used to decide the inequalities.
The program also checks all cubes 2 <= z < 2**30, with both signs. It does
not verify the external ASH theorem or the remaining noncube enumeration.
Run with Python 3.10+ and no optimization flags.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache
from math import gcd, isqrt

if not __debug__:
    raise RuntimeError("The verifier requires assertions.")

@dataclass(frozen=True)
class I:
    lo: F
    hi: F

    def __post_init__(self):
        assert self.lo <= self.hi

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, y):
        y = interval(y)
        return I(self.lo + y.lo, self.hi + y.hi)

    __radd__ = __add__

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return -self + y

    def __mul__(self, y):
        y = interval(y)
        ends = [a*b for a in (self.lo,self.hi) for b in (y.lo,y.hi)]
        return I(min(ends), max(ends))

    __rmul__ = __mul__

    def __truediv__(self, y):
        return self * interval(y).reciprocal()

    def __rtruediv__(self, y):
        return interval(y) * self.reciprocal()

    def reciprocal(self):
        assert self.lo > 0
        return I(F(1)/self.hi, F(1)/self.lo)

def interval(q):
    if isinstance(q,I):
        return q
    assert isinstance(q,(int,F))
    return I(F(q),F(q))

def lg_small(t):
    assert 1 <= t <= 2
    z = (t-1)/(t+1)
    s = 2*sum(z**j/j for j in range(1,84,2))
    # Reduce endpoints outwards to keep the rest of the computation small.
    b = 10**40
    u = s + 2*z**85/(85*(1-z*z))
    return I(F((s*b)//1,b),F(-((-u*b)//1),b))

LOG2 = lg_small(F(2))
@lru_cache(None)
def log(t):
    assert isinstance(t,(int,F)) and t > 0
    t = F(t)
    k = t.numerator.bit_length() - t.denominator.bit_length()
    u = t/F(2)**k
    if u < 1:
        u *= 2
        k -= 1
    return k*LOG2 + lg_small(u)

def gamma_bound():
    # gamma >= H_N - log(N) - 1/N.  Round the harmonic sum down.
    n = 300000
    B = 10**17
    gamma = F(sum(B//j for j in range(1,n+1)), B) - log(n) - F(1,n)
    # Machin's identity, alternating lower and upper bounds respectively.
    def atan_recip(d, terms):
        return sum(F((-1)**j,(2*j+1)*d**(2*j+1)) for j in range(terms))
    pi_lower = 16*atan_recip(5,12) - 4*atan_recip(239,5)
    assert pi_lower > F("3.1415926535")
    assert (gamma + log(2*pi_lower)).lo > F("2.41509")
    return F("2.41509")

L,a,b = map(F,("4.999","1.49","3.60"))
one = F(1)
R = 1-1/L+1/a-1/b
lam = (1/a-1/b)/R
bands = [(one,a,1),(a,b,2),(b,L,1)]
short = log(2)/2 - log(3)/4
charge = [short, short + log(3)/2]

def phi_upper():
    G = gamma_bound()
    def f(x):
        assert x >= 0
        return x*log(x) if x else interval(0)
    rec = [(1/v,1/u,i) for u,v,i in bands]
    cost = interval(0)
    for l,h,i in rec:
        cost += i*i*(f(h)-f(l)-f(h-l)-(h-l)*G)/2
        for r,t,j in rec:
            if h <= r:
                cost -= i*j*(f(t-l)-f(r-l)-f(t-h)+f(r-h))/2
            cost += i*j*(f(h+t)-f(h+r)-f(l+t)+f(l+r))/4
            for p,q in ((2,2),(2,4),(3,3)):
                cost += i*j*log(p)*max(0,min(h,t/q)-max(l,r/q))
    return cost/(2*R)

def gain(i,c,w):
    # Normalized weight w at depth c, actual weight c*w.
    value = -w*charge[i]
    for u,v,j in bands:
        d = one if j==1 else 1-one/c
        x = max(u,min(v,d/w))
        z = max(u,min(v,(2-d)/w))
        value += j*(w*log(x/u)+d*(1/x-1/z)+2*(1/z-1/v)-w*log(v/z))/2
    return value/R

def numerical_check():
    assert 1 < L/4 < a < b/2 < 2 and 1 < b/3 < a < L/3 < 3 and 4 < L < 5
    g = [gain(i,3,w) for i,w in enumerate(map(F,(".4005",".2645")))]
    assert min(x.lo for x in g) > 0
    s = 3*sum(g)
    e = 3*sum(gain(i,4,w) for i,w in enumerate(map(F,(".41046",".28014"))))-s
    phi = phi_upper()
    assert s.lo > F("1.162262") and e.lo > F(".076278") and phi.hi < -F(".295238")
    B2,E2,D2 = 6/R,24/R*(1/(2*a)-1/b),24/R*(F(1,4)-1/L)
    B3 = 24/R*(F(1,3)-1/L-(1/b-1/(3*a))/2)
    P,Q = {},{}
    for m in [0,3,4,5,6,7]:
        if m == 0:
            w,k,z,c = F(3,16),F(0),F(3,4),F(3,4)
        elif m == 3:
            w,k,z,c = 1/(2*b),F(1,2),one,one
            assert b*w <= F(1,2)
        else:
            w,k,z,c = F(1,4),F(1,4),min(1,F(m-2,4)),one
        assert 4*w <= c and w*L/4 <= c-F(1,2)
        U = z*D2+24*w/R*(log(16*a/(L*b))/2+k*log(b/(2*a))-short)
        if m == 0:
            P[m] = 24*lam-B2-E2-D2-U
        elif m == 3:
            P[m] = 3*s+12*lam-B2-E2/2-D2-U
        elif m < 7:
            P[m] = m*s-B2-D2-U
        else:
            P[m] = 4*s-3*(B2+D2+U)/4
    Q[0] = interval(24*lam-B3)
    for n,w0,w1 in [(3,26777,24951),(4,38818,27224),(5,40626,29052),(6,41333,30561)]:
        c0,c1 = n-F(3,2),n-F(1,2)
        g0,g1 = gain(0,c0,F(w0,100000)),gain(1,c1,F(w1,100000))
        Q[n] = 21*lam+n*s-3*(c0*g0+c1*g1)-F(3,2)-3*B3/4
        if n == 6:
            assert (3*(g0+g1)-s).lo > 0
    pbound = dict(zip(P,map(F,("-.29637","-.63210","-2.1","-1.55793","-.64686","-1.06628"))))
    qbound = dict(zip(Q,map(F,("5.77417","5.72489","5.30299","4.96399","4.68870"))))
    for m,h in P.items():
        assert h.hi < pbound[m], ("P",m,h.hi)
    for n,h in Q.items():
        assert h.hi < qbound[n], ("Q",n,h.hi)
    # Rouché remainders on A >= 2^82.
    r = F(2000,64*2**82)
    assert r < F(1,10**18)
    assert (1+F(1,10**6))*(9+F(1,10**6))**3 < 730
    assert ((F(".0214")-r-F(3,10**6))/9)**9 > F(730,64*2**82)
    # Check both cutoffs against all pairs of exceptional valuations.
    for m in P:
        for n in Q:
            h = ((6+pbound[m])*log(2)+(6+qbound[n])*log(3)-24*F(".295238")+F(".0214"))
            rate = F(".162262")*log(2)
            assert (h/rate).hi < F("87.351")
            if m not in (0,3,6):
                assert (h/rate).hi < F("82.62")
            elif n not in (0,3):
                assert (h/rate).hi < F("82.76")
            else:
                assert ((h-4*F(".076278")*log(5))/rate).hi < F("82.985")
    print("30 exceptional valuation cells verified. General bound 87.351 bits, noncube bound 82.985 bits.")

def primes_through(b):
    a = bytearray([1])*(b+1)
    for j in range(2,isqrt(b)+1):
        if a[j]:
            a[j*j::j] = bytes(1+(b-j*j)//j)
    return [p for p in range(2,b+1) if a[p]]

def icbrt(x):
    a,b = 0,1
    while b**3 <= x:
        b *= 2
    while b-a>1:
        c = (a+b)//2
        if c**3 <= x:
            a = c
        else:
            b = c
    return a

def is_powerful(x, primes):
    assert x>0
    for p in primes:
        if p**5 > x:
            # At most four factors remain, counted with multiplicity.
            return isqrt(x)**2 == x or icbrt(x)**3 == x
        if x%p == 0:
            x //= p
            if x%p:
                return False
            while x%p == 0:
                x //= p
    raise ArithmeticError("increase the trial division limit")

def cubes():
    # For z^3 + d = t*q, t=z+d and q=z^2-d*z+1, gcd(t,q)=gcd(t,3).
    # If 3 divides t, q has exactly one factor 3. Hence t must be
    # powerful away from 3, and q/gcd(t,3) must be powerful.
    limit = 2**30
    pp = primes_through(4200)
    assert pp[-1]**5 > limit**2 + limit + 1
    hits = []
    counts = {-1:0,1:0}
    for k in (1,3):
        for v in range(1,icbrt(limit//k)+1):
            if any(v%(i*i) == 0 for i in range(2,isqrt(v)+1)):
                continue
            y = k*v**3
            for u in range(1,isqrt(limit//y)+1):
                t = y*u*u
                if k==3 and t%9==0:
                    continue
                for d in (-1,1):
                    z = t-d
                    if not 2<=z<limit:
                        continue
                    counts[d] += 1
                    q = z*z-d*z+1
                    if is_powerful(q//gcd(t,3),pp):
                        hits.append((z,d))
    assert sorted(hits) == [(2,1),(23,1)]
    assert 2**3+1 == 3**2 and 23**3+1 == 2**3*3**2*13**2
    print("Cubic base bound",limit,"candidate counts by sign",counts,"hits",sorted(hits))

if __name__ == "__main__":
    numerical_check()
    cubes()
