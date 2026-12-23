#!/usr/bin/env python3
"""Directed calculation for the progression profile. Adapted from unit-gap/degree48.py.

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
one, a, b, last = F(1), F(13,5), F(9), F(52,5)
bands = ((one,a,1),(a,b,2),(b,last,1))
inv = [(1/y,1/x,F(j)) for x,y,j in bands]
R = sum((h-l)*j for l,h,j in inv)
R2 = sum((h-l)*j*j for l,h,j in inv)
lam = (1/a-1/b)/R
B = sum(j*log(y/x) for x,y,j in bands)

assert (R,lam)==(F(551,468),F(128,551))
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
assert slack.lo > F(".51821") and Phi.hi < F("0.138871169")
for name, x in (("C",C),("D+",Dplus),("Scalar contact",contact),
                ("Phi",Phi),("Unstable margin R Phi - contact + BR/4",slack)):
    print(name, x)


def slope(d,w=F(867,5000)):
    # Lower envelope of a finite family of affine functions on each band.
    counter = I(0)
    for l,h,j in bands:
        lines = [(w/2, F(0)),(-w/2, F(1))] if j==1 else [
            (w,F(0)),(-w,F(2)),(F(0),d)]
        edges = sorted({l,h} | {x for m,c in lines for n,e in lines
                                if n!=m and l<(x:=(c-e)/(n-m))<h})
        for x,y in zip(edges,edges[1:]):
            m,c = min(lines, key=lambda z: z[0]*(x+y)/2+z[1])
            counter += m*log(y/x)+c*(1/x-1/y)
    return 12*(counter-log(2)*w)/R


s = slope(F(2,3))
s34 = slope(F(3,4))
assert s34.lo>F("1.42104825") and s34.hi<F("1.42104826") and s34.lo>s.hi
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
assert p2=={'1122':F(52,551),'1121':F(56,551),'122':F(126,551)}
assert p3=={'121':F(63,551),'12':F(225,551),'22':F(24,551)}
def loss2(c,D):
    tab={j:min(save2(j,seq,c,F(D),k) for k in range(8))
             for j,seq in zip(('1122','1121','122'),('322103','32210','22110'))}
    print('2',c,D,'in 128ths',*[tab[j]*128 for j in tab])
    return lam*D-sum(p2[j]*v for j,v in tab.items())
def loss3(D):
    assert D>=F(1,2)
    return lam*D-p3['121']*min(D/3,F(2,9))-p3['12']/6-p3['22']/3
def up(*xs):
    print('upper bounds',*[box(x) for x in xs])
    return max(box(x).hi for x in xs)
def m2():
    s=s34
    z=slope(F(5,6),F(1,6))
    print('simple at least 3',z)
    assert z.lo>F("1.48017141")>s.hi
    L=loss2(F(1),0)
    return up(4*s+48*loss2(F(3,4),0),6*s+48*L,8*s-3*z+36*L-F(3,2)/R)
def m3():
    s=s34
    z=slope(F(5,6),F(1,6))
    return up(4*s-3*z+36*loss3(F(4,3))-1/R,48*loss3(F(9,8)))
dy=m2(); tr=m3()
pole2={k:48*loss2(F(6-k,16),1)-k for k in [2,4]}
pole3={k:12*loss3(F(3,2)-F(k,12))+36*loss3(F(5,2)-F(6+k,36)) for k in [2,4]}
dyG=up(dy,2*s34+48*loss2(F(1,2),1),48*loss2(F(3,8),1))
trG=up(tr,12*loss3(F(17,12))+36*loss3(F(61,36)),
       2*s34-slope(F(1,2),F(1,6))+36*loss3(F(5,3)))
print('pole2',pole2,'pole3',pole3)
assert dy<F('-2.84213') and dyG<F('.96914') and tr<F('7.65748') and trG<F('12.93648')
assert pole2=={2:F(-1480,551),4:F(-2015,551)} and pole3=={2:F(9688,551),4:F(9176,551)}
for d,g in [(d,g) for d in range(1,25) for g in (1,4,9) if d%g==0]:
    v=d//g
    y=v
    k=j=0
    while y%2==0:y//=2;k+=2
    while y%3==0:y//=3;j+=2
    dyadic=96*lam-6 if k>=6 else pole2[k] if k else dyG if g==4 else dy
    ternary=pole3[j] if j else trG if g==9 else tr
    H=45
    while True:
       Y=F(2**(2*H),v*v)
       assert Y>2**58
       E=18*log(1+root_upper(F('11.4')/Y,18))+6*root_upper(32/Y,6)+32/Y
       numerator=(6+dyadic)*log(2)+ternary*log(3)+44*lam*log(y)+48*Phi+E
       if numerator.hi<2*H*(s34.lo-1)*log(2).lo:break
       H+=1
    print('d',d,'g',g,'H',H,'upper on log2(u)',(numerator.hi*100000//(2*(s34.lo-1)*log(2).lo)+1),'in 1e-5')
