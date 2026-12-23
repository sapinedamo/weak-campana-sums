#!/usr/bin/env python3
"""Two relative profiles for powerful progressions.

Reconstruct the scalar costs, reciprocal-frequency contacts, stability
margins and unrestricted gap cutoffs. Uses the exact arithmetic and
propagation routines of bounds.py, degree48.py and gap_profiles.py.
All decisions use rational arithmetic. Run without -O, Python 3.10+.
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
def constants(a,b,last,mass,floor,cap):
    bands = ((one,a,1),(a,b,2),(b,last,1))
    inv = [(1/y,1/x,F(j)) for x,y,j in bands]
    R = sum((h-l)*j for l,h,j in inv)
    R2 = sum((h-l)*j*j for l,h,j in inv)
    lam = (1/a-1/b)/R
    B = sum(j*log(y/x) for x,y,j in bands)

    assert (R,lam)==mass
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
    assert slack.lo > floor and Phi.hi < cap
    for name, x in (("C",C),("D+",Dplus),("Scalar contact",contact),
                    ("Phi",Phi),("Unstable margin R Phi - contact + BR/4",slack)):
        print(name, x)


    return bands,R,lam,Phi

one = F(1)
print("Profile for steps through 24")
constants(F(13,5),F(9),F(52,5),(F(551,468),F(128,551)),F('.51821'),F('.138871169'))
print("Profile for arbitrary steps")
a,b,last = F(12,5),F(48,5),F(11)
bands,R,lam,Phi = constants(a,b,last,(F(215,176),F(11,43)),F('.55799'),F('.145624'))
def slope(d,w=F(1,6)):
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
assert s34.lo>F("1.45353920") and s34.hi<F("1.45353921") and s34.lo>s.hi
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
    # Zero-weight propagation at p=2.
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

assert 48*loss[F(3,8),1] < F("-1.1255")
assert (3*s-2*s34+36*L3(F(4,3))-1/R).hi<F("8.4665")
assert 12*L3(F(1,2))+36*L3(F(4,3)) < F('8.3659')
assert 48*L3(F(9,8)) < F('8.2326')
assert 7*(s34-s).hi < F('.617')
Phi = I(F('.145624'))
def cost(h,sigma):
    Y=F(2**h-1)
    error=18*log(1+root_upper(F("11.4")/Y,18))+6*root_upper(32/Y,6)+F(32,2**h)
    return F("4.8745")*log(2)+F("8.4665")*log(3)+48*Phi+error+sigma/Y-h*(sigma-1)*log(2)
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

extra = F(3)*(s34-s)-F(3)*(slope(F(5,6))-s34)
assert extra.hi<F('.083')
margin=cost(115,s34)+F('.083')*log(3)+44*lam*log(5)-F('1.20')*log(2)-5*(s34-1)*log(2)
print('Step five, margin at 60 bits',margin)
assert margin.hi<F('-.43504')
