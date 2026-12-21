"""Rational enclosure of the dihedral comparison coefficients.
Used by budget.py, direct.py and reflect.py. Keep assertions enabled.
"""
from fractions import Fraction as F
from functools import lru_cache
if not __debug__:
    raise RuntimeError("run without -O so all comparisons are checked")
GRID = 10**28

class I:
    def __init__(self, lo, hi=None):
        self.lo = F(lo)
        self.hi = self.lo if hi is None else F(hi)
        assert self.lo <= self.hi
    def __add__(self, y):
        b = interval(y)
        return I(self.lo+b.lo,self.hi+b.hi)
    __radd__ = __add__
    def __neg__(self):
        return I(-self.hi,-self.lo)
    def __sub__(self, y):
        return self+(-y)
    def __rsub__(self, y):
        return y+(-self)
    def __mul__(self, y):
        b = interval(y)
        v = [u*w for u in (self.lo,self.hi) for w in (b.lo,b.hi)]
        return I(min(v),max(v))
    __rmul__ = __mul__
    def __truediv__(self, y):
        b = interval(y)
        assert b.lo>0
        return self*I(1/b.hi,1/b.lo)
    def __rtruediv__(self,y):
        return interval(y)/self

def interval(x):
    return x if isinstance(x,I) else I(x)

@lru_cache(maxsize=None)
def corelog(x):
    assert 1 <= x <= 2
    t = (x-1)/(x+1)
    v = 2*sum(t**j/j for j in range(1,84,2))
    e = 2*t**85/(85*(1-t*t))
    return I(F((v*GRID)//1,GRID),F(-((-(v+e)*GRID)//1),GRID))

@lru_cache(maxsize=None)
def ln(x):
    x = F(x)
    assert x>0
    n = 0
    while x>=2:
        x/=2
        n+=1
    while x<1:
        x*=2
        n-=1
    return n*corelog(F(2))+corelog(x)

def check(label,x,lo,hi):
    x = interval(x)
    assert F(lo)<x.lo and x.hi<F(hi), label
    print(lo,'<',label,'<',hi)

def atan(q,n):
    return sum(F((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(n))

def check_gamma():
    N = 300000
    partial = F(sum(10**15//j for j in range(1,N+1)),10**15)
    pi_low = 16*atan(5,16)-4*atan(239,5)
    assert 2*pi_low>F('6.283185307')
    assert (partial-ln(N)-F(1,N)+ln(F('6.283185307'))).lo>F('2.41509')

def cost(L,a,b):
    R = 1-1/L+1/a-1/b
    def f(x):
        return x*ln(x) if x else I(0)
    bands = [(1/L,1/b,1),(1/b,1/a,2),(1/a,F(1),1)]
    assert 4<L<=5
    val = I(0)
    for l,h,i in bands:
        val += F(i*i,2)*(f(h)-f(l)-f(h-l)-(h-l)*F('2.41509'))
        for r,t,j in bands:
            if h<=r:
                val -= F(i*j,2)*(f(t-l)-f(r-l)-f(t-h)+f(r-h))
            val += F(i*j,4)*(f(h+t)-f(h+r)-f(l+t)+f(l+r))
            for p,pe in [(2,2),(3,3),(2,4)]:
                val += i*j*ln(p)*max(0,min(h,t/pe)-max(l,r/pe))
    return val/(2*R)

def gain(L,a,b,w,S,h):
    R = 1-1/L+1/a-1/b
    ans = -S*w
    for l,r,o in [(F(1),a,1),(a,b,2),(b,L,1)]:
        def clamp(x):
            return min(r,max(l,x))
        if o==1:
            t = clamp(1/w)
            ans += w/2*(ln(t/l)-ln(r/t))+1/t-1/r
        else:
            c = 1-1/h
            t = clamp(c/w)
            u = clamp((2-c)/w)
            ans += w*(ln(t/l)-ln(r/u))+c*(1/t-1/u)+2/u-2/r
    return ans/R


# Affine arithmetic from R11 frontier6/sixforward/joint.py
class Line:
 def __init__(self,k=0,t=0): self.k=F(k);self.t=F(t)
 def __add__(self,v):
  return Line(self.k+v.k,self.t+v.t) if isinstance(v,Line) else Line(self.k,self.t+v)
 __radd__=__add__
 def __neg__(self):return Line(-self.k,-self.t)
 def __sub__(self,v):return self+(-v)
 def __rsub__(self,v):return v+(-self)
 def __mul__(self,t):return Line(self.k*t,self.t*t)
 __rmul__=__mul__
 def __truediv__(self,t):return Line(self.k/t,self.t/t)
 def __lt__(self,v):
  d=self-v
  if d.k and left< -d.t/d.k < right:pending.add(-d.t/d.k)
  return d.k*(left+right)+2*d.t < 0
 def __gt__(self,v):return (-self)<(-v)

# Cubic root enclosures from R11 frontier11/seven/verify.py
def upperroot(a,b):
    # Return strict upper bound on largest root of (g^3-3ag)^2=4b
    def valid(g):return g**3-3*a*g>0 and (g**3-3*a*g)**2>4*b
    l,h=0,64*10**8
    assert valid(F(h,10**8))
    while l+1<h:
        j=(l+h)//2
        if valid(F(j,10**8)):h=j
        else:l=j
    return F(h,10**8)
def cbrt(x):
    l,h=0,10**12
    assert 0<x<1
    while l+1<h:
        j=(l+h)//2
        if F(j,10**12)**3>x:h=j
        else:l=j
    return F(h,10**12)
def lgup(x):
    assert x>1
    return (ln(x)/ln(2)).hi
from math import isqrt
S0,S1=ln(2)/2-ln(3)/4,ln(2)/2+ln(3)/4
def local(w,S,L,a,b,R,n,forward=False):
    global left,right,pending
    H=F(n if forward else n-2,2)
    d=H-1-(n%2)
    assert 0<=w and 2*w<=H
    acc=-w*S
    if forward=="wide":
        assert 1<a<b/2<L/4<2
        orbits=[(1,a,1,2,1),(a,b/2,2,2,1),(b/2,L/4,2,1,1),(L/4,2,2,1,0)]
    elif forward:
        orbits=[(1,a,1,1,1),(a,L/4,2,1,1),(L/4,2,2,1,0)]
    else:
        orbits=[(1,L/4,1,2,1),(L/4,a,1,2,0),(a,b/2,2,2,0),(b/2,2,2,1,0)]
    for l,h,i,j,t in orbits:
        jobs=[(F(l),F(h))]
        while jobs:
            left,right=jobs.pop()
            pending=set()
            x=Line(w)
            p=min(1,2*(H-x))
            b1=max(F(0),p+2*x-H)
            val=x/2+(min(H,p+2*x)-x)/2
            if j==2:
                g=min(H,1+2*x)
                val+=(min(g,d+b1)-x)/2
                if n%2:b1=max(b1,g-d)
            if i==2:
                q0=min(F(1),max(F(0),H-2*x-1+b1))/2
                val+=min(x+q0,d+min(F(1),b1)/2)-x/2
            if t:
                v1=H-2*x+b1
                r=min(1,H-x+min(F(1),b1)/2)
                Z=max(min(1,2*v1),min(2,4*r,2*min(2*r,v1)-1))
                val+=(min(4*x+Z,H+min(1,2*b1))-2*x)/4
            if pending:
                pts=[left]+sorted(pending)+[right]
                jobs+=list(zip(pts,pts[1:]))
                continue
            acc+=val.k*ln(right/left)+val.t*(1/left-1/right)
    return acc/R
def lg(x):return ln(x)/ln(2)
def fmt(x):return round(float(interval(x).hi),9)
check_gamma()
# Upward rational bounds on the real terms used by DyadicCuts.lean.
LEAN_REAL={
    235288:(19139305,41349976),
    228671:(18005416,41086228),
    364613:(33843487,34007180),
    362062:(33408691,33905943),
    467745:(46872295,29934895),
    466634:(46682781,29890801)}
def bound(M,V,rho,i,sign,forward='.036509'):
    z=1<<(i//256+256*128)
    for _ in range(8):z=isqrt(z)
    q=1<<(256*128+i%256)
    for _ in range(8):q=isqrt(q)
    for _ in range(8):q=isqrt(q<<128)
    U=F((z+1)*(q+2),1<<256)
    r=F(1<<256,z*q)
    G=upperroot(1,4*U+2*sign)
    H=upperroot(cbrt(r),1+sign*r)
    X=F(i,65536)+(F(M)+6*lg(2*G/F('4.5366')).hi)/F(rho)
    Y=(F(V)+6*lg(H).hi)/F(forward)
    return X,Y
