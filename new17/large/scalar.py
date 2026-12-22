"""Rational enclosure of the Gaussian coefficients adapted from frontier8/compare/dihedral.py."""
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
    assert 2<L<=5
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

def gaussian():
 L,a,b,w,v=map(F,['2.694','1.095','2.57','.590','.496'])
 R=1-1/L+1/a-1/b
 lam=(1/a-1/b)/R
 Q=(F(1,2)+1/(2*a)-1/b-1/L)/R
 g0=gain(L,a,b,w,I(0),F(5))
 g1=gain(L,a,b,v,ln(2)/2,F(5))
 phi=cost(L,a,b)/ln(2)
 for name,z,v in [('R',R,'1.152941702'),('lambda',lam,'.454608373'),('Q',Q,'.170278078'),('g0',g0,'.364843761'),('g1',g1,'.201875723'),('s5',2*(g0+g1),'1.133438968')]:
    check(name,z,F(v)-F(1,10**9),F(v)+F(1,10**9))
 assert phi.hi < F('-.643936768')
 print('Phi/log 2 < -.643936768')
if __name__=='__main__':check_gamma();gaussian()
