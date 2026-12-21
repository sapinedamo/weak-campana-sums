"""Rational enclosure of the dihedral comparison coefficients.
Run python3 bounds.py without -O. No third-party packages.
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
    assert 4<L<5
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
    l,h=0,32*10**8
    while not valid(F(h,10**8)): h*=2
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
from math import isqrt, ceil
S0,S1=ln(2)/2-ln(3)/4,ln(2)/2+ln(3)/4
def local(w,S,L,a,b,R):
    global left,right,pending
    H=F(5,2)
    d=F(1,2)
    assert 0<=w and 2*w<H
    acc=-w*S
    for l,h,i,j,t in [(1,L/4,1,2,1),(L/4,a,1,2,0),(a,b/2,2,2,0),(b/2,2,2,1,0)]:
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
                b1=max(b1,g-d)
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
def row(k,params):
    L,a,b,w,v,x,y=map(F,params.split())
    assert 1<L/4<a<b/2<2 and 1<b/3<a<L/3<3 and L<5
    R=1-1/L+1/a-1/b
    lam=(1/a-1/b)/R
    Q=(F(1,2)-1/L+1/(2*a)-1/b)/R
    Q3=(F(1,3)-1/(2*b)+1/(6*a)-1/L)/R
    b3=6*lam-12*Q3
    def g(j,h):
        return gain(L,a,b,[w,v][j],[S0,S1][j],F(h,2))
    s=3*(g(0,k)+g(1,k))
    for e in range(k,k+4):
        f=6 if e==6 else min(k,e-3)
        beta=3*((e-3)*g(0,f)+(e-1)*g(1,min(k,e-1)))+3-e*s+b3
        print('at three',k,e,fmt(beta))
        assert beta.lo>F(('.387','.848','1.090','1.279')[e-k])
    for h,u,v,z in [(8,'.418','.317','.03468'),(9,'.421','.320','.05858'),
                    (10,'.423','.321','.07558'),(12,'.425','.323','.09759'),
                    (14,'.427','.324','.11080')]:
        extra=3*(gain(L,a,b,F(u),S0,F(h,2))+gain(L,a,b,F(v),S1,F(h,2)))-s
        assert extra.lo>F(z)
    def fs(h,u,v):
        return 3*(gain(F(5),F('1.134'),F(2),F(u),S0,F(h,2))+
                  gain(F(5),F('1.134'),F(2),F(v),S1,F(h,2)))
    base=fs(4,'.372','.2825')
    assert base.lo>F('1.036509')
    assert (fs(5,'.407','.309')-base).lo>F('.063')
    assert (fs(6,'.429','.319')-base).lo>F('.091')
    T=24*cost(L,a,b)/ln(2)+(6+2*b3)*lg(3)+6*lg(F('4.5366'))
    J=6*(local(x,S0,L,a,b,R)+local(y,S1,L,a,b,R))
    K=T+7*s-4+12*(F(3,2)*lam-Q)-J
    f=lambda x:x*ln(x)
    B=[(1/L,1/b,1),(1/b,1/a,2),(1/a,F(1),1)]
    D=sum(F(i*j,4)*(f(h+t)-f(h+r)-f(l+t)+f(l+r)) for l,h,i in B for r,t,j in B)
    saving=12*D/(R*ln(2))
    delta=24/R*((1-4/L)/8+(ln(4*a/L)+ln(4/b))/16-S0/8)
    M=T+24*(F(3,2)*lam-Q)-delta
    print('k,s,T,J,K,U,signed K,M,M-U,K/(s-1)',k,*map(fmt,(s,T,J,K,saving,K-saving,M,M-saving,K/(s-1))))
    return s,K,saving,M,J
check_gamma()
def bound(M,V,rho,i,sign):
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
    Y=(F(V)+6*lg(H).hi)/F('.036509')
    return X,Y
def decide(M,V,rho,sign):
    l,h=0,25*65536
    while l+1<h:
        j=(l+h)//2
        X,Y=bound(M,V,rho,j,sign)
        if X<Y:l=j
        else:h=j
    T,i=min((max(bound(M,V,rho,k,sign)),k) for k in (l,h))
    A=F(ceil(100*T),100)
    C=F(ceil(100*(A-F(i,65536))),100)
    print(M,V,rho,sign,i,float(A),float(C),flush=True)
    assert T<A and A-F(i,65536)<=C
    return i,A,C

