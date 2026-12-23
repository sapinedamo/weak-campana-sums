"""Rational enclosures for the six comparison rows in Simple prime divisors of equal powers."""
from fractions import Fraction as F
from functools import lru_cache
from math import floor,ceil
GRID=10**28
def i(x): return x if isinstance(x,I) else I(F(x),F(x))
class I:
    def __init__(self,l,h):self.l,self.h=l,h;assert self.l<=self.h
    def __add__(self,b):
        b=i(b);return I(self.l+b.l,self.h+b.h)
    __radd__=__add__
    def __neg__(self):return I(-self.h,-self.l)
    def __sub__(self,b):return self+-i(b)
    def __rsub__(self,b):return i(b)+-self
    def __mul__(self,b):
        b=i(b);p=[x*y for x in (self.l,self.h) for y in (b.l,b.h)]
        return I(min(p),max(p))
    __rmul__=__mul__
    def __truediv__(self,b):
        b=i(b);assert b.l>0
        return self*I(1/b.h,1/b.l)
    def __rtruediv__(self,b):return i(b)/self
@lru_cache(None)
def reduced(x):
    assert 1<=x<=2
    t=(x-1)/(x+1)
    s=sum(2*t**j/j for j in range(1,84,2))
    d=2*t**85/(85*(1-t*t))
    return I(F(floor(s*GRID),GRID),F(ceil((s+d)*GRID),GRID))
@lru_cache(None)
def log(x):
    x=F(x);assert x>0
    j=0
    while x>2:x/=2;j+=1
    while x<1:x*=2;j-=1
    return reduced(x)+j*reduced(F(2))
def atan(d,n):return sum(F((-1)**k,(2*k+1)*d**(2*k+1)) for k in range(n))
N=300000
gamma=F(sum(10**15//r for r in range(1,N+1)),10**15)-log(N)-F(1,N)
pi=16*atan(5,16)-4*atan(239,5)
assert 2*pi>F('6.283185307')
G=F('2.41509')
assert (gamma+log(F('6.283185307'))).l>G
L,a,b,w0,w1=map(F,('4.22','1.41','3.999','.412','.294'))
assert 1<L/4<a<b/2<2 and 1<b/3<L/3<a
R=1-1/L+1/a-1/b
lam=(1/a-1/b)/R
Q2=(F(1,2)-1/L+1/(2*a)-1/b)/R
Q3=(F(1,3)-1/(2*b)-1/(2*L))/R
parts=[(1/L,1/b,1),(1/b,1/a,2),(1/a,F(1),1)]
def f(x):return x*log(x) if x else F(0)
cost=0
for l,h,k in parts:
    cost+=F(k*k,2)*(f(h)-f(l)-f(h-l)-(h-l)*G)
    for r,t,j in parts:
        if h<=r:cost-=F(k*j,2)*(f(t-l)-f(r-l)-f(t-h)+f(r-h))
        cost+=F(k*j,4)*(f(h+t)-f(h+r)-f(l+t)+f(l+r))
        for p,v in ((2,2),(3,3),(2,4)):
            cost+=k*j*log(p)*max(0,min(h,t/v)-max(l,r/v))
phi=cost/(2*R)
def gain(w,S):
    total=-w*S
    for l,h,k in parts:
        left=1/h;right=1/l
        cuts=[1/w] if k==1 else [F(2,3)/w,F(4,3)/w]
        divisions=[left]+[x for x in cuts if left<x<right]+[right]
        lines=[(0,w/2),(1,-w/2)] if k==1 else [(0,w),(F(2,3),0),(2,-w)]
        for r,t in zip(divisions,divisions[1:]):
            A,B=min(lines,key=lambda pair:pair[0]+pair[1]*(r+t)/2)
            total+=A*(1/r-1/t)+B*log(t/r)
    return total/R
g0=gain(w0,log(2)/2-log(3)/4)
g1=gain(w1,log(2)/2+log(3)/4)
s=3*(g0+g1)
b3=6*lam-12*Q3
assert (9*g0+3*g1+4*lam-3).h<b3
def check(name,x,lo,hi):
    x=i(x);lo=F(lo);hi=F(hi)
    assert lo<x.l<=x.h<hi,(name,x.l,x.h)
    print(name,'in',lo,hi)
for name,x,lo,hi in [
    ('g0',g0,'.275381','.275382'),('g1',g1,'.114575','.114576'),
    ('s',s,'1.169871','1.169872'),('lambda',lam,'.375683','.375684'),
    ('Q3',Q3,'.073489','.073490'),('Phi+',phi,'-.340148','-.340147'),
    ('12lambda',12*lam,'4.508207','4.508208'),('b3',b3,'1.372224','1.372225')]:
    check(name,x,lo,hi)
for index,(b2,ceiling) in enumerate(zip(
    [10*lam,6*lam,2*lam,0,12*lam-12*Q2,14*lam-12*Q2-2,12*lam],
    ['66.06','57.21','48.36','43.94','49.23','41.88','70.49']),1):
    bound=(6*log(F(21,10))+12*phi+(3+b3)*log(3)+b2*log(2))/((s-1)*log(2))
    assert bound.h<F(ceiling)
    print('row',index,'upper',ceil(bound.h*10**6),'/ 1000000 <',ceiling)
