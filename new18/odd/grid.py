"""Interval proof for the upper odd sum band using the R17 comparisons."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'new17'/'six'))
from core import F,bound
from math import log2,sqrt,isqrt,gcd
def squarefree(n):
    for a in range(2,isqrt(n)+1):
        if n%(a*a)==0: return False
    return True

def G(b):
    t=(sqrt(b)+sqrt(b-1))**(1/3)
    return t+1/t
def f(a,u):
    x=2**-u
    return 6*log2((1+sqrt(1+x))**(1/3)+x**(1/3)/(1+sqrt(1+x))**(1/3)) +2.1261-.036509*a
def r(c,u):
    return 15.348424-1.177867+6*log2(2*G(4*2**u+2)/4.5366)-.17982055*c
def root(f):
    l,h=0,15
    for _ in range(25):
        t=(l+h)/2
        if f(t)>0:l=t
        else:h=t
    return int(65536*(l+h)/2)
def rev(i):return bound('14.170557','2.12610','.17982055',i,1)[0]
def front(i):return bound('14.170557','2.12610','.17982055',i,1)[1]
def rt(num,shift,exp,coeff=1):
    z=max(1,int(2**(num/shift/exp)/coeff**(1/exp)))
    A=1<<num
    assert z>=1 and (coeff*(z-1)**exp)**shift<A
    if (coeff*z**exp)**shift<A: z+=1
    assert (coeff*(z-1)**exp)**shift<A<=(coeff*z**exp)**shift
    return z
def generate():
    assert rev(622592)<127
    assert F('127')-F(622592,65536)==F('117.5')
    # Generate a superset of the upper odd band, trimming only on c for a<127.48.
    b=11**7
    for i in range(127*128,128*128):
        a0,a1=F(i,128),F(i+1,128)
        q0=root(lambda u:-r(float(a1)-u,u))-2
        q1=root(lambda u:f(float(a0),u))+2
        assert rev(q0)<a1 and front(q1)<a0
        t=65536
        c0=a0-F(q1,t)
        if a1<=F('127.48'): c0=max(c0,F('117.5'))
        c1=a1-F(q0,t)
        if c0>=c1: continue
        lo=rt(i,128,4);hi=rt(i+1,128,4)
        # Check the lower and upper C endpoints by explicit integer powers.
        l=int(2**(float(c0)/6)/b**(1/6))
        h=1+int(2**(float(c1)/6)/b**(1/6))
        assert l>0 and (b*l**6)**c0.denominator <= 1<<c0.numerator
        assert (b*h**6)**c1.denominator >= 1<<c1.numerator
        yield i,q0,q1,lo,hi,l,h
if __name__=='__main__':
    for row in generate(): print(*row,flush=True)
