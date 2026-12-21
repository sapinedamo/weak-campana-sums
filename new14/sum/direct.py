"""Rational check of the order-five direct constant, rates, and sharp small-interval costs."""
from core import *
L,a,b,w,v=map(F,'5 1.134 2 .372 .2825'.split())
R=1-1/L+1/a-1/b
lam=(1/a-1/b)/R
Q3=((1-1/a)/2+1/a-3/L)/(3*R)
b3=6*lam-12*Q3
def rate(e,w,v):
    return 3*(gain(L,a,b,F(w),S0,F(e,2))+gain(L,a,b,F(v),S1,F(e,2)))
s=rate(4,w,v)
T=12*cost(L,a,b)/ln(2)+(3+b3)*lg(3)
assert F('1.036509')<s.lo<s.hi<F('1.036510') and T.hi<F('1.38283')
for e,u,j,gap in [(5,'.407','.309','.06313'),(6,'.429','.319','.09109'),(7,'.444','.319','.10714'),(8,'.455','.319','.11751'),(9,'.463','.319','.12466'),(10,'.47','.319','.12985'),(1000000,'.51','.319','.15656')]:
    g=rate(e,u,j)-s
    assert g.lo>F(gap)
    print('direct order, excess',e,fmt(g))
J=6*(local(F('.831'),S0,L,a,b,R,5,True)+local(F(0),S1,L,a,b,R,5,True))
V=F('1.38283')+5*F('1.036510')-J
print('s T J V',*map(fmt,[s,T,J,V]))
assert V.hi<F('.053')
L,a,b,w,v=map(F,'4.9999 1.3175 3.9524 .40264 .27746'.split())
R=1-1/L+1/a-1/b
lam=(1/a-1/b)/R
Q=(F(1,2)-1/L+1/(2*a)-1/b)/R
Q3=(F(1,3)-1/(2*b)+1/(6*a)-1/L)/R
b3=6*lam-12*Q3
s=rate(6,w,v)
T=24*cost(L,a,b)/ln(2)+(6+2*b3)*lg(3)+6*lg(F('4.5366'))
M=T+24*(F(5,4)*lam-Q)-3/R*(1-4/L)
extra=7*(rate(7,'.4078','.2973')-s)*lg(5)
print('r M E5',*map(fmt,[s-1,M,extra]))
assert s.lo>F('1.18080513') and M.hi<F('18.541523') and extra.lo>F('.78436')
