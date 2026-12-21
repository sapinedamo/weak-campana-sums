"""Supplementary reciprocal bounds for odd inputs. Python 3.10 or later."""
from core import *
from math import log2
def row14(params,sig):
    L,a,b,w,v=map(F,params.split())
    assert 1<L/4<a<b/2<2 and 1<b/3<a<L/3<3 and L<5
    R=1-1/L+1/a-1/b
    lam=(1/a-1/b)/R
    Q=(F(1,2)-1/L+1/(2*a)-1/b)/R
    Q3=(F(1,3)-1/(2*b)+1/(6*a)-1/L)/R
    b3=6*lam-12*Q3
    def g(j,h):return gain(L,a,b,[w,v][j],[S0,S1][j],F(h,2))
    s=3*(g(0,7)+g(1,7))
    for e in range(7,11):
        beta=3*((e-3)*g(0,min(7,e-3))+(e-1)*g(1,min(7,e-1)))+3-e*s+b3
        print('at three',e,fmt(beta))
        assert beta.lo>F('.35')
    T=24*cost(L,a,b)/ln(2)+(6+2*b3)*lg(3)+6*lg(F('4.5366'))
    f=lambda x:x*ln(x)
    B=[(1/L,1/b,1),(1/b,1/a,2),(1/a,F(1),1)]
    D=sum(F(i*j,4)*(f(h+t)-f(h+r)-f(l+t)+f(l+r)) for l,h,i in B for r,t,j in B)
    saving=12*D/(R*ln(2)) if sig else 0
    delta=24/R*((1-4/L)/8+(ln(4*a/L)+ln(4/b))/16-S0/8)
    M=T+24*(F(3,2)*lam-Q)-delta-saving
    print('s,T,U,M',*map(fmt,(s,T,saving,M)))
    return F((s.lo-1)*10**7//1,10**7),F(ceil(M.hi*10**6),10**6)
from forward import forward
def check(M,V,rho,sf,sign):
 def crossing(i):
    X,Y=bound(M,V,rho,i,sign)
    return X,Y*F('.036509')/sf
 l,h=0,25*65536
 while l+1<h:
    j=(l+h)//2
    X,Y=crossing(j)
    if X<Y:l=j
    else:h=j
 T,i=min((max(crossing(k)),k) for k in (l,h))
 A=F(ceil(100*T),100)
 C=F(ceil(100*(T-F(i,65536))),100)
 print(sign,i,float(A),float(C),fmt(T))
 assert T<A and T-F(i,65536)<C
 return i,A,C
for profile,direct,sig in [('4.646 1.33334 3.99999 .41436 .30841','1.13726 .37145 .28224 .13798',0),('4.796 1.33334 3.99999 .41107 .30351','1.14279 .37100 .28190 .13764',1)]:
 rho,M=row14(profile,sig)
 sf,V=forward(direct)
 print(float(rho),float(M),float(sf),float(V))
 for sign in range(sig,2):
    check(M,V,rho,sf,sign)
