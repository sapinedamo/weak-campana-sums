"""Order five at the larger fourth-full input. No search is used."""
from core import *
L,a,b,w,v=map(F,'5 1.119148 2 .37295 .28338'.split())
R=1-1/L+1/a-1/b
lam=(1/a-1/b)/R
Q3=((1-1/a)/2+1/a-3/L)/(3*R)
b3=6*lam-12*Q3
def g(h,u,i):return gain(L,a,b,F(u),[S0,S1][i],F(h))
s=3*(g(2,w,0)+g(2,v,1))
T=12*cost(L,a,b)/ln(2)+(3+b3)*lg(3)
H=F(5,2)
J=6*(local(H*F('.33357'),S0,L,a,b,R,5,True)+local(F(0),S1,L,a,b,R,5,True))
V=T+5*s-J
delta=(ln(L/(3*a))/20+ln(F(3,2))/20-S0/10)/R
B4=4*s-3+3*lam-6*Q3-9*g('1.5','.231',1)-6*delta
B5=5*s-3-6*g(1,'.313',0)-12*g(2,v,1)
B6=6*s-3-9*g('1.5','.313',0)-15*g('2.5','.309',1)
B7=9*g(2,w,0)+3*g(2,v,1)-3
for B in [B4,B5,B6,B7]:assert ((b3-B)*lg(3)).lo>F('.21')
extra=3*(g('2.5','.407',0)+g('2.5','.309',1))-s
assert extra.lo>F('.0635') and 5*extra.lo*lg(5).lo>F('.21')
assert s.lo>F('1.037203') and V.hi<F('.108193')
assert T.hi<F('1.413381') and J.lo>F('6.49120')
print('s T J V extra',*map(fmt,[s,T,J,V,extra]))
print('three',*[fmt((b3-B)*lg(3)) for B in [B4,B5,B6,B7]])
L,a,b=map(F,'4.9999 1.3175 3.9524'.split())
R=1-1/L+1/a-1/b
f=lambda x:x*ln(x)
bands=[(1/L,1/b,1),(1/b,1/a,2),(1/a,F(1),1)]
D=sum(F(i*j,4)*(f(h+t)-f(h+r)-f(l+t)+f(l+r)) for l,h,i in bands for r,t,j in bands)
U=12*D/(R*ln(2))
assert U.lo>F('5.406408') and F('18.541523')-U.lo<F('13.135115')
print('signed saving',fmt(U))
for ep,M,V,k,a,c in [
 (0,'18.541523','.108193',217985,'115.21','111.88'),
 (1,'18.541523','.108193',225003,'115.98','112.55'),
 (1,'13.135115','.108193',352110,'95.91','90.54'),
 (1,'12.350755','.108193',373016,'93.29','87.60'),
 (1,'13.135115','-.101807',325928,'93.79','88.82')]:
    x,y=bound(M,V,'.18080513',k,ep,'.037203')
    A=max(x,y);C=A-F(k,65536)
    assert A<F(a) and C<F(c)
    print('cut',ep,k,float(A),float(C))
