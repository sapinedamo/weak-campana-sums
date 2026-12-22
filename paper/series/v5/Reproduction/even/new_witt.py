"""Dyadic three-slot estimate on the even pole at n=7."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(sys.argv[1]).resolve()))
from bounds import *
from core import fmt
assert __debug__
L,a,b,w,v=map(F,['5','1.13864','2.0467','.3692','.28053'])
R=1-1/L+1/a-1/b
d=L/4;lam=(1/a-1/b)/R
assert 1<b/2<a<d and a<L/3<b<3
g=lambda h,u,i:gain(L,a,b,F(u),[S0,S1][i],F(h))
s=3*(g(2,w,0)+g(2,v,1))
Q3=((1-1/a)/2+1/a-3/L)/(3*R)
b3=6*lam-12*Q3
T=12*cost(L,a,b)/ln(2)+(3+b3)*lg(3)
Q=(1-1/a)/4+3*(1/a-1/d)/4+(1/d-F(1,2))/2
D=F(7,6)
B2=12*(D*(1/a-F(1,2))-Q)/R-2
V=T+B2
print('s T B2 V',*map(fmt,[s,T,B2,V]))
delta=(ln(L/(3*a))/20+ln(3/b)/20-S0/10)/R
B6=6*s-3-9*g('1.5','.313',0)-15*g('2.5','.309',1)
B7=9*g(2,w,0)+3*g(2,v,1)-3
print('three',*[fmt((b3-B)*lg(3)) for B in [B6,B7]])
for k,u,t in [('2.5','.407','.309'),('3','.429','.319'),('3.5','.444','.319'),('1000000','.51','.32')]:
    print(k,fmt(3*(g(k,u,0)+g(k,t,1))-s))
print('gain over old profile (a=83,110,121)',*[fmt(F('1.460')-V+(s-F('1.036509'))*hh) for hh in [83,110,121]])
def mark(H,t,f,i,u=0):
    H,t,f=map(F,[H,t,f]); slope=3*f*H
    assert 0<H-slope*a<=H-slope<=1
    bonus=H*(1-1/a)-slope*ln(a)+(1/a-3/L if u else 0)
    return H*g(H/(H-t),f,i)+bonus/(3*R)
P4=(3+b3-4*s+6*(-lam/2+Q3+delta+mark('1.5',1,'.2814',1)))*lg(3)
P5=(3+b3-5*s+6*(mark(1,0,'.2763',0,1)+mark(2,1,'.2652',1)))*lg(3)
print('P4 P5',fmt(P4),fmt(P5))


rho=F('.0361402')
boundV=F('1.399033')
assert s.lo>1+rho and V.hi<boundV
assert P4.lo>F('.56819') and min(P5.lo,*[((b3-B)*lg(3)).lo for B in (B6,B7)])>F('1.448')
assert (3*(g('2.5','.407',0)+g('2.5','.309',1))-s).lo>F('.06628')
assert (3*(g('1000000','.51',0)+g('1000000','.32',1))-s).lo>F('.168')
excess=(3*(g('3','.429',0)+g('3','.319',1))-s).lo
assert excess>F('.09618')
assert min(5*F('.06628')*lg(7).lo,6*F('.09618')*lg(5).lo,5*F('.168')*lg(5).lo)>F('.9303')
assert D*(1/a-F(1,2)) < D*(1/a-1/b)
assert (1+rho-F('1.036509'))*121+F('1.460')-boundV>F('.016')
for P,E,i,A,C in [(0,0,467844,'121.310','114.172'),
  ('.56819',0,383632,'114.228','108.374'),
  ('.9303',0,334889,'110.273','105.163'),
  (0,7*F('.046')*lg(11).lo,502692,'118.334','110.663')]:
    tau,M=rows[2][2:]
    J,H=arch(i)
    x,y=F(i,65536)+(M+J-F(E))/tau,(boundV+H-F(P))/rho
    assert max(x,y)<F(A) and max(x,y)-F(i,65536)<F(C)
    print('i',i,'a <',A,'c <',C)
