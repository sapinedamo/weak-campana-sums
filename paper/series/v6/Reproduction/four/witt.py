"""Local valuation bounds and directed enclosures for the two even differences."""
from windows import *
from core import cost, gain, S0,S1,ln,fmt,local
# Prime 2: m=5, absolute weight w on short branches, 0 on long ones.
L,a,b,u,v,w=map(F,['5','1.119148','2','.37295','.28338','.7783'])
R=1-1/L+1/a-1/b
d=L/4
lam=(1/a-1/b)/R
q=F(5,4)/w
assert F(3,4)<w<1/a and 1<a<d<q<2 and 2*w<F(5,2)
def aff(l,r,A,B):
    return A*(1/l-1/r)+B*ln(r/l)
short=(aff(F(1),a,F(9,8),w/2)+aff(a,d,F(15,8),0)+
       aff(d,q,1,w/2)+aff(q,F(2),F(9,4),-w/2)-w*S0)/R
long=(F(1,2)+(1/a-1/d)/2)/R
s0=lambda h,t,i:gain(L,a,b,F(t),(S0,S1)[i],F(h))
s=3*(s0(2,u,0)+s0(2,v,1))
Q=((1-1/a)/2+1/a-3/L)/(3*R)
b3=6*lam-12*Q
T=12*cost(L,a,b)/ln(2)+(3+b3)*lg(3)
J=6*(short+long)
V=T+5*s-J
old=T+5*s-6*(local(F('2.5')*F('.33357'),S0,L,a,b,R,5,True)+local(F(0),S1,L,a,b,R,5,True))
print('m=5 s T J V Vprev',*map(fmt,[s,T,J,V,old]))
assert s.lo>F('1.037203') and old.hi<F('.108193')
def mark(H,D,f,i,unit=0):
    H,D,f=map(F,(H,D,f))
    assert 0<H-3*H*f*a<=H-3*H*f<=1
    e=H*(1-1/a)-3*H*f*ln(a)
    if unit:
        assert (H,D)==(1,0)
        e+=1/a-3/L
    return H*s0(H/(H-D),f,i)+e/(3*R)
delta=(ln(L/(3*a))+ln(3/b)-2*S0)/(20*R)
P4=(3+b3-4*s+6*(-lam/2+Q+delta+mark('1.5',1,'.2814',1)))*lg(3)
P5=(3+b3-5*s+6*(mark(1,0,'.2763',0,1)+mark(2,1,'.2652',1)))*lg(3)
print('m=5 charge 4 and 5',fmt(P4),fmt(P5))
# Pole at n=7 in the reciprocal comparison.
L,a,b=map(F,['4.901','1.2362','3.7083'])
R=1-1/L+1/a-1/b
extra=F(3,2)*(1-4/L)/R
print('n=7 saving and cost',fmt(extra),fmt(F('16.557904')-extra))
print('n=7 cost of active prime orders at the original pair of multipliers')
for k,tick in zip((7,8,9,10,11,12,16,20,10**6),(46897,78289,99587,114762,125994,134564,154550,163870,180309)):
    def rate(k,u,v):return 3*(s0(F(k,2),u,0)+s0(F(k,2),v,1))
    diff=rate(k,'.423','.305')-rate(6,'.41759','.27994')
    assert diff.lo>F(tick,10**6)
    print(k,fmt(diff),tick)
assert P4.lo>F('.55230') and P5.lo>F('1.44542')
assert J.lo>F('6.511192') and V.hi<F('.088220')
assert extra>F('.2065269') and F('16.557904')-extra<F('16.351378')
rows[1]=(rows[1][0],F('.088220'),*rows[1][2:])
rows[2]=(*rows[2][:3],F('16.351378'))
for k,h,j,c in [(1,109,132521,'106.978'),(2,F('117.80'),439693,'111.091')]:
    assert max(F(h),C(k,j))-F(j,N)<F(c)
    print('after exclusion',k,j,h,c)
for k,p,e in [(1,'.89133',0),(1,'1.40',0),(2,0,F(7)*F('.046994')*lg(11).lo),(2,'.93035',0),(1,'.55230','.78454'),(2,'.56819','.76381'),(1,0,'2.301245'),(2,0,'2.385177'),(1,0,'2.981240'),(2,0,'3.093123')]:
    low,high=1,12*N
    while low+1<high:
        i=(low+high)//2
        if C(k,i,F(e))<A(k,i,F(p)):low=i
        else:high=i
    i=high
    h=max(C(k,i,F(e)),A(k,i,F(p)))
    a=(1000*h)//1+1;c=(1000*(h-F(i,N)))//1+1
    print('ordered cuts',k,p,round(float(e),10),i,a,c)
