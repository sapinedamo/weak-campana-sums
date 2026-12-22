"""Rational enclosures of the order charges used in both finite passes."""
from core import *
from budget import rows

def forward(m,a,w,v,ter):
    L,a,b,w,v=map(F,('5',a,'2',w,v))
    R=1-1/L+1/a-1/b
    lam=(1/a-1/b)/R
    Q3=((1-1/a)/2+1/a-3/L)/(3*R)
    b3=6*lam-12*Q3
    def g(h,u,i):return gain(L,a,b,F(u),[S0,S1][i],F(h))
    s=3*(g(2,w,0)+g(2,v,1))
    T=12*cost(L,a,b)/ln(2)+(3+b3)*lg(3)
    if m==5:
        H=F(5,2)
        J=6*(local(H*F('.33357'),S0,L,a,b,R,5,True)+local(F(0),S1,L,a,b,R,5,True))
        V=T+5*s-J
        assert s.lo>F('1.037203') and V.hi<F('.108193')
    else:
        Q2=((1-1/a)/2+3*(1/a-4/L)/2+4/L-1/b)/(2*R)
        V=T+14*lam-12*Q2-2
        assert s.lo>F('1.036509') and V.hi<F('1.46')
    print('forward m s V',m,fmt(s),fmt(V))
    delta=(ln(L/(3*a))/20+ln(F(3,2))/20-S0/10)/R
    B4=4*s-3+3*lam-6*Q3-9*g('1.5','.231',1)-6*delta
    B5=5*s-3-6*g(1,'.313',0)-12*g(2,v,1)
    B6=6*s-3-9*g('1.5','.313',0)-15*g('2.5','.309',1)
    B7=9*g(2,w,0)+3*g(2,v,1)-3
    for c,B in zip(ter.split(),[B4,B5,B6,B7],strict=True):
        assert ((b3-B)*lg(3)).lo>F(c)
    print('three',*[fmt((b3-B)*lg(3)) for B in [B4,B5,B6,B7]])
    for e,u,t,c in [(5,'.407','.309','.0635'),(6,'.42','.31','.0906'),(7,'.44','.32','.1077'),(1000000,'.51','.32','.1579')]:
        ex=3*(g(F(e,2),u,0)+g(F(e,2),t,1))-s
        if m==5:assert ex.lo>F(c)
        elif e==5:assert ex.lo*5*lg(5).lo>F('.206')
        print('order',e,fmt(ex))

def reverse(args,low):
    L,a,b,w,v,x,y=map(F,args.split())
    def rate(w,v,j):return 3*(gain(L,a,b,w,S0,F(j,2))+gain(L,a,b,v,S1,F(j,2)))
    for j,r in zip((7,8,9,10,12),low.split(),strict=True):
        ex=rate(x,y,j)-rate(w,v,6)
        assert ex.lo>F(r)
        print('reverse',j,fmt(ex))
forward(5,'1.119148','.37295','.28338','.237 .576 1.490 2.046')
forward(0,'1.134','.372','.2825','.206 .545 1.436 1.994')
reverse('4.9999 1.3175 3.9524 .40264 .27746 .4078 .2973','.048 .080 .101 .117 .137')
reverse('4.901 1.2362 3.7083 .41759 .27994 .423 .305','.046 .078 .099 .114 .134')
assert F('.68')*lg(3).lo>F('1.077')
print('q',sorted({q for q,t,E in rows()}))
print('number of (q,t) pairs',len(list(rows())))
