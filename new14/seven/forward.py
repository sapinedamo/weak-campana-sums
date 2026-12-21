"""Repeat the dyadic and ternary bounds of Proposition hh10:forward on amended profiles."""
from core import *
def forward(params):
    a,w,v,k=map(F,params.split())
    L=F(5)
    R=1+1/a-F(1,2)-1/L
    lam=(1/a-F(1,2))/R
    assert 1<a<L/4<L/3<2
    # At L=5 the additional ratio 5 meets a single endpoint, with measure zero.
    B=[(1/L,F(1,2),1),(F(1,2),1/a,2),(1/a,F(1),1)]
    f=lambda x:x*ln(x) if x else I(0)
    phi=I(0)
    for l,h,i in B:
        phi+=F(i*i,2)*(f(h)-f(l)-f(h-l)-(h-l)*F('2.41509'))
        for r,t,j in B:
            if h<=r:phi-=F(i*j,2)*(f(t-l)-f(r-l)-f(t-h)+f(r-h))
            phi+=F(i*j,4)*(f(h+t)-f(h+r)-f(l+t)+f(l+r))
            for p,pe in [(2,2),(3,3),(2,4),(5,5)]:
                phi+=i*j*ln(p)*max(0,min(h,t/pe)-max(l,r/pe))
    phi/=2*R*ln(2)
    g=lambda i,z,u:gain(L,a,F(2),F(u),[S0,S1][i],F(z))
    s=3*(g(0,2,w)+g(1,2,v))
    Q3=((1-1/a)/2+1/a-3/L)/(3*R)
    b3=6*lam-12*Q3
    de=(ln(L/(3*a))/20+ln(F(3,2))/20-S0/10)/R
    b4=4*s-3+3*lam-6*Q3-9*g(1,'1.5','.231')-6*de
    b5=5*s-3-6*g(0,1,'.313')-12*g(1,2,v)
    b6=6*s-3-9*g(0,'1.5','.313')-15*g(1,'2.5','.309')
    b7=9*g(0,2,w)+3*g(1,2,v)-3
    print('ternary savings',*[fmt((b3-b)*lg(3))for b in (b4,b5,b6,b7)])
    assert b3>max(z.hi for z in [b4,b5,b6,b7])
    d=L/4;t=1/(4*k)
    assert d<t<2 and 4*k>F(1,2)
    H=F(5,4)*(1-1/a)-k*ln(a)-(1/a-1/d)/4-(1/d-F(1,2))+k*ln(t/d)+(1/t-F(1,2))/2-k*ln(2/t)
    V=12*phi+(3+b3)*lg(3)-6*(H-2*k*S0)/R
    print('s,V',fmt(s),fmt(V))
    return F((s.lo-1)*10**7//1,10**7),F(ceil(V.hi*10**6),10**6)
