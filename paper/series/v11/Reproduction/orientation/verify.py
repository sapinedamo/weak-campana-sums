"""Reproduce the rational scalar estimates in the orientation proof.

Run with a repository checkout as optional first argument. This script checks
constants and list counts. It makes no assertion about coverage of archived
device jobs, the local inequalities, or the global comparison theorem.
"""
from pathlib import Path
import sys
from math import isqrt, gcd
root = Path(sys.argv[1]).resolve() if len(sys.argv)>1 else next(
    p for p in Path(__file__).resolve().parents if (p/'new14/biga/core.py').is_file())
sys.path.insert(0,str(root/'new14/biga'))
from core import F, S0, S1, cost, lg, ln, gain, local, bound, upperroot, fmt
if not __debug__:
    raise RuntimeError("run without -O")

def profile(params,order=6):
    L,a,b,w,v = map(F,params.split())
    R=1-1/L+1/a-1/b
    lam=(1/a-1/b)/R
    def g(i,k,mul=None):
        return gain(L,a,b,[w,v][i] if mul is None else F(mul),[S0,S1][i],F(k,2))
    def rate(k,x=None,y=None):
        return 3*(g(0,k,x)+g(1,k,y))
    s=rate(order)
    if order==4:
        Q3=((1-1/a)/2+1/a-3/L)/(3*R)
        T=12*cost(L,a,b)/ln(2)+(3+6*lam-12*Q3)*lg(3)
        return (L,a,b,R),s,T,rate
    assert 1<L/4<a<b/2<2 and 1<b/3<a<L/3<3
    Q=(F(1,2)-1/L+1/(2*a)-1/b)/R
    Q3=(F(1,3)-1/(2*b)+1/(6*a)-1/L)/R
    b3=6*lam-12*Q3
    T=24*cost(L,a,b)/ln(2)+(6+2*b3)*lg(3)+6*lg(F('4.5366'))
    Bs=[]
    for e in range(6,10):
        k=6 if e==6 else min(6,e-3)
        B=3*((e-3)*g(0,k)+(e-1)*g(1,min(6,e-1)))+3-e*s+b3
        Bs.append(B.lo)
    f=lambda x:x*ln(x)
    bands=[(1/L,1/b,1),(1/b,1/a,2),(1/a,F(1),1)]
    D=sum(F(i*j,4)*(f(h+t)-f(h+r)-f(l+t)+f(l+r))
          for l,h,i in bands for r,t,j in bands)
    U=12*D/(R*ln(2))
    return (L,a,b,R),lam,Q,T,s,U,min(Bs),rate

def measured(n,profile,x,y,style=False):
    return 6*(local(F(x),S0,*profile,n,style)+local(F(y),S1,*profile,n,style))

def even_c():
    pars,lam,Q,T,s,U,b3,rate=profile('4.98 1.282 3.648 .414 .272')
    L,a,b,R=pars
    assert b3>F('.68') and F('1.1824731')<s.lo<s.hi<F('1.1824732')
    def pole(n):
        d=max(0,1+n%2-F(n-4,6))
        return (12*(d*lam-Q) if d>=1 else
                6/R*(max(0,2*d-1)*(1/a-F(1,2))-(1-4/L)/2))
    print("n, reciprocal intercept")
    for n,x,y in [(6,'.761','0'),(7,'.386','.277'),(8,'1.203','.334'),
                  (9,'1.076','.508'),(10,'1.643','.667'),(11,'1.613','.812'),
                  (12,'2.083','1.001'),(13,'2.060','1.218'),(15,'2.503','1.625')]:
        K=T+n*s-4+pole(n)-measured(n,pars,x,y)
        print(n,fmt(K))
        assert K.hi<F({7:'16.2691',9:'13.437'}.get(n,'12.48'))
        if n==7:
            assert (K-U).hi<F('11.0')
    assert (rate(8)-s).lo>F('.071') and (rate(7)-s).lo>F('.044')
    assert (T+2*s-4+pole(14)-min(F('.071')*12,F('.044')*15)).hi<F('12.48')
    assert F('13.437')<F('.1824731')*83
    assert F('16.2691')-F('.344')<F('.1824731')*89
    assert F('2.088')**3-3*F('2.088')>0 and (F('2.088')**3-3*F('2.088'))**2>8
    assert (6*lg(F('4.5366')/F('2.088')**2)).lo>F('.344')

def odd_c():
    for p,d,tau,M,k,base,extra in [
        ('4.9999 1.3333 3.9998 .40036 .27735','1.5','.17982055','15.348424','20.753219','1.045','.79049'),
        ('4.9999 1.3175 3.9524 .40264 .27746','1.25','.18080513','13.135115','18.541523','1.075','.78436'),
        ('4.9999 1.311 3.9329 .4036 .27745','1','.18119504','10.843605','16.250632','1.087','.78149')]:
        pars,lam,Q,T,s,U,b3,rate=profile(p)
        L,a,b,R=pars
        delta=3/R*(1-4/L)
        K=T+24*(F(d)*lam-Q)-delta
        print("m profile, tau, unsigned, signed, B",d,fmt(s-1),fmt(K),fmt(K-U),float(b3))
        assert (s-1).lo>F(tau) and (K-U).hi<F(M)
        assert K.hi<F(k) and (b3*lg(3)).lo>F(base)
        assert (7*(rate(7,'.4078','.2973')-s)*lg(5)).lo>F(extra)
        assert F(M)<F(tau)*86
    for h,e,t,V,r,M in [('87.015','0','.41475','.191','.18119504','16.250632'),
                        ('86','.65','.426','.191','.18119504','16.250632'),
                        ('99.184','0','.281','.053','.18080513','18.541523')]:
        h,e,t,V,r,M=map(F,(h,e,t,V,r,M))
        z=F(isqrt((t*10**24)//1)+1,10**12)
        assert (F('.03650')*h+F('1.03650')*lg(t)).lo>V+F('1.669')
        assert (r*h+e+6*lg(F('4.5366')/upperroot(1,1+z)**2)).lo>M
    assert lg(F('.426')).hi+F('87.015')<86

def direct():
    pars,s,T,rate=profile('5 1.134 2 .372 .2825',4)
    assert F('1.036509')<s.lo<s.hi<F('1.036510') and T.hi<F('1.38283')
    for m,x,y in [(4,'.829','0'),(5,'.831','0'),(6,'1.382','.319'),(7,'1.288','.479'),
                  (8,'1.94','.64'),(9,'1.82','.80'),(10,'2.49','.96'),(11,'2.35','1.12')]:
        V=T+s*m-measured(m,pars,x,y,True)
        print('Direct m, V',m,fmt(V))
        assert V.hi<F('.053' if m==5 else '-.867')
    for m in range(12,22):
        H=F(m,2)
        V=T+s*m-measured(m,pars,H/2,H/4,True)
        print('Direct m, V',m,fmt(V))
        assert V.hi<F('-.867')
        if m>=18:
            assert V.hi<F('-3.0070' if m%2 else '-3.1524')
            assert V.hi+6<F('.036509')*83
    assert rate(20000,'.5','.25').lo>F('1.1705')
    pars,s,T,rate=profile('5 1.14 2.34 .357 .2712',4)
    assert s.lo>F('1.02963') and T.hi<F('1.30227')
    for m,x,y in [(14,'.4875','.2450'),(15,'.4650','.2525'),
                  (16,'.4875','.2575'),(17,'.4775','.2625')]:
        H=F(m,2)
        V=T+s*m-measured(m,pars,H*F(x),H*F(y),'wide')
        print('Direct wide m, V',m,fmt(V))
        assert V.hi<F(['-3.729','-3.479','-4.200','-3.995'][m-14])
        if m!=15:assert V.hi+6<F('.02963')*83
        else:assert V.hi<F('-3.479')
    for M,V,r,i,a,c in [('12.48','-1.124','.1824731',235288,'82.48','78.89'),
                        ('13.437','.168','.1824731',364613,'97.75','92.19'),
                        ('10.843605','-.867','.18119504',292616,'79.63','75.17')]:
        b=max(bound(M,V,r,i,1))
        print('cap',i,float(b),float(b-F(i,65536)))
        assert b<F(a) and b-F(i,65536)<F(c)

def pole_signed():
    pars,lam,Q,T,s,U,b3,rate=profile('4.901 1.2362 3.7083 .41759 .27994')
    K=T+7*s-4+12*(F(3,2)*lam-Q)-measured(7,pars,'.38576','.27081')
    assert (K-U).hi<F('11.177965') and s.lo>F('1.1860427')

def grids():
    for m,rho,V,i,A in [
         (4,'.037845','-.83018',163931,'98.44'), (6,'.034689','-1.55098',123472,'95.68'),
         (7,'.037770','-.89588',158162,'98.03'),(8,'.034065','-2.04225',83003,'93.06'),
         (9,'.035017','-1.57485',118201,'95.33'),(10,'.033123','-2.56119',44341,'90.69'),
         (11,'.033479','-2.16872',76436,'92.64'),(12,'.031970','-3.1012',29819,'91.13'),
         (13,'.031970','-2.7749',55183,'92.41')]:
        cap=max(bound('16.250632',V,'.18119504',i,int(m>=12),rho))
        print('Grid upper cap',m,float(cap))
        assert cap<F(A)
    assert F('-3.479')+6<86*F('.02963')
    for n,rho,V,tau,M,i,A in [(7,'.036509','1.460','.1860427','11.177965',656330,'109.12'),
        (0,'.037203','.108193','.18080513','13.135115',352110,'95.91')]:
        cap=max(bound(M,V,tau,i,1,rho))
        assert cap<F(A)
        print("Signed cap, n",n,float(cap))
    for n,x,y,V,p in [
         (12,'.4872','.2262','-3.1012','5 1.1355 2.2711 .35984 .27333'),
         (13,'.4474','.2378','-2.7749','5 1.1355 2.2711 .35984 .27333')]:
        pars,s,T,rate=profile(p,4)
        H=F(n,2)
        assert s.lo>F('1.031970') and (T+s*n-measured(n,pars,H*F(x),H*F(y),'wide')).hi<F(V)

def high():
    assert (F('3.7951')-106*F('.036509')-F('1.036509')*lg(F('.012'))).hi<21*F('.31565')
    for x,b in [(16383,'2'),(21845,'1.570')]:
        assert (F('3.7951')-106*F('.036509')-F('1.036509')*lg(F(x,65536))).hi<F(b)
    assert 8*F('.11751')*lg(5).lo>2 and F('.31565')*lg(83).lo>2
    assert F('1.6')*lg(3).lo>F('2.521')
    ps=[p for p in range(5,83,2) if all(p%i for i in range(2,isqrt(p)+1))]
    def generate(i,q,c,limit):
        if q>1 and q%4==1:
            yield q
        for j in range(i,len(ps)):
            p=ps[j]
            for e,r in [(5,'.06313'),(6,'.09109'),(7,'.10714')]:
                z=c+e*F('.15656' if e%p==0 else r)*lg(p).lo
                if z<limit:
                    yield from generate(j+1,q*p**(e-4),z,limit)
    for h,mul,unit in [('2',[13,17,25],[5,13,17,25,29,37,41,49,53,61,73,77,121,125]),
                       ('1.570',[],[13,17,25,29,49])]:
        assert sorted(generate(0,1,F('.523'),F(h)))==mul
        assert sorted(generate(0,1,F(0),F(h)))==unit
    bounds=[208064,233544,262144,289560,311744]
    for y,h in zip(bounds,[106,107,108,108861,219]):
        exp=6000 if h==108861 else 12 if h==219 else 6
        assert (y-1)**exp<2**h<=y**exp
    free=bytearray([1])*bounds[-1]
    for v in range(2,isqrt(len(free))+1):
        for y in range(v*v,len(free),v*v):free[y]=0
    counts=[sum(free[y] for y in range(a,b) if gcd(y,6)==1) for a,b in zip(bounds,bounds[1:])]
    print("sixth-power counts",counts)
    assert counts==[7744,8696,8334,6745]
    assert 150952-sum(counts[:-1])==126178

if __name__=='__main__':
    even_c()
    odd_c()
    direct()
    grids()
    high()
    print("Rational orientation checks passed.")
