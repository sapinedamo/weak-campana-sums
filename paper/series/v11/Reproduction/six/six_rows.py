"""Rational certificates for the local substitutions and cuts at six."""
from pathlib import Path
import sys
root=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(__file__).resolve().parents[5]
sys.path.insert(0,str(root/'new17/six'))
from core import F,I,S0,S1,lg,ln,gain,cost,local,bound,upperroot
from five_shape import K, D as GRID, direct as dlog, rho, tau
if not __debug__:raise SystemExit("Assertions must be enabled")
def reflected(L,a,b):
    R=1-1/L+1/a-1/b
    u=lambda x:x*ln(x)
    bands=[(1/L,1/b,1),(1/b,1/a,2),(1/a,F(1),1)]
    return 3*sum(i*j*(u(h+t)-u(h+r)-u(l+t)+u(l+r)) for l,h,i in bands for r,t,j in bands)/(R*ln(2))
def fact(x):return int(x.lo*10**9),int(x.hi*10**9)+1
def direct():
    L,a,b=map(F,['5','1.134','2'])
    R=1-1/L+1/a-1/b
    w,v=map(F,['.372','.2825'])
    lam=(1/a-1/b)/R
    Q3=((1-1/a)/2+1/a-3/L)/(3*R)
    b3=6*lam-12*Q3
    s=3*(gain(L,a,b,w,S0,F(2))+gain(L,a,b,v,S1,F(2)))
    k=F('.138');d=L/4;t=1/(4*k)
    H=F(5,4)*(1-1/a)-k*ln(a)-(1/a-1/d)/4-(1/d-F(1,2))+k*ln(t/d)+(1/t-F(1,2))/2-k*ln(2/t)
    T=12*cost(L,a,b)/ln(2)+(3+b3)*lg(3)
    V=T-6*(H-2*k*S0)/R
    print('direct',fact(s),fact(V),fact(reflected(L,a,b)),fact(2*lam*lg(3)))
    assert s.lo>F('1.036509') and V.hi<F('2.12610') and reflected(L,a,b).lo>F('4.331') and (2*lam*lg(3)).lo>F('1.024')
    for e,x,y,t in [(5,'.407','.309','.06313'),(6,'.429','.319','.09109'),(7,'.444','.319','.10714'),(8,'.455','.319','.11751'),(9,'.463','.319','.12466'),(10,'.470','.319','.12985'),(10**6,'.510','.319','.15656')]:
        ex=3*(gain(L,a,b,F(x),S0,F(e,2))+gain(L,a,b,F(y),S1,F(e,2)))-s
        print('order',e,fact(ex))
        assert ex.lo>F(t)
def bonus(u,v,offset,slope,cap=1):
    cuts=sorted({u,v}|{c for c in [-offset/slope,(cap-offset)/slope] if u<c<v})
    total=I(0)
    for l,h in zip(cuts,cuts[1:]):
        mid=offset+slope*(l+h)/2
        if mid>=cap:total+=cap*(1/l-1/h)
        elif mid>0:total+=offset*(1/l-1/h)+slope*ln(h/l)
    return total

def reverse(idx,conf):
    L,a,b,w,v,D=map(F,conf.split())
    assert 1<L/4<a<b/2<2 and 1<b/3<a<L/3
    R=1-1/L+1/a-1/b
    lam=(1/a-1/b)/R
    Q2=(F(1,2)-1/L+1/(2*a)-1/b)/R
    Q3=(F(1,3)-1/(2*b)+1/(6*a)-1/L)/R
    b3=6*lam-12*Q3
    T=24*cost(L,a,b)/ln(2)+(6+2*b3)*lg(3)+6*lg(F('4.5366'))
    s=lambda h,x,y:3*(gain(L,a,b,F(x),S0,F(h,2))+gain(L,a,b,F(y),S1,F(h,2)))
    S=s(6,w,v)
    if idx=='seven':
        P=12*(D*lam-Q2)
        J=6*(local(F('.38576'),S0,L,a,b,R,7)+local(F('.27081'),S1,L,a,b,R,7))
        M=T+7*S-4+P-J
        print('pole',fact(J),fact(T),P)
        assert J.lo>F('6.394424')
    else:
        save=3*(1-4/L)/R
        if idx in ['high','IV']:
            save=24*((1-4/L)/8+(ln(4*a/L)+ln(4/b))/16-S0/8)/R
        M=T+24*(D*lam-Q2)-save
    U=reflected(L,a,b)
    print(idx,fact(S),fact(M),fact(U),fact(M-U))
    caps={'III':'.17982055 20.753219 15.348424','II':'.18080513 18.541523 14',
          'IV':'.17954158 20.710863 16','high':'.1835246 21.21045 16.00675',
          'seven':'.1860427 16.557904 12'}
    slope,m,mref=map(F,caps[idx].split())
    assert S.lo>1+slope and M.hi<m and (M-U).hi<mref
    if idx in ('III','II','seven'):
        weights=[('.360','.250'),('.300','.294'),('.329','.273'),('.419','.279'),
                 ('.386','.304'),('.405','.289'),('.416','.309')]
        # Last row marks the start of a monotone tail. No pair gain is needed there.
        if idx=='seven':weights.append(('.425','.323'))
        thresholds=('2.56 2.326 2.606 3.614 3.614 3.614 3.614 3.614' if idx=='seven'
                    else '2.47 2.26 2.59 3.73 3.50 3.84 3.84').split()
        for e,((x,y),target) in enumerate(zip(weights,thresholds,strict=True),6):
            value=3+b3-e*S
            tail=e==len(weights)+5
            if tail:assert s(e-3,x,y).lo>S.hi
            for i,z in enumerate(map(F,[x,y])):
                H=F(e-3+2*i,2)
                d=H-(F(1,2) if not tail and (2*H)%3==0 else 1)
                G=gain(L,a,b,z,[S0,S1][i],H/(H-d))
                if tail:assert G.lo>0
                value+=6*H*G
                if not tail:
                    assert z*L<3 and 3*d>=H
                    value+=2*(bonus(F(1),b/3,2*H-d,-3*H*z,H-d)
                             +bonus(b/3,a,H,-3*H*z)
                             +bonus(a,L/3,-3*d,3*H*z))/R
            print('ternary',idx,e,fact(value*lg(3)))
            assert (value*lg(3)).lo>F(target)
    if idx in ['III','II']:
        for e,x,y in [(7,'.4068','.2973'),(8,'.411','.312'),(9,'.414','.3145'),(10,'.416','.316'),(12,'.4078','.2973'),(10**6,'.426','.319')]:
            z=s(e,x,y)-S
            print('rate',e,fact(z))
            assert z.lo>F({7:'.04864' if idx=='III' else '.04823',8:'.08110',
                        9:'.10435',10:'.12093',12:'.137',10**6:'.19052'}[e])
        assert (2*lg(3)*(1/a-F(1,3))/R).lo>F('1.016')
        print('improvement',fact(2*lg(3)*(1/a-F(1,3))/R))
    if idx=='high':
        for e,x,y in [(7,'.427','.292'),(8,w,v)]:
            print('rate',e,fact(s(e,x,y)-S))
            assert (s(e,x,y)-S).lo>F('.04653' if e==7 else '.07340')
    for e in [6,7,8,9]:
        j=6 if e==6 else min(6,e-3)
        z=(3*((e-3)*gain(L,a,b,w,S0,F(j,2))+(e-1)*gain(L,a,b,v,S1,F(min(6,e-1),2)))+3-e*S+b3)*lg(3)
        print('three',e,fact(z))
        if idx=='high':assert z.lo>F('1.239')
        if idx=='IV':assert z.lo>0
direct()
reverse('III','4.9999 1.3333 3.9998 .40036 .27735 1.5')
reverse('II','4.9999 1.3175 3.9524 .40264 .27746 1.25')
reverse('high','4.79744 1.28360 3.57364 .41992 .27632 1.5')
reverse('IV','4.917 1.328 3.624 .41237 .27136 1.5')
reverse('seven','4.901 1.2362 3.7083 .41759 .27994 1.5')
def cuts():
    for line in """
0 21.21045 2.12610 422450 144.35 137.91
0 21.21045 1.10210 286811 133.30
0 20.45445 2.12610 444802 142.14
0 21.21045 1.92010 392930 141.87
1 20.08545 2.12610 457184 141.22 134.25
1 19.97145 2.12610 460634 140.90
1 20.08545 1.92010 450000 140.90
1 21.21045 1.10210 291263 133.78
1 16.00675 1.10210 425663 116.31
1 21.21045 1.24010 300000 140.90
1 15.348424 1.24010 453403 117.31 110.39 .17982055
1 14.170557 2.12610 643628 128 118.18 .17982055
0 18.541523 .108193 217985 115.21 111.88 .18080513 .037203
0 16.557904 1.460 470349 121.54 114.36 .1860427
""".strip().splitlines():
        eps,M,V,i,A,*other=line.split()
        i=int(i)
        C,D,R=other+['1000','.1835246','.036509'][len(other):]
        X,Y=bound(M,V,D,i,int(eps),R)
        print('cut',i,float(X),float(Y),float(max(X,Y)-F(i,65536)))
        assert max(X,Y)<F(A) and max(X,Y)-F(i,65536)<F(C)
    assert bound('21.21045','2.12610','.1835246',6*65536,0)[0]<F('141.88')
    assert bound('21.21045','2.12610','.1835246',7*65536,0)[1]<F('140.83')
    assert bound(0,'.108193','.18080513',8*65536,0,'.037203')[1]<83
cuts()
assert K(GRID)>F('.35303')
assert F('20.753219')-K(GRID)-tau*106<F('1.340')
for H,p,i in [(F('108.861'),5,58131),(F('106.8'),13,61131)]:
    assert rho*H+dlog(i)>F('3.7951')
    assert H*tau+7*F('.04864')*lg(p).lo+K(i)>F('20.753219')
for H,t,c in [('110.5','.06031','3.961'),('111','.12826','2.814'),('111.5','.22833','1.933')]:
    H,t,c=map(F,(H,t,c))
    from math import isqrt
    G=upperroot(F(1),1+F(isqrt(int(t*2**100))+1,2**50))
    assert F('.17954158')*H+6*lg(F('4.5366')/G**2).lo>F('20.710863')
    assert rho*H+(1+rho)*lg(t).lo+c>F('3.7951')
print('Verified profile rates, charges, cuts, residue tests and upper-band endpoints.')
