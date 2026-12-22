"""R17 C>A, 106 <= c < 108.861, y^6=C for the upper ratio cuts."""
from five_shape import D,direct,rho
from core import *
top=F('1.570')
r=D//3
assert F(r,D)<F(1,3)
assert rho*106+top+direct(r)>F('3.7951')
assert 208000**6<2**106
assert 289559**6000<2**108861<289560**6000
assert 5*F('.06313')*lg(37).lo>top
assert 7*F('.10714')*lg(5).lo>top
assert 6*F('.09109')*lg(11).lo>top
assert 5*F('.15656')*lg(5).lo>top
assert 5*F('.06313')*lg(7).lo>F('.886')
assert 2*F('.886')>top
assert F('.523')+F('1.168')>top
def multipliers():
    for p in (7,11,13,17,19,23,29,31):
        if p%4==1:yield p,p,5*F('.06313')*lg(p).lo
    for p in (5,7):yield p*p,p,6*F('.09109')*lg(p).lo
def extended():
    assert rho*106+2+direct(16383)>F('3.7951')
    assert F('1.4')+F('.886')>2
    assert F('.06313')*5*lg(83).lo>2
    assert F('.09109')*6*lg(13).lo>2
    assert F('.10714')*7*lg(7).lo>2
    assert F('.11751')*8*lg(5).lo>2
    pp=[p for p in range(5,83,2) if all(p%d for d in range(2,isqrt(p)+1))]
    def step(k,q,d,t,P):
        if q>1 and q%4==1:yield q,d,t,P
        for j in range(k,len(pp)):
            p=pp[j]
            for e in (5,6,7):
                rate=F('.15656' if e%p==0 else {5:'.06313',6:'.09109',7:'.10714'}[e])
                Z=P+rate*e*lg(p).lo
                if Z<2:yield from step(j+1,q*p**(e-4),d*p,t,Z)
    yield from step(0,1,1,0,F(0))
    yield from step(0,1,3,1,F('.523'))
def gen(mode='pure'):
    assert mode in ('pure','quarter')
    r=D//3 if mode=='pure' else 16383
    allowed=[(q,d,0,P) for q,d,P in multipliers()] if mode=='pure' else list(extended())
    if mode=='pure':
        assert sorted(q for q,d,t,P in allowed)==[13,17,25,29,49]
    else:
        assert sorted(q for q,d,t,P in allowed if not t)==[5,13,17,25,29,37,41,49,53,61,73,77,121,125]
        assert sorted(q for q,d,t,P in allowed if t)==[13,17,25]
    rows={}
    for y in range(208001,289560,2):
        if y%3==0 or y**6<2**106:continue
        if any(y%(p*p)==0 for p in range(5,isqrt(y)+1,2)):continue
        j=(y**96).bit_length()-1
        rows.setdefault(j,[]).append(y)
        print('C',j,y)
    assert sum(map(len,rows.values()))==24774 and max(map(len,rows.values()))<1024
    for j,Y in rows.items():
        H=F(j,16)
        for q,d,t,P in allowed:
            B=F('3.7951')-rho*H-P
            l,h=r,D
            if direct(r)>B:continue
            while l+1<h:
                i=(l+h)//2
                if direct(i)>B:h=i
                else:l=i
            assert direct(h)>B
            if mode=='quarter': h=min(h,D//3)
            xmin=isqrt(isqrt(min(Y)**6*r//(D*q)))+1
            xmax=isqrt(isqrt((max(Y)**6*h-1)//(D*q)))
            if xmin>xmax:continue
            assert (xmin-1)**4*q*D<=min(Y)**6*r<xmin**4*q*D
            assert xmax**4*q*D<max(Y)**6*h<=(xmax+1)**4*q*D
            assert xmax<2**28 and xmax**4*q*D<2**126
            print('A',j,q,d,t,r,h,xmin,xmax)
if __name__=='__main__':
    import sys
    gen(*sys.argv[1:])
