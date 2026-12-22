"""Six-full C between 106 and 106.8 bits, difference C-A."""
from five_shape import K,D,direct,rho,tau
from core import *
from functools import cache
import sys
top=F('4.605')
assert F('.06313')*5*lg(25000).lo>top
assert F('.12985')*13*lg(7).lo>top
assert tau*106+F('.79049')+F('1.016')+F('.35303')>F('20.753219')
assert tau*106+7*F('.04864')*lg(17).lo+F('.35303')>F('20.753219')
assert 3**68>2**107

def allowance(p):return 7*F('.04864')*lg(p).lo
for p,t,charge in [(11,35389,'.886'),(13,49152,'.523')]:
    assert 106*tau+allowance(p)+K(t)>F('20.753219')
    assert rho*106+F(charge)+direct(t)>F('3.7951')

def allowed():
    primes=[p for p in range(7,25000,2) if all(p%d for d in range(2,isqrt(p)+1))]
    logs={p:lg(p).lo for p in primes}
    def step(k,q,d,t,P):
        if q%4==1 and not(t and q%3==1):
            yield q,d,t,P
        for j in range(k,len(primes)):
            p=primes[j]
            if P+F('.31565')*logs[p]>=top:break
            for e in range(5,13):
                rate='.15656' if e%p==0 else {5:'.06313',6:'.09109',7:'.10714',8:'.11751',9:'.12466'}.get(e,'.12985')
                z=P+e*F(rate)*logs[p]
                if z<top:yield from step(j+1,q*p**(e-4),d*p,t,z)
    for e,v in zip([0,*range(4,15)],'0 .523 1.400 2.521 2.378 2.701 3.383 3.294 3.588 4 4 4'.split(),strict=True):
        yield from step(0,3**max(0,e-4),3 if e else 1,int(e!=0),F(v))

def gen(p):
    assert p in (5,13)
    Q=list(allowed()) if p==5 else [(1,1,0,F(0))]
    rows={}
    for y in range(135001,174519,2):
        if y%p or y%3==0 or any(y%(v*v)==0 for v in range(5,isqrt(y)+1,2)):continue
        C=p*y**6
        if C<2**106 or C**5>=2**534:continue
        j=(C**16).bit_length()-1
        rows.setdefault(j,[]).append(y)
        print('C',j,y)
    assert p*135000**6<2**106 and (p*174519**6)**5>2**534
    for j,Y in rows.items():
        H=F(j,16)
        def reject(i):return H*tau+allowance(p)+K(i)>F('20.753219')
        r,h=1,D
        while r+1<h:
            i=(r+h)//2
            if reject(i):r=i
            else:h=i
        assert reject(r)
        assert rho*H+top+direct(r)>F('3.7951')
        for q,d,t,P in Q:
            B=F('3.7951')-rho*H-P
            l,h=r,D
            if direct(r)>B:continue
            while l+1<h:
                i=(l+h)//2
                if direct(i)>B:h=i
                else:l=i
            assert direct(h)>B
            xmin=isqrt(isqrt(p*min(Y)**6*r//(D*q)))+1
            xmax=isqrt(isqrt((p*max(Y)**6*h-1)//(D*q)))
            if xmin>xmax:continue
            assert (xmin-1)**4*q*D<=p*min(Y)**6*r<xmin**4*q*D
            assert xmax**4*q*D<p*max(Y)**6*h<=(xmax+1)**4*q*D
            assert xmax<2**28 and xmax**4*q*D<2**126
            assert q<2**31 and d<2**23
            if (((xmin+d-1)//d)|1)*d>xmax:continue
            print('A',j,q,d,t,r,h,xmin,xmax)
if __name__=='__main__':gen(int(sys.argv[1]))
