"""C>A, C=5*y^6 on [106.8,108.861). Rational cutoffs only."""
from core import *
from functools import cache
D=1<<16
cap=F('2.720')
E=F('.79049')
rho,tau=F('.036509'),F('.17982055')
low=F('106.8')
assert (5*174517**6)**5<2**534 and (5*221434**6)**1000>2**108861
assert 7*F('.04864')*lg(5).lo>E
assert low*tau+E+F('1.016')+F('.35303')>F('20.753219')
assert F('.06313')*5*lg(421).lo>cap
assert F('.12466')*9*lg(7).lo>cap
assert 5*221434**6*D<2**126

def allowed():
    primes=[p for p in range(7,421,2) if all(p%d for d in range(2,isqrt(p)+1))]
    def step(k,q,d,t,P):
        if q%4==1 and not (t and q%3==1):
            yield q,d,t,P
        for j in range(k,len(primes)):
            p=primes[j]
            for e in range(5,9):
                rate='.15656' if e%p==0 else {5:'.06313',6:'.09109',7:'.10714',8:'.11751'}[e]
                z=P+e*F(rate)*lg(p).lo
                if z<cap:yield from step(j+1,q*p**(e-4),d*p,t,z)
    for e,v in [(0,'0'),(4,'.523'),(5,'1.400'),(6,'2.521'),(7,'2.378'),(8,'2.701')]:
        yield from step(0,3**max(0,e-4),3 if e else 1,int(e!=0),F(v))

@cache
def K(i):
    t=F(i,D)
    s=F(isqrt((t*(1<<80))//1)+1,1<<40)
    assert s*s>t
    G=upperroot(1,1+s)
    return 6*lg(F('4.5366')/(G*G)).lo

@cache
def direct(i):return (1+rho)*lg(F(i,D)).lo

def gen():
    Q=list(allowed())
    rows={}
    for y in range(174517|1,221434,2):
        if y%5 or y%3==0 or any(y%(p*p)==0 for p in range(5,isqrt(y)+1,2)):continue
        j=((5*y**6)**16).bit_length()-1
        rows.setdefault(j,[]).append(y)
        print('C',j,y)
    for j,Y in rows.items():
        H=max(low,F(j,16))
        def reject(i):return H*tau+E+K(i)>F('20.753219')
        r,h=1,D
        while r+1<h:
            i=(r+h)//2
            if reject(i):r=i
            else:h=i
        assert reject(r)
        assert rho*H+cap+direct(r)>F('3.7951')
        for q,d,t,P in Q:
            def above(i):return rho*H+P+direct(i)>F('3.7951')
            l,h=r,D
            if above(r):continue
            while l+1<h:
                i=(l+h)//2
                if above(i):h=i
                else:l=i
            assert above(h)
            xmin=isqrt(isqrt(5*min(Y)**6*r//(D*q)))+1
            xmax=isqrt(isqrt((5*max(Y)**6*h-1)//(D*q)))
            if xmin>xmax:continue
            assert (xmin-1)**4*q*D<=5*min(Y)**6*r<xmin**4*q*D
            assert xmax**4*q*D<5*max(Y)**6*h<=(xmax+1)**4*q*D
            assert xmax<2**28 and xmax**4*q*D<2**126
            assert q<2**31
            print('A',j,q,d,t,r,h,xmin,xmax)
if __name__=='__main__':gen()
