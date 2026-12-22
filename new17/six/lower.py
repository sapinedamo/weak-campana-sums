from nseven import f,rev,cap,rt,split,rho,V,tau,D
from core import *
first,N,M=56,773,848
@lru_cache(None)
def cutoff(B):
    l,r=0,1<<28
    while l+1<r:
        k=(l+r)//2
        if f(F(k,1<<28),1)<B:l=k
        else:r=k
    assert l==0 or f(F(l,1<<28),1)<B
    return l
def aq():
    pp=[p for p in range(5,73,2) if all(p%d for d in range(2,isqrt(p)+1))]
    top=F('1.93')
    assert 5*F('.06313')*lg(73).lo>top
    assert 8*F('.11751')*lg(5).lo>top
    def more(q,d,t,B,k):
        yield q,d,t,B
        for h in range(k,len(pp)):
            p=pp[h]
            for e in range(5,8):
                b=F('.15656' if e%p==0 else {5:'.06313',6:'.09109',7:'.10714'}[e])
                u=B+b*e*lg(p).lo
                if u<top:yield from more(q*p**(e-4),d*p,t,u,h+1)
    for q,t,B in [(1,0,'0'),(1,1,'.523'),(3,1,'1.400')]:
        yield from more(q,q,t,F(B),0)
def pp(n):
    p=bytearray(n)
    for k in range(3,n,2):
        if p[k]:continue
        yield k
        for j in range(k*k,n,k):p[j]=1
def gen():
    n=40000
    P=list(pp(n));logs=[(p**128).bit_length()-1 for p in P]
    assert n**48>2**(N-56)
    H=[rt(i) for i in range(M+1)]
    for j in range(first,M+1):
        assert (H[j]-1)**8<2**j<=H[j]**8
        print('C',j,*split(H[j]))
    for p,v in zip(P,logs):print('L',p,v)
    allowed=list(aq())
    assert len(allowed)==30
    for i in range(664,M):
        end=None
        for j in range(max(first,i-120),min(N,i+1)):
            if i-j>=120:k=10**9
            else:
                B=D+rev(i+1-j,1)-tau*j/8
                k=1+(B*1000)//1
            if k<=0:continue
            end=j
            print('P',1,i,j,k)
        assert f(min(F(1),cap(end+1-i)),1)-rho*i/8+V<F('1.93')
        if i>=752:assert f(min(F(1),cap(end+1-i)),1)-rho*i/8+V<F('1.024')
        for q,d,t,e in allowed:
            B=i*rho/8-V+e
            if f(min(F(1),cap(end+1-i)),1)<B:continue
            l=cutoff(B)
            assert H[i+1]*l<1<<128
            xmin=isqrt(isqrt((rt(i)-1)//q))+1
            xmax=isqrt(isqrt((rt(i+1)-1)//q))
            assert ((xmin-1)**4*q)**8<2**i<=(xmin**4*q)**8
            assert (xmax**4*q)**8<2**(i+1)<=((xmax+1)**4*q)**8
            print('A',0,1,i,q,t,l,xmin,xmax)
if __name__=='__main__':gen()
