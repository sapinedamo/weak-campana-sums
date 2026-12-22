from core import *
@lru_cache(None)
def cap(i):
    x=1<<(i+8*48)
    for _ in range(3):x=isqrt(x)
    return F(x+1,2**48)
@lru_cache(None)
def rev(u,ep):return 6*lg(2*upperroot(1,4*cap(u)+2*ep)/F('4.5366')).hi
@lru_cache(None)
def f(p,ep):
    assert 0<p<=1
    return 6*lg(upperroot(cbrt(p) if p<1 else F(1),1+ep*p)).hi
def cutoff(B,ep):
    l,r=1,1000
    if f(F(1),ep)<B:return 1000
    while l+1<r:
        k=(l+r)//2
        if f(F(k,1000),ep)<B:l=k
        else:r=k
    assert f(F(l,1000),ep)<B
    return l
@lru_cache(None)
def rt(i):return int((cap(i)*(1<<48)-1)//(1<<48))+(i%8!=0)
def split(n):
    assert 0<=n<2**128
    return n>>64,n%(2**64)
rho,V=F('.037203'),F('.108193')
tau,D=F('.18080513'),F('13.135115')
Pmax=F('1.631')
N=725
M=751
first=600
def rows():
    yield 1,0,F(0)
    yield 1,1,F('.237')
    pp=[5,7,11,13,17,19,23,29,31]
    assert 5*F('.0635')*lg(37).lo>Pmax
    assert 7*F('.1077')*lg(5).lo>Pmax
    def more(q,B,k):
        if q>1:
            if q%3:
                yield q,0,B
                if B+F('.237')<Pmax:yield q,1,B+F('.237')
            else:yield q,1,B
        for j in range(k,len(pp)):
            p=pp[j]
            for e in (5,6):
                b=F('.1579' if p==e==5 else '.0635' if e==5 else '.0906')
                u=B+b*e*lg(p).lo
                if u<Pmax:
                    yield from more(q*p**(e-4),u,j+1)
    for q,B in [(1,'0'),(3,'.576'),(9,'1.49')]:
        yield from more(q,F(B),0)
def gen():
    assert cutoff(83*rho-V,1)>=6
    assert 40000**48>2**N and rt(M)+rt(N)<2**95
    assert M*100>9379*8 and N*100>9054*8
    for j in range(first,M+1):
        v=rt(j)
        assert (v-1)**8<2**j<=v**8
        print('C',j,*split(v))
    allowed=list(rows())
    for i in range(664,M):
        end=None
        for j in range(first,min(N,i+1)):
            B=D+rev(i+1-j,1)-tau*j/8
            k=1+(B*1000)//1
            if k<=0:continue
            print('P',1,i,j,k)
            end=j
        if end is None:continue
        assert f(min(F(1),cap(end+1-i)),1)-rho*i/8+V<Pmax
        for q,t,e in allowed:
            B=i*rho/8-V+e
            l=cutoff(B,1)
            if l==1000 or 1000*rt(end+1)<=l*rt(i):continue
            xmin=isqrt(isqrt((rt(i)-1)//(q<<5)))+1
            xmax=isqrt(isqrt((rt(i+1)-1)//(q<<5)))
            assert ((xmin-1)**4*(q<<5))**8<2**i<=(xmin**4*(q<<5))**8
            assert (xmax**4*(q<<5))**8<2**(i+1)<=((xmax+1)**4*(q<<5))**8
            assert rt(i)*l>1000*2**75
            print('A',5,1,i,q,t,l,xmin,xmax)
    n=40000
    p=bytearray(n)
    for k in range(3,n,2):
        if p[k]:continue
        print('L',k,(k**128).bit_length()-1)
        for j in range(k*k,n,k):p[j]=1
if __name__=='__main__':gen()
