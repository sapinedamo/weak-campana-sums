from budget import cap,f,rev,rt,split
from core import *
rho,V,tau,D=map(F,['.036509','1.46','.1860427','11.177965'])
first,N,M=752,793,873
def cutoff(B):
    l,r=1,1<<20
    while l+1<r:
        k=(l+r)//2
        if f(F(k,1<<20),1)<B:l=k
        else:r=k
    assert f(F(l,1<<20),1)<B
    return l
def gen():
    assert cutoff(106*rho-V)>=477
    assert 106*8==848 and 10912*8<100*M and 9910*8<100*N
    assert 44000**48>2**(N-56) and rt(M)+rt(N)<2**110
    for j in range(first,M+1):
        v=rt(j)
        assert (v-1)**8<2**j<=v**8
        print('C',j,*split(v))
    for i in range(848,M):
        end=None
        for j in range(first,min(N,i+1)):
            B=D+rev(i+1-j,1)-tau*j/8
            k=1+(B*1000)//1
            if k<=0:continue
            print('P',1,i,j,k)
            end=j
        if end is None:continue
        assert f(min(F(1),cap(end+1-i)),1)-rho*i/8+V<F('.206')
        l=cutoff(rho*i/8-V)
        xmin=isqrt(isqrt(rt(i)-1))+1
        xmax=isqrt(isqrt(rt(i+1)-1))
        assert (xmin-1)**32<2**i<=xmin**32
        assert xmax**32<2**(i+1)<=(xmax+1)**32
        assert rt(i)*l>2**(94+20) and l<1024
        print('A',0,1,i,1,0,l,xmin,xmax)
    n=44000
    p=bytearray(n)
    for k in range(3,n,2):
        if p[k]:continue
        print('L',k,(k**128).bit_length()-1)
        for j in range(k*k,n,k):p[j]=1
if __name__=='__main__':gen()
