from core import *
from functools import lru_cache
params={10:('.033123','-2.56119'),11:('.033479','-2.16872')}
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
def rt(i):return int((cap(i)*(1<<48)-1)//(1<<48))+(i%8!=0)
def split(n):
    assert 0<=n<2**128
    return n>>64,n%(2**64)
def gen():
  for ep in (0,1):
    for i in range(664,760):
        for j in range(640,i+1):
            B=F('16.250632')+rev(i+1-j,ep)-F('.18119504')*j/8
            k=1+(B*1000)//1
            if k<=0:continue
            print('P',ep,i,j,k)
  for j in range(640,761):
    v=rt(j)

    assert (v-1)**8<2**j<=v**8
    print('C',j,*split(v))
  for m in [10,11]:
    s,V=map(F,params[m])
    for ep in (0,1):
        for i in range(664,760):
            for q,t,e in [(1,0,'0'),(1,1,'.178'),(3,1,'.87'),(7,2,'1.09'),(11,2,'1.34')]:
                if m==10 and q>3:continue
                l=cutoff(i*s/8-V+F(e),ep)
                if l==1000:continue
                xmin=isqrt(isqrt((rt(i)-1)//(q<<m)))+1
                xmax=isqrt(isqrt((rt(i+1)-1)//(q<<m)))
                assert ((xmin-1)**4*(q<<m))**8<2**i<=(xmin**4*(q<<m))**8
                if ((xmax**4*(q<<m))**8>=2**(i+1)):xmax-=1
                assert (xmax**4*(q<<m))**8<2**(i+1)<=((xmax+1)**4*(q<<m))**8
                assert rt(i)*l>1000*2**80
                print('A',m,ep,i,q,t,l,xmin,xmax)
  n=50000
  p=bytearray(n)
  for k in range(3,n,2):
    if p[k]:continue
    print('L',k,(k**128).bit_length()-1)
    for j in range(k*k,n,k):p[j]=1
if __name__=='__main__':gen()
