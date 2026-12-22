from core import *
from functools import lru_cache
params={8:('.034065','-2.04225'),9:('.035017','-1.57485')}
def larger_budget():
    yield 1,0,F(0)
    yield 1,1,F('.26')
    pp=[p for p in range(5,97,2) if all(p%d for d in range(2,isqrt(p)+1))]
    def add(k,q,E):
        if q>1:yield q,1 if q%3==0 else 2,E
        for j in range(k,len(pp)):
            p=pp[j]
            for e in [5,6,7]:
                c=F('.2001' if p==e==5 else {5:'.0744',6:'.1097',7:'.1305'}[e])
                B=E+e*c*lg(p).lo
                if B<F('2.424'):yield from add(j+1,q*p**(e-4),B)
    for q,E in [(1,'0'),(3,'.86'),(9,'1.93')]:yield from add(0,q,F(E))
def rows(m):
    if m in (4,7):
        yield from larger_budget()
        return
    if m==6:
        yield 9,1,F('1.93')
        yield 49,2,6*F('.1124')*lg(7).lo
        yield 21,1,F('.86')+5*F('.0759')*lg(7).lo
    yield 1,0,F(0)
    yield 1,1,F('.18')
    yield 3,1,F('.86')
    for p in [7,11,13,17,19,23,29,31]:
        yield p,2,5*F('.0759')*lg(p).lo
    yield 25,2,6*F('.1124')*lg(5).lo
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
def gen(tag=''):
  six=tag=='6'
  first=632 if tag in ('4','7') else 640
  M,N=(777,761) if six else (776,760)
  selection={6:('.034689','-1.55098')} if six else params
  if tag in ('4','7'):
    M,N=794,773
    selection=({4:('.035313','-1.04940')} if tag=='4' else {7:('.035921','-.96301')})
  for ep in (0,1):
    for i in range(664,M):
        for j in range(first,min(N,i+1)):
            B=F('16.250632')+rev(i+1-j,ep)-F('.18119504')*j/8
            k=1+(B*1000)//1
            if k<=0:continue
            print('P',ep,i,j,k)
  for j in range(first,M+1):
    v=rt(j)

    assert (v-1)**8<2**j<=v**8
    print('C',j,*split(v))
  for m in selection:
    s,V=map(F,selection[m])
    allowed=list(rows(m))
    for ep in ((0,) if m==4 else (0,1)):
        for i in range(664,M):
            for q,t,e in allowed:
                B=i*s/8-V+F(e)
                if m==7 and q==1:
                    B=i*F('.037770')/8+F('.89588')+e
                if m==4 and q==1:
                    B=i*F('.037845')/8+F('.83018')+e
                l=cutoff(B,ep)
                if l==1000:continue
                xmin=isqrt(isqrt((rt(i)-1)//(q<<m)))+1
                xmax=isqrt(isqrt((rt(i+1)-1)//(q<<m)))
                assert ((xmin-1)**4*(q<<m))**8<2**i<=(xmin**4*(q<<m))**8
                if ((xmax**4*(q<<m))**8>=2**(i+1)):xmax-=1
                assert (xmax**4*(q<<m))**8<2**(i+1)<=((xmax+1)**4*(q<<m))**8
                assert rt(i)*l>1000*2**(first//8)
                print('A',m,ep,i,q,t,l,xmin,xmax)
  n=71000 if tag in ('4','7') else 60000
  p=bytearray(n)
  for k in range(3,n,2):
    if p[k]:continue
    print('L',k,(k**128).bit_length()-1)
    for j in range(k*k,n,k):p[j]=1
if __name__=='__main__':
    import sys
    assert sys.argv[1:] in ([],['4'],['6'],['7'])
    gen(sys.argv[1] if len(sys.argv)==2 else '')
