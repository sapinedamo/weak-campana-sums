"""Rigorous height and domain checks for the two 5^7 exceptions.

From this directory run python3 five_windows.py <path to new18/direct>.
Inputs imported unchanged from new18/direct and new17/six.
"""
from pathlib import Path
from fractions import Fraction as F
import sys
sys.path.insert(0,str(Path(sys.argv[1]).resolve()))
from bounds import arch,rows,lg
from functools import lru_cache
assert __debug__
arch=lru_cache(None)(arch)
N=65536
def upper(h,P,E,i,a):
    rho,V,tau,M=rows[h]
    J,H=arch(i)
    assert F(i,N)+(M+J-E)/tau<F(a) and (V+H-P)/rho<F(a)
    print(f'case {h}  i {i}  a < {a}')
def crossing(h,E,B,mode):
    rho,V,tau,M=rows[h]
    def valid(i):
        J,H=arch(i)
        return F(i,N)+(M+J-E)/tau<B if mode=='min' else (V+H)/rho<B
    # A floating estimate only seeds the search. The returned endpoint is certified above.
    import math
    def upperroot(a,b):
        l,r=0.,100.
        for _ in range(40):
            t=(l+r)/2
            if (t*t-3*a)*t>2*math.sqrt(b):r=t
            else:l=t
        return r
    lo,hi=1,15*N
    while lo+1<hi:
        i=(lo+hi)//2
        x=2**(i/N)
        d=(math.sqrt(x)+math.sqrt(x-1))**2
        G=upperroot(1,1+d)*upperroot(1,1+1/d)
        j,q=6*math.log2(G/4.5366),6*math.log2(upperroot(x**(-1/3),1))
        if (i/N+(float(M-E)+j)/float(tau)<float(B) if mode=='min'
            else (float(V)+q)/float(rho)>=float(B)):lo=i
        else:hi=i
    i=lo if mode=='min' else hi
    while not valid(i):i+=-1 if mode=='min' else 1
    assert 0<i<15*N and valid(i)
    return i
def ceilroot(w,k,b):
    # Return least z with w*z^k >= 2^(b/1000).
    z=int((2**(b/1000)/w)**(1/k))
    while (w*z**k)**1000<1<<b:z+=1
    assert (w*(z-1)**k)**1000<1<<b<=(w*z**k)**1000
    return z
with open('five_windows.txt','w') as out:
  for h,m,n,start,end,r,P,nums in [
    (1,5,0,110940,112140,'.04823','.237',(235809,244561,210210)),
    (2,0,7,118590,119530,'.046','.523',(493799,505537,413568))]:
    E=7*F(r)*lg(5).lo; E1=7*F(r)*lg(11).lo
    assert E1<min(2*E,F('2.26'),8*F('.078')*lg(5).lo,7*F('.180')*lg(7).lo)
    upper(h,0,E,nums[0],F(end,1000))
    upper(h,0,E1,nums[1],F(start,1000))
    upper(h,F(P),E,nums[2],F(start,1000))
    assert [u for u in range(9) if ((1<<m)*u**4-(1<<n)*5**7)%9==0]==[1,8]
    for b in range(start,end,20):
        l,u=crossing(h,E,F(b,1000),'min'),crossing(h,E,F(b,1000),'max')
        assert l<u
        B=b-(u*1000+N-1)//N
        T=b+20-(l*1000)//N
        x1,x2=(ceilroot(1<<m,4,t) for t in (b,b+20))
        y1,y2=(ceilroot((1<<n)*5**7,6,t) for t in (B,T))
        print(h,b,l,u,x1,x2,y1,y2,file=out)

# A computation removing both pure and exceptional cases above the thresholds
# also permits these unconditional implications of the two reverse inequalities.
for h,H,i,c in [(1,'110.94',160390,'108.493'),(2,'118.59',435913,'111.939')]:
    rho,V,tau,M=rows[h]
    assert max(F(H)-F(i,N),(M+arch(i)[0])/tau)<F(c)
    print(f'case {h}  after scan a < {H} implies c < {c} at i = {i}')
