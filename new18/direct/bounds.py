"""Directed rational enclosures for the three differences A>C."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'new17/six'))
from core import *
assert __debug__
L,a,b,w,v,k=map(F,['5','1.1284','2','.37218','.28280','.13852'])
R=1-1/L+1/a-1/b
d=L/4;t=1/(4*k)
assert 1<a<d<t<2 and k>=F(1,8) and L/3<b
rho=3*(gain(L,a,b,w,S0,F(2))+gain(L,a,b,v,S1,F(2)))-1
Q=((1-1/a)/2+1/a-3/L)/(3*R)
lam=(1/a-1/b)/R
H=F(5,4)*(1-1/a)-k*ln(a)-F(1,4)*(1/a-1/d)-(1/d-1/b)+k*ln(t/d)+(1/t-1/b)/2-k*ln(b/t)
V=12*cost(L,a,b)/ln(2)+(3+6*lam-12*Q)*lg(3)-6*(H-2*k*S0)/R
assert rho.lo>F('.036783508') and V.hi<F('2.164100652')
D=1<<96
def powbounds(i):
    z=D<<i
    for _ in range(16):z=isqrt(z*D)
    return F(z,D),F(z+2,D)
def root(z):return F(isqrt(z.numerator*D*D//z.denominator)+1,D)
def arch(i):
    l,u=powbounds(i)
    B=(root(u)+root(u-1))**2
    G=upperroot(1,1+B)*upperroot(1,1+1/B)
    return 6*lg(G/F('4.5366')).hi,6*lg(upperroot(cbrt(1/l),1)).hi
rows=[(F('.036783508'),F('2.164100652'),F('.1835246'),F('21.21045')),tuple(map(F,['.037203','.108193','.18080513','18.541523'])),tuple(map(F,['.036509','1.460','.1860427','16.557904']))]
def cut(h,i):
    J,H=arch(i)
    rho,V,tau,M=rows[h]
    return F(i,65536)+(M+J)/tau,(V+H)/rho

if __name__=='__main__':
    for h,i,A,C in [(0,422275,'144.315','137.872'),(1,218283,'115.150','111.819'),(2,470390,'121.529','114.351')]:
        x,y=cut(h,i)
        assert max(x,y)<F(A) and max(x,y)-F(i,65536)<F(C)
        print(h,i,'analytic a <',A,'c <',C)
    for h,i,A,C in [(1,202790,114,'110.906'),(2,464230,121,'113.917')]:
        assert max(cut(h,i)[0],A)-F(i,65536)<F(C)
        print(h,i,'after search a <',A,'c <',C)
