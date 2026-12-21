"""Outward bounds for the order-five sum with a large odd sixth power."""
from core import F,I,lg,upperroot
from pathlib import Path
def row(i):
    h=F(i,8)
    # Pick g>2 with reverse upper cost already too small at the lower endpoint
    def failed(g):
        return (F('.18080513')*h+6*lg(F('4.5366')/(2*g))).lo>F('18.541523')
    lo,hi=2000000,2300000
    while lo+1<hi:
        m=(lo+hi)//2
        if failed(F(m,1000000)):lo=m
        else:hi=m
    g=F(lo,1000000)
    assert failed(g) and g>2
    z=(g**3-3*g)/2
    r=(z-1/z)**2/4
    t=(100000*r)//1
    assert 0<t<100000
    B=F('6.43')-F('.036509')*h-F('1.036509')*lg(F(t,100000)).lo
    b=1+(B*10**5)//1
    assert B<F(b,100000)
    return i,lo,t,b
def table():
    assert 6*lg(upperroot(1,2)).hi<F('6.36832')<F('6.43')-F('.053')
    return [row(i) for i in range(819,784,-1)]
if __name__=='__main__':
    for r in table():print(*r)
