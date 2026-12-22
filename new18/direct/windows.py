"""Produce outward-rounded integer rectangles for even differences."""
from bounds import *
from math import sqrt
import sys
def ceilbase(q,e):
    z=int(2**(float(q)/e))
    def ok(a):return a**(e*q.denominator)>=1<<q.numerator
    while not ok(z):z+=1
    while ok(z-1):z-=1
    assert ok(z) and not ok(z-1)
    return z
def window(h,a0):
    m,n=((5,0),(0,7))[h-1]
    a1,c1=((11515,111819),(12153,114351))[h-1]
    for a in range(a0,a1):
        low=F(a,100)
        r,V=rows[h][:2]
        z=2**(float((r*low-V)/6))
        u=-3*log2((z**3-2)/(3*z))
        i=int(u*65536)+2
        assert cut(h,i)[1]<low
        cl=F((low-F(i,65536))*1000//1,1000)
        x=ceilbase((low-m),4)
        X=ceilbase((low+F(1,100)-m),4)
        y=ceilbase(cl-n,6)
        Y=ceilbase(F(c1,1000)-n,6)
        assert 2**m*x**4>2**n*Y**6
        print(h,a,i,x,X,y,Y)
from math import log2
for h,a0 in enumerate(map(int,sys.argv[1:]),1):window(h,a0)
