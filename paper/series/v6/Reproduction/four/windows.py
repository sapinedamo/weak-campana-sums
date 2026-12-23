"""Rationally certified bands for even differences at (2,4,6). Argument is the repository root."""
from pathlib import Path
import sys
from math import sqrt,log2
from functools import lru_cache
sys.dont_write_bytecode=True
sys.path.insert(0,str(Path(sys.argv[1]).resolve()/'new18/direct'))
from bounds import F,arch,rows,lg
assert __debug__
arch=lru_cache(None)(arch)
N=65536
rows[2]=(F('.0361402'),F('1.399033'),*rows[2][2:])
def A(k,i,P=0):
    r,V=rows[k][:2]
    return (V+arch(i)[1]-P)/r
def C(k,i,E=0):
    t,M=rows[k][2:]
    return F(i,N)+(M+arch(i)[0]-E)/t
def G(y):
    t=(sqrt(y)+sqrt(y-1))**(1/3)
    return t+1/t
def cuts(k,b,B,P=0,E=0):
    """Only rational endpoint inequalities are used to certify the result."""
    r,V,t,M=map(float,rows[k])
    z=2**((r*float(b)-V+float(P))/6)
    i=int(-3*log2((z**3-2)/(3*z))*N)+2
    l,h=0,14
    for _ in range(28):
        u=(l+h)/2; q=2**u; d=(sqrt(q)+sqrt(q-1))**2
        if u+(M-float(E)+6*log2(G(1+d)*G(1+1/d)/4.5366))/t<float(B):l=u
        else:h=u
    j=int(l*N)-1
    assert 0<i<15*N and 0<j<15*N and A(k,i,P)<b and C(k,j,E)<B
    return i,j
def rt(f,d,e):
    v=int((2**(e/1000)/f)**(1/d))
    while (f*v**d)**1000<1<<e:v+=1
    assert (f*(v-1)**d)**1000<1<<e<=(f*v**d)**1000
    return v
def band(k,h,Fx=1,Fy=1,P=0,E=0,step=1):
    b=F(h,100); B=F(h+step,100)
    i,j=cuts(k,b,B,P,E)
    f,g=(32*Fx,Fy) if k==1 else (Fx,128*Fy)
    lo=int(((b-F(i,N))*1000)//1);hi=int(-((-(B-F(j,N))*1000)//1))
    if lo>=hi:return
    x,X=rt(f,4,10*h),rt(f,4,10*(h+step))
    y,Y=rt(g,6,lo),rt(g,6,hi)
    assert x<X and x**4*f>Y**6*g
    if y>=Y:return
    return k,h,i,j,x,X,y,Y
if __name__=='__main__':
    for k,lo,hi in [(1,10900,11094),(2,11780,11834)]:
        for h in reversed(range(lo,hi)):
            row=band(k,h)
            assert row and row[-1]-row[-2]<2**17
            print(*row,flush=True)
