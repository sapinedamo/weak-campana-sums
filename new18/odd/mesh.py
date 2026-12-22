"""Upper enclosures of four comparison functions on the 1/128-bit grid."""
from math import isqrt
from functools import lru_cache
D=128
B=1<<112
def div(n,m):return (n+m-1)//m
def sqrt(q):return isqrt(q*B)+1
def cbrt(q):
    s,t=0,B+1
    while t-s>1:
        m=(s+t)//2
        if m**3>q*B**2:t=m
        else:s=m
    return t
def lg(q):
    # 28 upward normalized squarings of the mantissa. The returned integer
    # is an upper bound in millionths, also for q < B.
    n=q.bit_length()-113
    t=div(q,1<<n) if n>=0 else q<<(-n)
    for _ in range(28):
        t=div(t*t,B)
        n*=2
        if t>=2*B:
            n+=1
            t=div(t,2)
    assert B<=t<=2*B
    return div((n+1)*10**6,1<<28)
def root(u,v):
    # Largest root of z^3-3uz=2sqrt(v).
    lo=0
    hi=B<<27
    y=2*sqrt(v)*B**2
    while hi-lo>1<<40:
        m=(hi+lo)//2
        if m**3-3*u*B*m>y:hi=m
        else:lo=m
    assert hi**3-3*u*B*hi>y
    return hi
@lru_cache(None)
def scales(i):
    a=1<<(112*128+i)
    for _ in range(7):a=isqrt(a)
    return a,a+1
@lru_cache(None)
def lower(i):
    x,y=scales(i)
    return div(B*B,x)
def line(i):
    x,y=scales(i)
    r=lower(i)
    t=cbrt(r)
    w=sqrt(r)
    out=[]
    for e in (0,1):
        F=6*lg(root(t,B+e*r))
        # 2 G(4*2^u+2e) is a common upper bound for the reciprocal product.
        L=6*lg(div(20000*root(B,4*y+2*e*B),45366))
        Psi=2*lg(B+2*w+sqrt(4*sqrt(div(e*r*r,B)+r)+4*w))
        H=4*10**6+div(i*10**6,128)-2467300 if e==0 else 2*lg(2*(sqrt(y)+sqrt(y+B)))
        out.extend([F,L,Psi,H])
    return out
def main():
    last=None
    for i in range(D*145+1):
        row=line(i)
        if last:
            assert all((row[k]-last[k])*(-1 if k%2==0 else 1)>=0 for k in range(8))
        last=row
        print(i,*row)
if __name__=='__main__':main()
