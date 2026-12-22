"""Outward windows for the odd sum A+C. Supply the repository root as argument."""
import sys
from pathlib import Path
from math import sqrt,log2,isqrt
sys.path.insert(0,str(Path(sys.argv[1]).resolve()/'new17/six'))
from core import F,bound,lg
assert __debug__
D=65536
lo,hi=12675,12748
def G(b):
    t=(sqrt(b)+sqrt(b-1))**(1/3)
    return t+1/t
def forward(a,u):
    t=2**-u
    v=(1+sqrt(1+t))**(1/3)
    return 6*log2(v+t**(1/3)/v)+2.1261-.036509*a
def reverse(a,u,e):
    return 15.348424-e+6*log2(2*G(4*2**u+2)/4.5366)-.17982055*(a-u)
def propose(f):
    l,h=0,15
    for _ in range(32):
        m=(l+h)/2
        if f(m)>0:l=m
        else:h=m
    return int(D*l)
def endpoints(m,i):
    return bound(m,'2.12610','.17982055',i,1)
def charge(p):
    return F(48641,10**6)*7*lg(p).lo

def ceil_fourth(h):
    x=int(2**(h/400))
    while x**400<1<<h:x+=1
    while (x-1)**400>=1<<h:x-=1
    assert (x-1)**400<1<<h<=x**400
    return x
def power(q):
    # Normalize the exponent before the 16 square roots.
    k,r=divmod(q,D)
    s=1<<180
    u=s<<r
    for _ in range(16):u=isqrt(s*u)
    return F(u<<k,s),F((u+2)<<k,s)

# E strictly below this budget suffices to exclude a second extra prime
# and every prime p congruent to 3 mod 4 starting at 43.
j0=propose(lambda u:forward(lo/100,u))+2
E=F('1.84')
x,y=endpoints(F('15.348424')-E,j0)
assert max(x,y)<F(lo,100)
assert charge(43)>E and charge(11)+charge(5)>E
assert F('.19052')*7*lg(7).lo>E and F('.10435')*9*lg(7).lo>E
print('budget',j0,'E <',E,file=sys.stderr)
for h,m,v in [(12675,630251,117134),(12690,631862,117259),(12700,632936,117343)]:
    assert endpoints(F('15.348424')-charge(11),m)[0]<F(h,100)
    assert F(h,100)-F(m,D)<F(v,1000)
    print('reverse',h,m,v,file=sys.stderr)
for h in range(hi-1,lo-1,-1):
    a0,a1=F(h,100),F(h+1,100)
    x,X=ceil_fourth(h),ceil_fourth(h+1)
    j=propose(lambda u:forward(float(a0),u))+2
    assert endpoints(F(15),j)[1]<a0
    for p in (11,19,23,31):
        e=charge(p)
        i=propose(lambda u:-reverse(float(a1),u,float(e)))-1
        assert endpoints(F('15.348424')-e,i)[0]<a1
        c0=a0-F(j,D)
        c1=min(F('117.50'),a1-F(i,D))
        if c0>=c1:continue
        l=power((D*c0)//1)[0]
        r=power(-((-D*c1)//1))[1]
        z=int(2**(float(c0)/6)/p**(7/6))
        Z=1+int(2**(float(c1)/6)/p**(7/6))
        while p**7*z**6>l:z-=1
        while p**7*Z**6<r:Z+=1
        assert z>1 and p**7*z**6<=l<r<=p**7*Z**6
        print(p,h,i,j,x,X,z,Z,flush=True)
