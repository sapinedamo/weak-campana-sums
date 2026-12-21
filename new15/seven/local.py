from core import *
from functools import cache
def clip_integral(lo,hi,c,r,cap=1):
    # integral of min(cap, max(0, c + r u)) du/u^2
    lo,hi,c,r,cap=map(F,(lo,hi,c,r,cap))
    cuts=sorted({lo,hi} | {t for t in [-c/r,(cap-c)/r] if lo<t<hi})
    out=I(0)
    for x,y in zip(cuts,cuts[1:]):
        m=c+r*(x+y)/2
        if m>=cap:out+=cap*(1/x-1/y)
        elif m>0:out+=c*(1/x-1/y)+r*ln(y/x)
    return out

L,a,b=map(F,('4.7','1.334','3.99'))
R=1-1/L+1/a-1/b
lam=(1/a-1/b)/R
Q=(F(1,3)-1/(2*b)+1/(6*a)-1/L)/R
B0=6*lam-12*Q
def score(k,x,y):
    return 3*(gain(L,a,b,F(x),S0,F(k,2))+gain(L,a,b,F(y),S1,F(k,2)))
s=score(7,'.414','.306')
assert s.lo>F('1.232274')
def integral(H,d,w,i):
    assert w*L/3<1 and H>=1 and H-d in (1,F(1,2))
    f=3*w*H
    extra=clip_integral(b/3,a,H,-f)
    extra+=clip_integral(F(1),b/3,2*H-d,-f,H-d)
    assert 3*d>=H
    extra+=clip_integral(a,L/3,-3*d,f)
    return H*gain(L,a,b,w,(S0,S1)[i],H/(H-d))+extra/(3*R)
weights={7:('.300','.294'),8:('.329','.273'),9:('.419','.279'),10:('.386','.304'),11:('.405','.289'),12:('.416','.309')}
@cache
def ternary(e):
    assert 7<=e<=76
    t=3+B0-e*s
    for i,u in enumerate(weights.get(e,('.425','.323'))):
        H=F(e-3+2*i,2)
        d=H-(F(1,2) if (2*H)%3==0 else 1)
        t+=6*integral(H,d,F(u),i)
    return int((t*lg(3)).lo*10**6)
@cache
def higher(k):
    if k==7:return 0
    x,y={8:('.418','.317'),9:('.421','.320'),10:('.423','.321'),11:('.423','.321'),12:('.425','.323'),13:('.425','.323')}.get(k,('.427','.324'))
    return int((score(k,x,y)-s).lo*10**6)
@cache
def gauss(k):
    L,a,b=map(F,('2.999','1.125','2.845'))
    return int((2*sum(gain(L,a,b,F(w),i*ln(2)/2,F(k,2)) for i,w in enumerate(('.550','.463')))-1).lo*10**6)
if __name__=='__main__':
    for e in range(7,20):print(e,ternary(e),higher(e),gauss(e))
    print(10**6,higher(10**6),gauss(10**6))
