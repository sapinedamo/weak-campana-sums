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

L,a,b=map(F,('4.901','1.2362','3.7083'))
R=1-1/L+1/a-1/b
lam=(1/a-1/b)/R
Q=(F(1,3)-1/(2*b)+1/(6*a)-1/L)/R
B0=6*lam-12*Q
def score(k,x,y):
    return 3*(gain(L,a,b,F(x),S0,F(k,2))+gain(L,a,b,F(y),S1,F(k,2)))
s=score(6,'.41759','.27994')
assert s.lo>F('1.1860427')
def integral(H,d,w,i):
    assert w*L/3<1 and H>=1 and H-d in (1,F(1,2))
    f=3*w*H
    extra=clip_integral(b/3,a,H,-f)
    extra+=clip_integral(F(1),b/3,2*H-d,-f,H-d)
    assert 3*d>=H
    extra+=clip_integral(a,L/3,-3*d,f)
    return H*gain(L,a,b,w,(S0,S1)[i],H/(H-d))+extra/(3*R)
weights={6:('.360','.250'),7:('.300','.294'),8:('.329','.273'),9:('.419','.279'),10:('.386','.304'),11:('.405','.289'),12:('.416','.309')}
@cache
def ternary(e):
    assert 6<=e<=76
    t=3+B0-e*s
    for i,u in enumerate(weights.get(e,('.425','.323'))):
        H=F(e-3+2*i,2)
        d=H-(F(1,2) if (2*H)%3==0 else 1)
        t+=6*integral(H,d,F(u),i)
    return int((t*lg(3)).lo*10**6)
# The cofactor of 128 is below 2^108 even for the difference.
assert 128*3**69>2**115
assert 1<L/4<a<b/2<2 and 1<b/3<a<L/3
for e in range(6,69):
    val=ternary(e)
    assert val>=1000*{6:2560,7:2326,8:2606}.get(e,3614)
    print('reverse three',e,val)
for e,m in zip([7,8,9,10,11,12,10**6],[46,78,99,114,125,134,180],strict=True):
    extra=score(e,'.423','.305')-s
    assert 1000*extra.lo>m
    print('reverse rate',e,fmt(extra))

# Direct profile A of oc13. All orders that fit in 107 bits are checked.
L,a,b=map(F,('5','1.134','2'))
R=1-1/L+1/a-1/b
lam=(1/a-1/b)/R
Q=((1-1/a)/2+1/a-3/L)/(3*R)
B0=6*lam-12*Q
s=score(4,'.372','.2825')
assert s.lo>F('1.036509')
assert 3**68>2**107
pairs={4:('0','.2814'),5:('.2763','.2652'),6:('.4606','.2814'),
       7:('.4292','.2814'),8:('.4502','.2814'),9:('.4799','.2814'),
       10:('.4606','.2814'),11:('.4606','.2814'),12:('.4956','.2814')}
for e in range(4,68):
    t=3+B0-e*s
    for i,w0 in enumerate(pairs.get(e,('.4700','.2814'))):
        H=F(e-3+2*i,2)
        if H==F(1,2):
            u=-lam/2+Q+(ln(L/(3*a))+ln(F(3,2))-2*S0)/(20*R)
        else:
            w=F(w0)
            d=H-(F(1,2) if (2*H)%3==0 else 1)
            assert w*L/3<1
            q=clip_integral(1,a,H,-3*w*H)
            if 3*d>=H:q+=clip_integral(a,L/3,-3*d,3*w*H)
            else:
                assert H==1 and d==0
                q+=1/a-3/L
            u=H*gain(L,a,b,w,(S0,S1)[i],H/(H-d))+q/(3*R)
        t+=6*u
    c=(t*lg(3)).lo
    assert c>F({4:'.523',5:'1.400'}.get(e,'2.378'))
    if e>=15:assert c>F('4.605')
    if 12<=e<=14:assert c>=4
    print('forward three',e,int(c*10**6))
for e,x,y,c in [(5,'.407','.309','.06313'),(6,'.429','.319','.09109'),
                (7,'.444','.319','.10714'),(8,'.455','.319','.11751'),
                (10**6,'.510','.319','.15656')]:
    extra=score(e,x,y)-s
    assert extra.lo>F(c)
    print('forward rate',e,fmt(extra))
