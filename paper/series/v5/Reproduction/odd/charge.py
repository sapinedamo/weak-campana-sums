"""Exact ternary and higher-order charges in reciprocal profile III."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(sys.argv[1]).resolve()/'new17/six'))
from core import F,I,gain,ln,lg,S0,S1
assert __debug__
L,a,b=map(F,('4.9999','1.3333','3.9998'))
R=1-1/L+1/a-1/b
lam=(1/a-1/b)/R
Q=(F(1,3)-1/(2*b)+1/(6*a)-1/L)/R
B0=6*lam-12*Q
assert 1<L/4<a<b/2<2 and 1<b/3<a<L/3

def score(k,x,y):
    return 3*(gain(L,a,b,F(x),S0,F(k,2))+gain(L,a,b,F(y),S1,F(k,2)))
s=score(6,'.40036','.27735')
assert s.lo>F('1.17982055')

def clipped(l,r,c,f,cap=1):
    cuts=sorted({l,r} | {t for t in [-c/f,(cap-c)/f] if l<t<r})
    out=I(0)
    for x,y in zip(cuts,cuts[1:]):
        m=c+f*(x+y)/2
        if m>=cap:out+=cap*(1/x-1/y)
        elif m>0:out+=c*(1/x-1/y)+f*ln(y/x)
    return out

def ternary(H,d,w,i):
    assert w*L/3<1 and H>=1 and H-d in (0,1,F(1,2))
    f=3*w*H
    extra=clipped(b/3,a,H,-f)
    if H!=d:
        extra+=clipped(F(1),b/3,2*H-d,-f,H-d)
        assert 3*d>=H
        extra+=clipped(a,L/3,-3*d,f)
    # k=10^6 uses a slightly smaller derivative when d=H.
    u=H/(H-d) if H!=d else F(500000)
    return H*gain(L,a,b,w,(S0,S1)[i],u)+extra/(3*R)

weights={6:('.360','.250'),7:('.300','.294'),8:('.329','.273'),9:('.419','.279'),10:('.386','.304'),11:('.405','.289')}
assert 3**88>2**138
for e in range(6,88):
    old=new=3+B0-e*s
    for i,w0 in enumerate(weights.get(e,('.416','.309'))):
        H=F(e-3+2*i,2)
        div=not (2*H)%3
        d=H-(F(1,2) if div else 1)
        U=ternary(H,d,F(w0),i)
        old+=6*U
        if div:
            w=F(('.426','.319')[i]);T=ternary(H,H,w,i)
            if T.lo>U.lo:U=T
        new+=6*U
    print(3,e,int((old*lg(3)).lo*10**6),int((new*lg(3)).lo*10**6))

for k,x,y in [(7,'.4068','.2973'),(8,'.411','.312'),(9,'.414','.3145'),(10,'.416','.316'),(11,'.417','.317'),(12,'.418','.318'),(13,'.419','.318'),(14,'.420','.319'),(15,'.421','.319'),(16,'.421','.319'),(18,'.422','.319'),(20,'.422','.319'),(24,'.423','.319'),(32,'.424','.319'),(10**6,'.426','.319')]:
    r=score(k,x,y)-s
    print(5,k,0,int(10**6*r.lo))
