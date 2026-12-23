"""Transfer the integral ternary coefficient to the two reciprocal rows."""
from windows import *
from core import I,gain,ln,S0,S1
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
for k,t in enumerate([('4.9999','1.3175','3.9524','.40264','.27746'),('4.901','1.2362','3.7083','.41759','.27994')],1):
    L,a,b,x,y=map(F,t);R=1-1/L+1/a-1/b
    lam=(1/a-1/b)/R
    Q=(F(1,3)-1/(2*b)+1/(6*a)-1/L)/R
    B0=6*lam-12*Q
    assert 1<b/3<a<L/3
    def score(K,x,y):
        return 3*(gain(L,a,b,F(x),S0,F(K,2))+gain(L,a,b,F(y),S1,F(K,2)))
    s=score(6,x,y)
    charges=[]
    for e in range(6,13):
        total=3+B0-e*s
        for i,w0 in enumerate(weights.get(e,('.416','.309'))):
            H=F(e-3+2*i,2)
            div=not (2*H)%3
            D=H-(F(1,2) if div else 1)
            U=ternary(H,D,F(w0),i)
            if div:
                v=F(('.426','.319')[i]);T=ternary(H,H,v,i)
                if T.lo>U.lo:U=T
            total+=6*U
        charges.append(int((total*lg(3)).lo*10**6))
    print('ternary',k,*charges)
    table=[
        [(409,297),(413,312),(416,316),(418,318),(420,319),(421,319),(424,319),(425,319),(427,319)],
        [(425,300),(429,315),(432,319),(434,319),(436,319),(437,319),(440,319),(441,319),(443,319)]][k-1]
    pts=[7,8,9,10,11,12,16,20,10**6]
    print('higher',k,*(int(10**6*(score(e,F(x,1000),F(y,1000))-s).lo) for e,(x,y) in zip(pts,table)))
    # Least exceptional odd prime on the fourth-full side.
    r5,r6,div5=map(F,[('.0635','.0906','.1579'),('.06628','.09618','.168')][k-1])
    P0=(1262200,891330,1098360) if k==1 else (1339930,930350,1146450)
    for p,v in zip((5,7,11),P0):
        assert min(5*(div5 if p==5 else r5),6*r6)*lg(p).lo>F(v,10**6)
    for p,v in zip((3,5,7,11),(1014,1486,1796,2214)):assert 640*lg(p).lo>v
    assert (48269 if k==1 else 46994)*7*lg(5).lo > (784540 if k==1 else 763810)
