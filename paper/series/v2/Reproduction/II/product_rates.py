"""Independent rational interval checks of the product constants in Paper II.
Use Python 3.11+ in ordinary mode, with assertions enabled. Binary reduction,
positive logarithm series, and exact Fraction endpoints determine every check.
Printed decimals are for readability only. No analytic input is tested here."""
from fractions import Fraction as Q
from functools import lru_cache
from math import floor,ceil
assert __debug__
class D:
    """Intervals on a fixed rational grid, always rounded outward."""
    scale=10**40
    def __init__(self,x,y=None):
        if isinstance(x,D):self.lo,self.hi=x.lo,x.hi
        else:
            self.lo=Q(floor(Q(x)*self.scale),self.scale)
            self.hi=Q(ceil(Q(x if y is None else y)*self.scale),self.scale)
    def __add__(self,y):
        y=D(y);return D(self.lo+y.lo,self.hi+y.hi)
    __radd__=__add__
    def __neg__(self):return D(-self.hi,-self.lo)
    def __sub__(self,y):return self+(-D(y))
    def __rsub__(self,y):return D(y)+(-self)
    def __mul__(self,y):
        y=D(y)
        vals=[a*b for a in (self.lo,self.hi) for b in (y.lo,y.hi)]
        return D(min(vals),max(vals))
    __rmul__=__mul__
    def __truediv__(self,y):
        y=D(y);assert y.lo>0
        return self*D(1/y.hi,1/y.lo)
    def __lt__(self,y):return self.hi<D(y).lo
    def __gt__(self,y):return self.lo>D(y).hi
    def __round__(self,i):
        assert self.hi-self.lo<Q(1,10**23)
        return round(float((self.lo+self.hi)/2),i)
def d(x):return D(x)
@lru_cache(None)
def local_log(x):
    x=Q(x);assert 1<=x<=2
    t=(x-1)/(x+1)
    val=2*sum(t**(2*j+1)/(2*j+1) for j in range(45))
    return D(val,val+2*t**91/(91*(1-t*t)))
@lru_cache(None)
def log(x):
    x=Q(x); assert x>0
    k=x.numerator.bit_length()-x.denominator.bit_length()
    x/=Q(2)**k
    if x<1:x*=2;k-=1
    return local_log(x)+k*local_log(2)
def F(x):return d(x)*log(x) if x else D(0)
def fh(slope,intercept,l,r):
    return d(intercept*(1/l-1/r))+d(slope)*log(r/l)
def envelope(lines,l,r,clip=False):
    cuts={l,r}
    for w,c in lines:
        for z,b in lines:
            if w!=z and l<(b-c)/(w-z)<r:cuts.add((b-c)/(w-z))
    val=D(0)
    for x,y in zip(sorted(cuts),sorted(cuts)[1:]):
        mid=(x+y)/2
        if clip:
            u,v=lines[0]
            if u*mid+v<=0: continue
            if u*mid+v>=1:u,v=0,1
        else:u,v=min(lines,key=lambda p:p[0]*mid+p[1])
        val+=fh(u,v,x,y)
    return val

def G(i,h,w):
    w=Q(w)
    val=D(0)
    for l,r,k in bands:
        if k==1:lines=[(w/2,0),(-w/2,1)]
        else:lines=[(w,0),(Q(0),1-Q(1)/h),(-w,2)]
        val+=envelope(lines,l,r)
    return (val-d(w)*S[i])/d(R)
def bonus(m,w):
    H=Q(m,2);der=H-1-m%2;wu=H*Q(w)
    def piece(alpha,beta,l,r):
        return envelope([(alpha,beta),(Q(0),Q(1)),(Q(0),Q(0))],l,r,True)
    if m in [7,9]:
        v=(d(1-2/b)+piece(4*wu,-2*der,Q(1),b/2)/2+
           piece(-2*wu,H,b/2,Q(2))+piece(2*wu,-2*der,a,Q(2)))
    else:v=piece(-2*wu,H,Q(1),Q(2))
    return v/2/d(R)
def scalar():
    total=D(0)
    for left,right,i in bands:
        l,h=1/right,1/left
        total+=D(i*i)/2*(F(h)-F(l)-F(h-l)-d(h-l)*D('2.41509'))
        for left2,right2,j in bands:
            r,t=1/right2,1/left2
            if h<=r:total-=D(i*j)/2*(F(t-l)-F(r-l)-F(t-h)+F(r-h))
            total+=D(i*j)/4*(F(h+t)-F(h+r)-F(l+t)+F(l+r))
            for z,p in [(2,2),(3,3),(4,2)]:
                total+=i*j*log(p)*d(max(0,min(h,t/z)-max(l,r/z)))
    return total/2/d(R)

S=[log(2)/2-log(3)/4,log(2)/2+log(3)/4]
rows={4:('.35155','.26712'),6:('.40593','.30844'),5:('.38046','.28909')}
rates={4:D('.02604'),5:D('.09724'),6:D('.14107')}
tweights={4:[('.30897','.26712'),('.30897','.29262'),('.35155','.30844'),('.38510','.31927')],5:[('.31628','.26390'),('.31628','.28909'),('.34731','.30472'),('.38046','.31542')]}
bweights={4:[(6,'.33144','.23226','-1.92'),(7,'.32034','.24041','-1.92'),(8,'.35155','.24635','-1.54'),(9,'.37373','.25173','-1.58'),(10,'.36308','.25893','-1.58'),(11,'.35874','.26481','-1.49')],5:[(7,'.31380','.23761','-1.62'),(8,'.34731','.24348','-1.85'),(9,'.36509','.24795','-1.91')]}
for k,ell,x,y,c0,emax in [(4,6,'1.25','2.268','1.2392','1.18611'),(5,5,'1.311','2.27','1.1486','1.22675')]:
    a,b,c=Q(x),Q(y),D(c0)
    R=Q(4,5)+1/a-1/b
    lam=d((1/a-1/b)/R)
    bands=[(Q(1),a,1),(a,b,2),(b,Q(5),1)]
    q3=d((Q(1,3)+1/(3*a)-Q(2,5))/(2*R))
    B3=6*lam-12*q3
    E=12*scalar()/log(2)+(3+B3)*log(3)/log(2)
    print(k,ell,'4 lambda',round(4*lam,10),'E',round(E,10))
    assert 4*lam<c and E<D(emax)
    for i in sorted({k,ell}):
        w,v=rows[i]
        gain=3*(G(0,Q(i,2),w)+G(1,Q(i,2),v))
        print(' ordinary',i,round(gain,10))
        assert gain>1+rates[i]
    if k==4:assert 4*(1+rates[4])-3+3*lam-6*q3-9*G(1,Q(3,2),'.21810')<B3
    for j,(w,v) in enumerate(tweights[k],5):
        i=ell if j>=ell else k
        cost=j*(1+rates[i])-3-3*(j-3)*G(0,Q(j-3,2),w)-3*(j-1)*G(1,Q(j-1,2),v)
        print(' ternary',j,'margin',round(B3-cost,10))
        assert cost<B3
    w,v=rows[ell]
    assert 9*G(0,Q(ell,2),w)+3*G(1,Q(ell,2),v)-3<B3
    table=bweights[k]+[(2*ell,w,v,'-1.413' if k==4 else '-1.546')]
    for m,w,v,lim in table:
        i=ell if m-2>=ell else k
        depth=Q(ell,2) if m==2*ell else min(Q(3),Q(m,2*(1+m%2)))
        s=3*(G(0,depth,w)+G(1,depth,v))
        cost=(m-2)*(1+rates[i])+2-m*s-6*(bonus(m,w)+bonus(m,v))
        print(' dyadic',m,round(cost,10))
        assert cost<D(lim)
    q2=d((Q(1,2)-Q(1,5)+1/(2*a)-1/b)/R)
    assert E+12*(lam-q2)<2*c
    assert D('9.10')/k+rates[k]+rates[ell]<2*c
    assert E+12*(lam-q2)<2*c
    # Remaining denominator and common-factor allowances.
    assert -2+2*d(1/a-Q(1,2))/d(R) < D('-1.41' if k==4 else '-1.53')
    assert E+D('-1.41' if k==4 else '-1.53')<D('-.22' if k==4 else '-.30')
    for extra in [6*lam+5*D('1.142'),12*lam+5*D('1.142')-B3,
                  16*lam+2*D('1.142'),12*lam+5*D('1.142')-2+D('1.53')]:
        assert extra<D('9.10')
print("All interval comparisons passed.")
# Euler constant from a telescoping trapezoidal error, and pi from the
# alternating arctangent series in Machin's identity.
def atan_partial(q,n):
    return sum((-1)**j*Q(1,q)**(2*j+1)/(2*j+1) for j in range(n))
pi_lower=16*atan_partial(5,10)-4*atan_partial(239,5)
gamma_lower=d(sum(Q(1,j) for j in range(1,513))-Q(1,1024))-log(512)
assert gamma_lower+log(2*pi_lower)>D('2.41509')
# Real terms and lower bounds for odd products, by direct comparisons.
x=Q('2.087')
assert (x**3-3*x)**2>8
assert 6*log(x)<D('6.369')*log(2)
assert 6*log(Q('1.26')+Q(1,2**38))<D('2.001')*log(2)
for m,n,c,v,w,h,p,q in [(4,6,'1.2392','-.22',Q(7,30),80,45,655),
                         (4,6,'1.2392','-.22',Q(7,30),82,55,789),
                         (5,5,'1.1486','-.30',Q(3,10),85,411,7703),
                         (5,5,'1.1486','-.30',Q(3,10),86,461,8663)]:
    r=rates[m]+rates[n]
    assert (r*(h-D('2.55'))-D(v)-D('6.369'))*log(2)>D(c)*log(p-2)
    assert (r*(h-D('.000001'))-D(v)-D('2.001'))*log(2)>D(c)*log(q-2)
    assert q*q<2**(h-58) and h*(1-w)>=58
    assert (r-D(c)*w/2)*h>D(v)+D('2.002')
    assert r/D(c)>D('.110639')
    assert (r*(h-D('2.55'))-D(v)-D('6.369'))/D(c)>D('.110639')*h-D('5.646')
assert D('.18392')*2*77/256>D('.110639')
assert (D('.18392')*D('2.55')+D('18.30'))*77/256<D('5.646')
print('Real and output bounds passed.')
