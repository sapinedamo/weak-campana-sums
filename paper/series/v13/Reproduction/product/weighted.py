"""Version 13, extending Reproduction/II/product_rates.py with pivot and short-order checks.
Rational interval checks of the product constants in Paper II.
Use Python 3.11+ in ordinary mode, with assertions enabled. Binary reduction,
positive logarithm series, and exact Fraction endpoints determine every check.
Printed decimals are for readability only. No analytic input is tested here."""
from fractions import Fraction as Q
from functools import lru_cache
from math import floor,ceil
if not __debug__: raise SystemExit("Run without -O.")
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

# Independent kernel check over a continuum. Evaluate at all endpoints
# created by exact min/max, then use affinity between adjacent endpoints.
from bisect import bisect_right

class PL:
    def __init__(self, cuts, vals):
        self.x, self.y = tuple(map(Q,cuts)), tuple(map(Q,vals))
    def __call__(self,t):
        assert self.x[0] <= t <= self.x[-1]
        i=min(len(self.x)-1,bisect_right(self.x,t))
        l,r=self.x[i-1:i+1]
        a,b=self.y[i-1:i+1]
        return a+(b-a)*(t-l)/(r-l)
    def put(self,z):
        if isinstance(z,PL):
            assert self.x[0]==z.x[0] and self.x[-1]==z.x[-1]
            return z
        return PL((self.x[0],self.x[-1]),(z,z))
    def op(self,z,f,envelope=False):
        z=self.put(z)
        t=sorted(set(self.x+z.x))
        if envelope:
            for l,r in list(zip(t,t[1:])):
                a,b=self(l)-z(l),self(r)-z(r)
                if a*b<0: t.append(l+(r-l)*a/(a-b))
        t.sort()
        return PL(t,[f(self(u),z(u)) for u in t])
    def __add__(self,z):return self.op(z,lambda x,y:x+y)
    __radd__=__add__
    def __neg__(self):return PL(self.x,[-x for x in self.y])
    def __sub__(self,z):return self+(-z)
    def __rsub__(self,z):return (-self)+z
    def __mul__(self,z):return PL(self.x,[Q(z)*x for x in self.y])
    __rmul__=__mul__
    def cap(self,z):return self.op(z,min,True)
    def floor0(self):return self.op(0,max,True)
    def clip(self):return self.floor0().cap(1)
    def mass(self):
        total=D(0)
        for x,y in zip(self.x,self.x[1:]):
            slope=(self(y)-self(x))/(y-x)
            total+=fh(slope,self(x)-slope*x,x,y)
        return total

def pivot_bonus(m,w):
    H=Q(m,2)
    d=H-1-(m%2)
    w=Q(w)
    t=D(0)
    for l,r,pat in [(1,b/2,121),(b/2,Q(5,4),111),(Q(5,4),a,11),(a,2,21)]:
        if r<=l: continue
        l,r=map(Q,(l,r))
        x=PL([l,r],[H*w*l,H*w*r])
        def delta(y,v,s):
            return (y+v).cap(H+s)-y.cap(H)
        if m in [7,9] and pat==121:
            assert max((2*x).y)<=H
            W=(2*x-d).floor0()
            V=H-2*x+W
            assert min(V.y)>=2
            lower=delta(x,V.cap(1)*Q(1,2),W.cap(1)*Q(1,2))
            upper=delta(4*x,(V*2).cap(1),(W*2).cap(1))
            actual=2*lower+upper*Q(1,2)
            claimed=1+(4*x-2*d).clip()*Q(1,2)
        elif m in [7,9] and pat==21:
            assert max(x.y)<=H-Q(1,2)
            W=(x-d).floor0()
            V=H-x+W
            actual=delta(2*x,(V*2).cap(1),(W*2).cap(1))
            claimed=(H-2*x).clip()+(2*x-2*d).clip()
        else:
            # Read the lower slot, ignoring all improvements to W.
            actual=delta(2*x,(2*(H-x)).clip(),0)
            claimed=(H-2*x).clip()
        assert min((actual-claimed).y)>=0, (m,w,l,r)
        t+=claimed.mass()
    ans=t/2/D(R)
    old=bonus(m,w)
    assert max(ans.lo,old.lo)<=min(ans.hi,old.hi)
    return ans

def patterns():
    assert 1 < b/2 < Q(5,4) <= a < Q(5,3) < 2 < b < 3
    def integral(p,price):
        cuts=sorted({Q(1),Q(p)} | {x/p**j for j in range(3)
                 for x in (Q(1),a,b,Q(5)) if 1<x/p**j<p})
        ans=Q(0)
        for l,h in zip(cuts,cuts[1:]):
            z=(l+h)/2
            pattern=''.join('2' if a<=z*p**j<b else '1'
                            for j in range(3) if z*p**j<5)
            ans+=(1/l-1/h)*price[pattern]
        return ans/R
    assert integral(2,{'121':Q(3,4),'111':Q(1,4),'11':0,'21':Q(1,2)})==(Q(1,2)-Q(1,5)+1/(2*a)-1/b)/R
    assert integral(3,{'11':Q(1,6),'21':Q(1,3),'1':0,'2':0})==(Q(1,3)+1/(3*a)-Q(2,5))/(2*R)
    assert integral(2,{'121':0,'111':0,'11':0,'21':Q(1,6)})==(1/a-Q(1,2))/(6*R)

S=[log(2)/2-log(3)/4,log(2)/2+log(3)/4]
rows={4:('.35155','.26712'),6:('.40593','.30844'),5:('.38046','.28909')}
rates={4:D('.02604'),5:D('.09724'),6:D('.14107')}
tweights={4:[('.30897','.26712'),('.30897','.29262'),('.35155','.30844'),('.38510','.31927')],5:[('.31628','.26390'),('.31628','.28909'),('.34731','.30472'),('.38046','.31542')]}
bweights={4:[(6,'.33144','.23226','-1.92'),(7,'.32034','.24041','-1.92'),(8,'.35155','.24635','-1.54'),(9,'.37373','.25173','-1.58'),(10,'.36308','.25893','-1.58'),(11,'.35874','.26481','-1.49')],5:[(7,'.31380','.23761','-1.62'),(8,'.34731','.24348','-1.85'),(9,'.36509','.24795','-1.91')]}
for k,ell,x,y,c0,emax in [(4,6,'1.25','2.268','1.2392','1.18611'),(5,5,'1.311','2.27','1.1486','1.22675')]:
    a,b,c=Q(x),Q(y),D(c0)
    R=Q(4,5)+1/a-1/b
    patterns()
    lam=d((1/a-1/b)/R)
    bands=[(Q(1),a,1),(a,b,2),(b,Q(5),1)]
    q3=d((Q(1,3)+1/(3*a)-Q(2,5))/(2*R))
    B3=6*lam-12*q3
    E=12*scalar()/log(2)+(3+B3)*log(3)/log(2)
    print(k,ell,'4 lambda',round(4*lam,10),'E',round(E,10))
    assert 4*lam<c and E<D(emax) and E<D('1.186102' if k==4 else '1.226744')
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
        cost=(m-2)*(1+rates[i])+2-m*s-6*(pivot_bonus(m,w)+pivot_bonus(m,v))
        print(' dyadic',m,round(cost,10))
        assert cost<D(lim)
    q2=d((Q(1,2)-Q(1,5)+1/(2*a)-1/b)/R)
    assert E+12*(lam-q2)<2*c
    assert D('9.10')/k+rates[k]+rates[ell]<2*c
    # Remaining denominator and common-factor allowances.
    assert -2+2*d(1/a-Q(1,2))/d(R) < D('-1.41' if k==4 else '-1.53')
    assert E+D('-1.41' if k==4 else '-1.53')<D('-.22' if k==4 else '-.30')
    assert B3>0
    # At p=2, e=3,4,5 the derivative bound e/2-2 is >= -1/2.
    # There are e-2 entry orders, and two additional orders in log P.
    for e in (1,2):
        u=Q(e,6)
        assert min(-Q(1,2)-u,Q(1,2)-2*u-1-max(0,1-Q(e,2)))>=-Q(4,3)
    for rate in rates.values(): assert 1+rate < D('1.142')
    assert 6*lam+3*D('1.142')+2+D('1.53')<D('8.815')
    for extra in [6*lam+5*D('1.142'),12*lam+5*D('1.142')-B3,
                  16*lam+2*D('1.142'),6*lam+3*D('1.142')+2+D('1.53'),
                  5*(rates[6]-rates[4]),D('1.53')]:
        print(' short-order charge',round(extra,10))
        assert extra<D('9.10')
    if k==5:
        assert 4*(1+rates[5])+2-6*(1+rates[5])<0
    bcut,ex,limit=(109,50,94) if k==4 else (91,40,114)
    assert limit**ex>2**(3*bcut)
    assert (ex-3)*bcut>58*ex
    margin=(rates[k]+rates[ell]-6*c/ex)*bcut
    assert margin>D('2.002')
    printed=Q('2.006254' if k==4 else '2.01929')
    assert margin.lo<=printed<=margin.hi
    print(' endpoint',bcut,round(margin,10))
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
assert Q('1.26')**3>2+Q(1,2**117)
assert D(Q(1,2**58-1))<D('.000001')*log(2)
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

# Check the full table of integer cube-root cutoffs used in spacing_parallel.cpp.
# Pass its path as argv[1] when working outside the repository layout.
from pathlib import Path
import re,sys
src=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[3]/"v3/Reproduction/II/spacing/spacing_parallel.cpp"
cpp=src.read_text()
for power,L in [(50,94),(40,114)]:
    code=cpp.split("if(d==%d){" % power)[1].split("}")[0]
    triples=re.findall(r"minimum\[(\d+)\]=\(u128\((\d+)ull\)<<64\)\+(\d+)ull;",code)
    assert len(triples)==L
    for j,(label,hi,lo) in enumerate(triples,1):
        a=(int(hi)<<64)+int(lo)
        assert int(label)==j and (a-1)**3<=(j**power-1)<a**3
    print(' exact thresholds',power,L)
assert 8192**9>2**109 and 18481**2<2**32
assert max(((109+e-1)//e)*e for e in range(4,9))<128
print("All pivot, cost and spacing threshold checks passed.")
