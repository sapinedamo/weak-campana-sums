"""Verify the nine direct dihedral profiles and four coarse variants of Appendix H.

Run with Python >= 3.10, assertions enabled. Optional argument is repository root.
Only scalar logarithms, interval arithmetic and the global cost are shared with R17.
Local integrals, slot savings and range checks below do not call joint.run,
profiles.profile or refine.profile. No claim about the outcomes of earlier sieves.
"""
import ast, csv, gzip, sys
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache

if not __debug__:
    raise RuntimeError('Enable assertions')
root = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path(__file__).resolve().parents[5]
older = root/'new17'/'large'
later = root/'new18'/'five'
sys.path.insert(0, str(older))
sys.dont_write_bytecode = True
from scalar import I, ln, cost, check_gamma

M = 10**6
L = F(5)
S = (ln(2)/2-ln(3)/4, ln(2)/2+ln(3)/4)
ORD = (5,6,7,8,9,10,11,12,13,14,16,17,200000)

def down(x):
    return int((x.lo*M)//1)

def up(x):
    return int(-((-x.hi*M)//1))

def ceil_fraction(x):
    return -((-M*x)//1)

def weight(x):
    return F(x,10**5)

# At the left endpoint read every comparison to its right. Proceed directly
# to the earliest future crossing of a comparison used by the expression.
class Segment:
    def __init__(self,a,b=0):
        self.a,self.b = F(a),F(b)
    def __add__(self,x):
        if isinstance(x,Segment):
            return Segment(self.a+x.a, self.b+x.b)
        return Segment(self.a+x, self.b)
    __radd__=__add__
    def __neg__(self):
        return Segment(-self.a,-self.b)
    def __sub__(self,x):
        return self + (-x)
    def __rsub__(self,x):
        return x + (-self)
    def __mul__(self,x):
        return Segment(self.a*x,self.b*x)
    __rmul__=__mul__
    def __truediv__(self,x):
        return self*(F(1)/x)
    def __lt__(self,x):
        d=self-x
        v=d.a+d.b*Segment.left
        if d.b:
            r=-d.a/d.b
            if Segment.left<r<Segment.stop:
                Segment.stop=r
        return (v,d.b)<(0,0)
    def __gt__(self,x):
        return -self < -x

def integrate(lo,hi,fun):
    lo,hi=F(lo),F(hi)
    assert lo<=hi
    total=I(0)
    while lo<hi:
        Segment.left,Segment.stop=lo,hi
        y=fun(Segment(0,1))
        if not isinstance(y,Segment):
            y=Segment(y)
        r=Segment.stop
        assert lo<r<=hi
        assert y.a+y.b*(lo+r)/2 == fun((lo+r)/2), (lo,r,y.a,y.b,y.a+y.b*(lo+r)/2,fun((lo+r)/2))
        total+=y.a*(1/lo-1/r)+y.b*ln(r/lo)
        lo=r
    return total

@lru_cache(None)
def isolated(a,b,i,z,k):
    r=1-1/L+1/a-1/b
    assert k>=1 and z>0
    def first(u):
        return min(z*u/2,1-z*u/2)
    def second(u):
        return min(z*u,1-F(1)/k,2-z*u)
    return (integrate(1,a,first)+integrate(a,b,second)+integrate(b,L,first)-z*S[i])/r

def dyadic(a,b,w):
    r=1-1/L+1/a-1/b
    H,d=F(5,2),F(1,2)
    def reading(u):
        # Keep every layer separate. The return value is in lowest-slot units.
        x=w*u
        p=min(F(1),2*(H-x))
        lower,upper=x,min(H,2*x+p)
        t=max(F(0),p+2*x-H)
        result=(lower-x/2)+(upper-x)/2
        if 2*u<b:
            g=min(H,1+2*x)
            result+=(min(g,d+t)-x)/2
            t=max(t,g-d)
        if not u<a:
            result+=min(x+min(F(1),max(F(0),H-2*x-1+t))/2,d+min(F(1),t)/2)-x/2
        if 4*u<L:
            v=H-2*x+t
            y=min(F(1),H-x+min(F(1),t)/2)
            z=max(min(F(1),2*v),min(F(2),4*y,2*min(2*y,v)-1))
            result+=(min(4*x+z,H+min(F(1),2*t))-2*x)/4
        return result
    assert 0<=2*w<=H
    return (integrate(1,2,reading)-w*S[0])/r

def savings(a,b):
    # Integrate the actual zero-weight patterns, including 111.
    R=1-1/L+1/a-1/b
    def dy(u):
        i=1+int(a<=u) if isinstance(u,F) else 1+int(not u<a)
        j=1+int(2*u<b)
        return F({(1,1):0,(1,2):1,(2,1):1,(2,2):2}[i,j],2)+F(4*u<L,4)
    def tr(u):
        return F(1,6) if u<a and 3*u>b else F(1,3)
    q2=integrate(1,2,dy)/R
    q3=integrate(1,L/3,tr)/R
    t2=((1-1/min(a,b/2))/2+max(F(0),1/a-2/b)+(1/max(a,b/2)-F(1,2))/2+(1-4/L)/4)/R
    t3=(F(1,6)+1/(6*a)-1/L+max(F(0),F(1,6)-1/(2*b)))/R
    assert q2.lo==t2==q2.hi and q3.lo==t3==q3.hi
    return t2,t3

def ternary(a,b,e,i,z,coarse):
    R=1-1/L+1/a-1/b
    H=F(e-3,2)+i
    D=H-(1 if coarse or (2*H)%3 else F(1,2))
    assert 0<z<=F(3,5)
    def reading(u):
        y=3*z*H*u
        if coarse:
            return min(F(1),max(F(0),H-y))
        if 3*u<b:
            return min(H-D,max(F(0),2*H-D-y))
        if u<a:
            return min(F(1),max(F(0),H-y))
        if H==1:
            assert D==0
            return 1
        assert H<=3*D
        return min(F(1),max(F(0),y-3*D))
    base=isolated(a,b,i,z,H/(H-D))
    return H*base+integrate(1,L/3,reading)/(3*R),base

def profile(row,coarse):
    aa,bb,ww,*data=row
    a,b,w=F(aa,1000),F(bb,1000),weight(ww)
    assert L/4<a<L/3 and 1<b/2<2 and b/3<a
    R=1-1/L+1/a-1/b
    lam=(1/a-1/b)/R
    Q2,Q3=savings(a,b)
    B3=6*lam-12*Q3
    if coarse:
        raw=data[0]
        ordinary={e:list(map(weight,t[:2])) for e,t in enumerate(raw,5)}
        special={e:list(map(weight,t[2:])) for e,t in enumerate(raw,5)}
    else:
        values=iter(map(weight,data))
        ordinary={e:[next(values),next(values)] for e in ORD}
        special={e:[next(values),next(values)] for e in range(5,25)}
        assert next(values,None) is None
    o,t={},{}
    for e,(x,y) in ordinary.items():
        g0=isolated(a,b,0,x,F(e,2))
        g1=isolated(a,b,1,y,F(e,2))
        s=3*(g0+g1)
        if e==5:
            s5=s
        if coarse and e==9:
            margin_hi=3+B3-9*g0-3*g1
            assert margin_hi.lo>0
        o[e]=0 if e==5 else down((s-s5)*(e if e!=200000 else 1))
    for e,(x,y) in special.items():
        u,b0=ternary(a,b,e,0,x,coarse)
        v,b1=ternary(a,b,e,1,y,coarse)
        t[e]=down(6*(u+v)+3+B3-e*s5)
        if coarse and e==9:
            margin_lo=3*(b0+b1)-s5
            assert margin_lo.lo>0
    assert min(o.values())>=0 and min(t.values())>=0
    base=12*cost(L,a,b)/ln(2)+(3+B3)*ln(3)/ln(2)
    B2A=5*s5-6*(dyadic(a,b,w)+dyadic(a,b,F(0)))
    B2C=16*lam-12*Q2-2
    common=(down(s5-1),ceil_fraction(2*lam/5),up(base+B2C),up(base+B2A))
    if coarse:
        print('coarse',aa,bb,'extension margins in lower millionths',down(margin_lo),down(margin_hi))
        result=f"{a} {b} "+' '.join(map(str,common))+f" {list(o.values())} {list(t.values())}"
        assert result in (older/'verify.log').read_text().splitlines()
    return common,o,t

def domain():
    # Only the exponent support of the initial table is needed.
    ordinary,ternary=set(),set()
    n=0
    with gzip.open(older/'remaining.csv.gz','rt') as inp:
        for row in csv.DictReader(inp):
            n+=1
            rem,p=int(row['X']),3
            while rem>1:
                assert p**5<=rem
                if rem%p==0:
                    e=0
                    while rem%p==0:
                        e+=1
                        rem//=p
                    assert e>=6 or (p,e)==(5,5)
                    if p==3:
                        ternary.add(e)
                    else:
                        ordinary.add(e if e%p else 200000)
                p+=2
    assert n==4524 and ordinary<=set(ORD) and ternary<=set(range(5,25))
    print('orders on the recorded list',sorted(ordinary),sorted(ternary))

if __name__=='__main__':
    check_gamma()
    with (later/'weights.csv').open() as f:
        rows=[list(map(int,r)) for r in csv.reader(f)]
    assert len(rows)==9
    m=ast.parse((older/'profiles.py').read_text())
    coarse=next(ast.literal_eval(t.value) for t in m.body if isinstance(t,ast.Assign) and getattr(t.targets[0],'id',None)=='rows')
    assert len(coarse)==4
    for i,row in enumerate(rows,1):
        common,o,t=profile(row,False)
        summary=(i,*common,o[6],o[200000],*[t[e] for e in range(5,10)])
        print('refined',*summary)
        assert ' '.join(map(str,summary)) in (later/'refine.log').read_text().splitlines()
        if i<=4:
            assert tuple(row[:5])==(*coarse[i-1][:3],*coarse[i-1][3][0][:2])
            assert profile(coarse[i-1],True)[0]==common
    domain()
    print('PASS nine profiles, four coarse variants and the recorded exponent domain')
