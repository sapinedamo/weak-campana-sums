"""Rational enclosure of the Gaussian coefficients adapted from frontier8/compare/dihedral.py."""
from fractions import Fraction as F
from functools import lru_cache
if not __debug__:
    raise RuntimeError("run without -O so all comparisons are checked")
GRID = 10**28

class I:
    def __init__(self, lo, hi=None):
        self.lo = F(lo)
        self.hi = self.lo if hi is None else F(hi)
        assert self.lo <= self.hi
    def __add__(self, y):
        b = interval(y)
        return I(self.lo+b.lo,self.hi+b.hi)
    __radd__ = __add__
    def __neg__(self):
        return I(-self.hi,-self.lo)
    def __sub__(self, y):
        return self+(-y)
    def __rsub__(self, y):
        return y+(-self)
    def __mul__(self, y):
        b = interval(y)
        v = [u*w for u in (self.lo,self.hi) for w in (b.lo,b.hi)]
        return I(min(v),max(v))
    __rmul__ = __mul__
    def __truediv__(self, y):
        b = interval(y)
        assert b.lo>0
        return self*I(1/b.hi,1/b.lo)
    def __rtruediv__(self,y):
        return interval(y)/self

def interval(x):
    return x if isinstance(x,I) else I(x)

@lru_cache(maxsize=None)
def corelog(x):
    assert 1 <= x <= 2
    t = (x-1)/(x+1)
    v = 2*sum(t**j/j for j in range(1,84,2))
    e = 2*t**85/(85*(1-t*t))
    return I(F((v*GRID)//1,GRID),F(-((-(v+e)*GRID)//1),GRID))

@lru_cache(maxsize=None)
def ln(x):
    x = F(x)
    assert x>0
    n = 0
    while x>=2:
        x/=2
        n+=1
    while x<1:
        x*=2
        n-=1
    return n*corelog(F(2))+corelog(x)

def check(label,x,lo,hi):
    x = interval(x)
    assert F(lo)<x.lo and x.hi<F(hi), label
    print(lo,'<',label,'<',hi)

def atan(q,n):
    return sum(F((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(n))

def check_gamma():
    N = 300000
    partial = F(sum(10**15//j for j in range(1,N+1)),10**15)
    pi_low = 16*atan(5,16)-4*atan(239,5)
    assert 2*pi_low>F('6.283185307')
    assert (partial-ln(N)-F(1,N)+ln(F('6.283185307'))).lo>F('2.41509')

def cost(L,a,b):
    R = 1-1/L+1/a-1/b
    def f(x):
        return x*ln(x) if x else I(0)
    bands = [(1/L,1/b,1),(1/b,1/a,2),(1/a,F(1),1)]
    assert 2<L<5
    val = I(0)
    for l,h,i in bands:
        val += F(i*i,2)*(f(h)-f(l)-f(h-l)-(h-l)*F('2.41509'))
        for r,t,j in bands:
            if h<=r:
                val -= F(i*j,2)*(f(t-l)-f(r-l)-f(t-h)+f(r-h))
            val += F(i*j,4)*(f(h+t)-f(h+r)-f(l+t)+f(l+r))
            for p,pe in [(2,2),(3,3),(2,4)]:
                val += i*j*ln(p)*max(0,min(h,t/pe)-max(l,r/pe))
    return val/(2*R)

def gain(L,a,b,w,S,h):
    R = 1-1/L+1/a-1/b
    ans = -S*w
    for l,r,o in [(F(1),a,1),(a,b,2),(b,L,1)]:
        def clamp(x):
            return min(r,max(l,x))
        if o==1:
            t = clamp(1/w)
            ans += w/2*(ln(t/l)-ln(r/t))+1/t-1/r
        else:
            c = 1-1/h
            t = clamp(c/w)
            u = clamp((2-c)/w)
            ans += w*(ln(t/l)-ln(r/u))+c*(1/t-1/u)+2/u-2/r
    return ans/R

# Gaussian-integer polynomial routines adapted from new14/large/mesh.py.
from math import comb
from fractions import Fraction as QF
if not __debug__: raise RuntimeError("Enable assertions")
class A:
    def __init__(self,x,y=0): self.x=x;self.y=y
    def __add__(self,z):
        if isinstance(z,int): return A(self.x+z,self.y)
        return A(self.x+z.x,self.y+z.y)
    __radd__=__add__
    def __neg__(self): return A(-self.x,-self.y)
    def __sub__(self,z):return self+(-z)
    def __rsub__(self,z):return -self+z
    def __mul__(self,z):
        if isinstance(z,int): return A(self.x*z,self.y*z)
        return A(self.x*z.x-self.y*z.y,self.x*z.y+self.y*z.x-c*self.y*z.y)
    __rmul__=__mul__
    def norm(self):return self.x**2-c*self.x*self.y+self.y**2
def mm(f,g):
 h=[A(0)]*(len(f)+len(g)-1)
 for i,a in enumerate(f):
  for j,b in enumerate(g): h[i+j]=h[i+j]+a*b
 return h
def powp(f,n):
 return mm(f,powp(f,n-1)) if n else [A(1)]
def gr(B):
 m=len(B[0])*2-1
 C=[[A(0)]*m for _ in B]
 for u,bu in enumerate(B):
  for v in range(u,len(B),2):
   f=(1 if v==u else 2)*(-1 if v%2 else 1)
   C[(u+v)//2]=[x+f*y for x,y in zip(C[(u+v)//2],mm(bu,B[v]))]
 return C
def e(k,n):return k**k*(n-k)**(n-k)
def mesh(P,Q,l,u,s,g,n,M=40):
    d=6
    P=P+[0]*(d+1-len(P));Q=Q+[0]*(d+1-len(Q))
    B=[[2**s*q+l*p,2**s*q+u*p] for p,q in zip(P,Q)]
    for _ in range(g):B=gr(B)
    G=2**g
    D=[max((b.norm()+comb(G,j)**2-1)//comb(G,j)**2 for j,b in enumerate(row)) for row in B]
    cost=0
    T=[e(k,n) for k in range(n+1)]
    for x,y in zip(T,T[1:]):
        r=((y<<M)+x-1)//x
        total=sum((a*pow(r,4*G*i))<<(4*G*M*(d-i)) for i,a in enumerate(D))
        # Eight squarings give an upper enclosure of 256 log2(total).
        e1=total.bit_length()-1
        lead=((total<<48)+(1<<e1)-1)>>e1
        for _ in range(8):
            lead=(lead*lead+(1<<48)-1)>>48
            c0=int(lead>=1<<49)
            lead=(lead+c0)>>c0
            e1=2*e1+c0
        assert (1<<48)<=lead<=1<<49
        cost+=e1+1-256*4*G*M*d
    return cost,F(cost,512*G*n)-s-2*d+F(2*d*1000,(2*n-1)*693)

def arch():
    global c
    c=0
    a=A(3,4);b=A(3,-4)
    P=mm([0,-4,4],powp([A(11,2),A(0,-4)],4))
    Q=powp([b,a-b],5)
    R=mm([-1,1],powp([-b,a],5))
    S=mm([0,4],powp([A(-11,-2),A(11,-2)],4))
    for name,H,K,j,v,g,n in [('forward',P,Q,5,'11.725',4,256),('forward',P,Q,2,'12.238',4,256),('forward',P,Q,1,'12.509',6,2048),('reverse',R,S,0,'13.472',4,256),('reverse',S,R,0,'13.472',4,256)]:
        for l,u in ([(-1,1)] if j in (1,2) else [(-1,0),(0,1)]):
            cost,bnd=mesh(H,K,l,u,j,g,n)
            print(name,l,u,j,g,n,cost,float(bnd),v)
            assert bnd<F(v)

    for j,h,target in [(12,1,'11.439846'),(10,1,'11.466316'),(11,3,'11.477787'),(8,1,'11.516336')]:
        cost,bnd=mesh(P,Q,-h,h,j,6,2048)
        print('forward',-h,h,j,6,2048,cost,float(bnd),target)
        assert bnd<F(target)
    for j,target in [(2,'12.699'),(6,'11.968'),(8,'11.835')]:
        for l,u in [(-1,0),(0,1)]:
            cost,bnd=mesh(S,R,l,u,j,4,256)
            print('reverse',l,u,j,4,256,cost,float(bnd),target)
            assert bnd<F(target)

if __name__=='__main__':arch()

def charges():
    check_gamma()
    ell=ln(2)
    for reverse in (0,1):
        if reverse:
            L,a,b=map(F,['2.9999','1.193','2.760'])
            table=[(5,'.553','.465','1.126446215')]
            phi='-.638583277'
        else:
            L,a,b=map(F,['2.999','1.13','2.83'])
            table=[(2,'.54733','.33788','.782287472'),(F(7,3),'.52127','.36924','.880339965'),(3,'.53575','.43078','1.001251167'),(4,'.55021','.46266','1.088577030'),(6,'.56030','.47116','1.150627002')]
            phi='-.644029093'
        R=1-1/L+1/a-1/b
        lam=(1/a-1/b)/R
        assert cost(L,a,b).hi < (F(phi)*ell).lo
        u=(1-1/a)/(2*R);v=(1/a-2/b)/(2*R);w=(1/b-1/L)/R
        Q=u+2*v+w
        print('reverse',bool(reverse),'lambda',float(lam),'Q',float(Q),'Phi/log 2 <',phi)
        S={}
        for k,x,y,t in table:
            g0=gain(L,a,b,F(x),I(0),F(k))
            g1=gain(L,a,b,F(y),ell/2,F(k))
            S[k]=2*(g0+g1)
            check('s_'+str(k),S[k],F(t),F(t)+F(1,10**9))
        if reverse:
            assert lam<F('.416524524')
            assert 24*(lam-Q)-10<F('-4.69704')
            Sdeep=u+F(5,3)*v+w-lam/3
            assert (7*S[5]-17+14*lam-12*Q-12*Sdeep).hi<F('-6.1122')
            assert (8*S[5]-18+F(48,5)*lam-10*(u+v+w)).hi<F('-6.1122')
        else:
            assert lam<F('.443681441') and Q>F('.213391953') and g1.lo>F('.213253892')
            assert (S[6]-S[4]).lo>F('.06204')
            assert (5*(S[2]-lam)).lo>F('1.69303')
            assert ((14*S[F(7,3)]-10*lam-4*S[4])/2).lo>F('1.766')
            assert ((12*S[3]-5*lam-2*S[6]-8*lam/6)/2).lo>F('3.407')
            assert 35*lam-24*Q<F('10.407444')
            assert 30*lam-24*Q<F('8.189037')
            assert (2*S[4]+32*lam-24*Q-2).hi<F('9.253554')
            assert (4*S[4]+32*lam-24*Q-4).hi<F('9.812913')
            assert (5*S[6]+31*lam-20*Q-5-2*g1).hi<F('9.812913')

def ceilings():
    def lg(x):return ln(x)/ln(2)
    def rev(X,e,t):
        K=F('13.472')+24*(1-F('.638583277'))+F(t)+10*F('.416524524')*F('2.3219281')
        return ((K+lg(X))/F('.126446215')+lg(4*X+2)-2*e)/2
    def fwd(X,B,k,e,d):
        return (F(B)+24*(1-F('.644029093'))+F(d)-6*F('.06204')*k-F('1.693')*lg(5))/(2*F('.088577030'))+1-e+lg(F(4*X,4*X-1))
    assert lg(5).hi<F('2.3219281')
    for j,q in [(1,'150.981'),(11,'143.712'),(211,'134.757')]:
        assert fwd(32,'11.725',lg(j),1,'10.407444').hi<F(q)
    for e,t in [(0,'-4.69704'),(1,'-6.1122')]:
        assert rev(32,e,t).hi<F('130.524')
    for k,A,B in [(17,'118.236841','117.510108'),(19,'114.034397','113.307664')]:
        assert fwd(4,'12.238',k,1,'10.407444').hi<F(A)
        assert fwd(2,'12.509',k,0,'9.812913').hi<F(B)
    assert rev(2,0,'-4.69704').hi<F('112.855915')
    assert rev(4,1,'-6.1122').hi<F('110.638267')
    print('All height substitutions checked.')

def curve():
    x=y=F(5)
    for m in range(2,19):
        t=(3*x*x-10*x+5)/(2*y) if m==2 else (y-5)/(x-5)
        X=t*t-x
        y=t*(x-X)-y
        x=X
        assert y*y==x**3-5*x*x+5*x
        a,b=(x/y).as_integer_ratio()
        from math import gcd
        g=gcd(b+a,b-a)
        h=(b+abs(a))//g
        d=2*b//g
        if h<2**31:
            assert m<=8 and any(d%p==0 and d%(p*p)!=0 for p in [2,19,181,619])
            print('m',m,'larger base',h,'linear factor',d)
        else:assert m>=9
if __name__=='__main__':charges();ceilings();curve()
