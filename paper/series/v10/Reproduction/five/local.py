"""Gaussian rows with exact piecewise affine integration. Run with assertions enabled."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'fifth'))
from verify import F,I,ln,gain
if not __debug__:raise RuntimeError('Enable assertions')
class Line:
    def __init__(self,m=0,b=0):
        self.m,self.b=F(m),F(b)
    def __neg__(self):return Line(-self.m,-self.b)
    def __add__(self,o):
        t=aff(o)
        return Line(self.m+t.m,self.b+t.b)
    __radd__=__add__
    def __sub__(self,o):return self+(-o)
    def __rsub__(self,o):return -self+o
    def __mul__(self,q):return Line(self.m*q,self.b*q)
    __rmul__=__mul__
    def __truediv__(self,q):return self*F(1,q)
    def __lt__(self,o):
        v=self-o
        if v.m and l < -v.b/v.m < r:cuts.add(-v.b/v.m)
        return v.m*(l+r)/2+v.b<0
    def __gt__(self,o):return aff(o).__lt__(self)
def aff(x):return x if isinstance(x,Line) else Line(0,x)
def score(c,d,w,S):
    global l,r,cuts
    def N(k,y,v,t):
        return min(y+v,c+t)+(min(y,c,d+t) if k==2 else 0)-k*y/2
    def vt(k,y):
        z=max(min(y,c)-d,0) if k==2 else 0
        v=max(c-y+z,0)
        return v,max(z,y-c+v)
    def D(q):return min(1,2*q)
    def E(q):return min(F(1),q)*F(1,2)
    val=I(0)
    tasks=[(F(1),a,1,2),(a,b/2,2,2),(b/2,L/2,2,1),(L/2,F(2),2,0)]
    while tasks:
        l,r,i,j=tasks.pop();cuts=set()
        x=Line(w)
        if j:
            v,t=vt(i,x);u,s=vt(j,2*x)
            n=max(2*N(i,x,0,0)+N(j,2*x,D(v),D(t)),N(j,2*x,0,0)+2*N(i,x,E(u),E(s)))/2
        else:n=N(i,x,0,0)
        if cuts:
            pts=[l,*sorted(cuts),r]
            tasks.extend((x1,x2,i,j) for x1,x2 in zip(pts,pts[1:]))
        else:
            n=aff(n)
            val+=n.m*ln(r/l)+n.b*(1/l-1/r)
    return (val-S*w)/R
def init(s):
    global a,b,L,R,lam,u,v,w,Q,Q0
    a,b,L=map(F,s.split())
    R=1-1/L+1/a-1/b
    lam=(1/a-1/b)/R
    u=(1-1/a)/(2*R);v=(1/a-2/b)/(2*R);w=(1/b-1/L)/R
    Q=u+2*v+w;Q0=Q-v
def g(z,i,k):return gain(L,a,b,F(z),i*ln(2)/2,F(k))
def upper(x,y):
    print('upper millionths',-((-x.hi*10**6)//1),y)
    assert x.hi<F(y)
def lower(x,y):
    print('lower millionths',x.lo*10**6//1,y)
    assert x.lo>F(y)
init('1.13 2.83 2.999')
s4=2*(g('.55021',0,4)+g('.46266',1,4))
s6=2*(g('.56030',0,6)+g('.47116',1,6))
for k in (8,32):
    s=2*(g('.56030',0,k)+g('.47116',1,k))
    if k==32:s=2*(g(".57",0,k)+g(".48",1,k))
    lower((s-s4)*(8 if k==8 else 6)*ln(3)/ln(2),'1.013')
lower((s6-s4)*6*ln(7)/ln(2),'1.013')
lower((F('3.407')-F('1.69303'))*ln(5)/ln(2),'1.013')
D4=4*s4+29*lam-20*Q-4*(3*u/4+5*v/4+w)-4
upper(D4,'8.37082')
A=score(F(1),F(1,2),F('.41'),I(0));B=score(F(2),F(1),F('.64'),ln(2)/2)
lower(A,'.30924');lower(B,'.39999')
upper(6*s4+28*lam-20*Q-5-2*(A+B),'8.26827')
upper(5*s6+(28+F(2,3))*lam-20*Q-5-2*g('.47116',1,6)-8*(s6-s4),'8.28134')
init('1.193 2.760 2.9999')
g0=g('.553',0,5);g1=g('.465',1,5);s=2*(g0+g1)
B1=score(F(1),F(0),F(2,5),I(0))
B2=score(F(2),F(2),F(".91"),ln(2)/2);B3=3*g('.414',1,3);A3=3*g('.532',0,3)
for val,floor in zip([B1,B2,B3,A3],['.2351','.4451','.5288','.9661']):lower(val,floor)
upper(8*s-18-12*Q0,'-10.7387')
for j in range(1,6):
    M={1:2*(B1+B2),2:2*(2*g0+B3),3:2*(A3+4*g1)}.get(j,j*s+2*g1)
    d=1-F(j,5)
    S=u*d+v*(min(1,2*d)+d)+w*min(1,2*d)-lam*d
    upper((8+j)*s-18-M-10*(Q0+S+(v/5 if j==1 else 0)),'-9.1618')
