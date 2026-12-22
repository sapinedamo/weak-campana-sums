"""Piecewise affine dyadic integration. Based on the R15 joint.py."""
from scalar import F,I,ln
class Line:
 def __init__(self,k=0,t=0): self.k=F(k);self.t=F(t)
 def __add__(self,v):
  return Line(self.k+v.k,self.t+v.t) if isinstance(v,Line) else Line(self.k,self.t+v)
 __radd__=__add__
 def __neg__(self):return Line(-self.k,-self.t)
 def __sub__(self,v):return self+(-v)
 def __rsub__(self,v):return v+(-self)
 def __mul__(self,t):return Line(self.k*t,self.t*t)
 __rmul__=__mul__
 def __truediv__(self,t):return Line(self.k/t,self.t/t)
 def __lt__(self,v):
  d=self-v
  if d.k and left< -d.t/d.k < right:pending.add(-d.t/d.k)
  return d.k*(left+right)+2*d.t < 0
 def __gt__(self,v):return (-self)<(-v)
def evaluate(w,i,j,h):
 # Adapt the upper quotient from integrated:seven12quot to 11 and 111.
 H,d=F(5,2),F(1,2)
 x=Line(w)
 p=min(F(1),2*(H-x))
 b=max(F(0),p+2*x-H)
 gain=x/2+(min(H,2*x+p)-x)/2
 if j==2:
  g=min(H,1+2*x)
  gain+=(min(g,d+b)-x)/2
  b=max(b,g-d)
 if i==2:
  gain+=min(x+min(F(1),max(F(0),H-2*x-1+b))/2,d+min(F(1),b)/2)-x/2
 if h:
  v=H-2*x+b
  r=min(F(1),H-x+min(F(1),b)/2)
  z=max(min(F(1),2*v),min(F(2),4*r,2*min(2*r,v)-1))
  gain+=(min(4*x+z,H+min(F(1),2*b))-2*x)/4
 return gain
def run(w,S):
 global left,right,pending
 ans=-w*S
 pts=sorted({F(1),L/4,a,b/2,F(2)})
 for l,r in zip(pts,pts[1:]):
  i=1+int(l>=a)
  j=1+int(l<b/2)
  h=l<L/4
  jobs=[(F(l),F(r))]
  while jobs:
   left,right=jobs.pop()
   pending=set()
   f=evaluate(w,i,j,h)
   if pending:
    pts=[left]+sorted(pending)+[right]
    jobs+=list(zip(pts,pts[1:]))
    continue
   ans+=(f.k*ln(right/left)+f.t*(1/left-1/right))
 return ans/R
