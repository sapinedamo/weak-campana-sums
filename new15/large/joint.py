from scalar import F,I,ln,cost,gain,check_gamma
L,a,b=map(F,['4.9','1.38','3.49'])
S0=I(0);S1=ln(2)/2
R=1-1/L+1/a-1/b
lam=(1/a-1/b)/R
Q=(F(1,2)+1/(2*a)-1/b-1/L)/R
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
def evaluate(m,w,i,j,h):
 c,d=m
 x=Line(w)
 def cond(k,y):
  z=max(0,min(c,y)-d) if k==2 else 0
  v=max(0,c-y+z)
  return v,max(z,y-c+v)
 def nxt(k,y,v,t):
  A=min(c,y)
  return min(y+v,c+t)+(min(A,d+t) if k==2 else 0)-k*y/2
 if j==0: return 2*nxt(i,x,0,0)
 v,t=cond(i,x);V,T=cond(j,2*x)
 out=max(2*nxt(i,x,0,0)+nxt(j,2*x,min(1,2*v),min(1,2*t)),2*nxt(i,x,min(1,V)*F(1,2),min(1,T)*F(1,2))+nxt(j,2*x,0,0))
 if h:
  q=min(2*min(1,v),V)
  out+=nxt(1,4*x,max(min(1,2*V),min(2,4*min(1,v),2*q-1)),min(1,2*T))/2
 return out
def run(m,w,S):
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
   f=evaluate(m,w,i,j,h)
   if pending:
    pts=[left]+sorted(pending)+[right]
    jobs+=list(zip(pts,pts[1:]))
    continue
   ans+=(f.k*ln(right/left)+f.t*(1/left-1/right))/2
 return ans/R
