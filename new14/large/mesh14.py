"""Integer certificate of the archimedean bounds. Python standard library."""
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
n=16384
M=40
def scaled(k):
 # Outward bounds for 2^96 (1+1/k)^k. At zero take 2^96.
 H=2**96
 if not k:return H,H
 a,b=H+H//k,H+(H+k-1)//k
 x=y=H
 while k:
  if k&1:
   x=x*a//H; y=(y*b+H-1)//H
  a=a*a//H; b=(b*b+H-1)//H; k//=2
 return x,y
def grid(n):
 A=[scaled(k) for k in range(n)]
 X=[]
 for k in range(n):
  d=(n-k)*A[n-1-k][0]
  X.append(((2**M)*(k+1)*A[k][1]+d-1)//d)
 return X
X=grid(n)
def leading(m,e=0):
 k=max(0,m.bit_length()-79)
 return (m+(1<<k)-1)>>k,e+k
def mul(t,u):return leading(t[0]*u[0],t[1]+u[1])
def rounded_sum(D,x,g):
 w=(x,-M)
 for _ in range(g+2): w=mul(w,w)
 terms=[]
 power=(1,0)
 for t in D:
  terms.append(mul(power,leading(t)))
  power=mul(power,w)
 e=max(a.bit_length()+b for a,b in terms if a)-80
 m=sum((((a-1)>>(e-b))+1 if b<e else a<<(b-e)) for a,b in terms)
 return m,e
def run(P,Q,l,u,s,g):
 d=max(len(P),len(Q))-1
 P=P+[0]*(d+1-len(P));Q=Q+[0]*(d+1-len(Q))
 B=[[2**s*q+l*p,2**s*q+u*p] for p,q in zip(P,Q)]
 for _ in range(g):B=gr(B)
 G=2**g
 D=[max((b.norm()+comb(G,j)**2-1)//comb(G,j)**2 for j,b in enumerate(row)) for row in B]
 cost=0
 for x in X:
  total,offset=rounded_sum(D,x,g)
  # An exact upper enclosure. Sixteen bits of slack before powering.
  e1=total.bit_length()-1
  lead=((total<<48)+(1<<e1)-1)>>e1
  for _ in range(8):
   lead=(lead*lead+(1<<48)-1)>>48
   c0=int(lead>=1<<49)
   lead=(lead+c0)>>c0
   e1=2*e1+c0
  assert lead<=1<<49
  cost+=e1+1+256*offset
 bound=QF(cost,512*G*n)-s-2*d+QF(2*d*1000,(2*n-1)*693)
 return cost, bound
def maps(k):
 global c
 if k==6:
  c=1
  z=A(0,1)
  return mm([0,12*(z-z*z),-12*(z-z*z)],powp([1,z*z],3)),powp([1,z],6)
 c=0
 a=A(3,4);b=A(3,-4)
 if k==5:return mm([0,-4,4],powp([A(11,2),A(0,-4)],4)),powp([b,a-b],5)
 if k==-5:return mm([-1,1],powp([-b,a],5)),mm([0,4],powp([A(-11,-2),A(11,-2)],4))
 if k==8:return [A(-4),A(4)],[A(0),A(0),A(1)]

