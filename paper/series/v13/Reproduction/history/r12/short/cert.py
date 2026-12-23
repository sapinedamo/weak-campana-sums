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
n=256
M=40
X=[(2**M*e(k+1,n)+e(k,n)-1)//e(k,n) for k in range(n)]
def run(P,Q,l,u,s,g):
 d=max(len(P),len(Q))-1
 P=P+[0]*(d+1-len(P));Q=Q+[0]*(d+1-len(Q))
 B=[[2**s*q+l*p,2**s*q+u*p] for p,q in zip(P,Q)]
 for _ in range(g):B=gr(B)
 G=2**g
 D=[max((b.norm()+comb(G,j)**2-1)//comb(G,j)**2 for j,b in enumerate(row)) for row in B]
 cost=0
 for x in X:
  w=x**(4*G)
  total=D[-1]
  for j in range(d-1,-1,-1):total=total*w+(D[j]<<(4*G*M*(d-j)))
  cost+=total.bit_length()-4*G*M*d
 bound=QF(cost,2*G*n)-s-2*d+QF(2*d*1000,(2*n-1)*693)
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

if __name__=='__main__':
 intervals=[(0,1,0),(-1,0,0),(-1,1,2),(-1,1,8)]
 tables={
  6: ([113682,110432,123771,165870],[1912,1515,1143,282]),
  5: ([204107,201528,214659,258285],[12950,12635,12238,11563]),
  -5:([208383,207144,218862,262451],[13472,13321,12751,12072]),
  8: ([42964,41934,49676,80016],[1256,1131,76,-2221])
 }
 for k,(expect,upper) in tables.items():
  P,Q=maps(k)
  for (l,u,s),num,cap in zip(intervals,expect,upper):
   cost,bound=run(P,Q,l,u,s,4)
   assert cost==num and bound<QF(cap,1000)
   print(k,l,u,s,cost,str(bound),'<',cap,'/1000')
