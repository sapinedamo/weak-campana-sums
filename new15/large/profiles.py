from scalar import *
import joint
from functools import lru_cache
def lg(x):return ln(x)/ln(2)
def down(x):
 return int(interval(x).lo*10**6)
def up(x):
 return -int((-interval(x).hi*10**6)//1)
def fr(x):
 return F(x,10**6)
data=[
(1438,3568,67774,26520,
[(39286,25228,26421,23030),(40413,26593,26421,25228),(41078,27527,32779,26593),(41503,28387,39286,27527),(41793,29438,40413,28387)]),
(1364,2400,69006,31873,
[(37150,28228,31375,25768),(39160,29755,31375,28228),(40534,30799,33913,29755),(41535,31560,37150,30799),(42938,31873,39160,31560)]),
(1430,2540,69334,31519,
[(36197,27504,31227,25108),(38155,28992,31227,27504),(39619,30009,33043,28992),(41600,30750,36197,30009),(43141,31315,38155,30750)])]
S0=ln(2)/2-ln(3)/4
S1=S0+ln(3)/2
def profile(row):
 a,b,w0,w1,table=row
 L,a,b=F('4.9999'),F(a,1000),F(b,1000)
 R=1-1/L+1/a-1/b
 lam=(1/a-1/b)/R
 u=up(2*lam/5)
 assert 1<L/4<a<L/3 and 1<b/2<2 and b/3<a
 Q2=((1-1/min(a,b/2))/2+max(0,1/a-2/b)+(1/max(a,b/2)-F(1,2))/2+(1-4/L)/4)/R
 Q3=(F(1,6)+1/(6*a)-1/L+max(0,F(1,6)-1/(2*b)))/R
 B3=6*lam-12*Q3
 B2=16*lam-12*Q2-2
 def g(i,w,h):
  return gain(L,a,b,F(w,100000),[S0,S1][i],h)
 E=[]
 T=[]
 for e,(x,y,z,w) in enumerate(table,5):
  r=F(e-3,2)
  s=3*(g(0,x,F(e,2))+g(1,y,F(e,2)))
  if e==5:s5=s
  s3=3*(g(0,z,r)+g(1,w,r+1))
  t=6*r*g(0,z,r)+6*(r+1)*g(1,w,r+1)+3+B3-s5*e
  if e==5:assert t.lo>0
  else:
   E.append(down(s-s5))
   T.append(down(t/e))
 assert (s3-s5).lo>0 and all(t*e<=T[-1]*9 for e,t in enumerate(T,6))
 joint.L,joint.a,joint.b,joint.R=L,a,b,R
 B2a=5*s5-6*(joint.run((F('2.5'),F('.5')),F(w0,100000),S0)+joint.run((F('2.5'),F('.5')),F(w1,100000),S1))
 V=12*cost(L,a,b)/ln(2)+(3+B3)*lg(3)
 print('profile',a,b,'V',up(V+B2),up(V+B2a),'u',u,'sigma',down(s5-1),'charges',E,T,'B2',up(B2),up(B2a),'B3',up(B3))
 return (up(V+B2),up(V+B2a)),u,down(s5-1),E,T
if __name__=='__main__':
 for row in data:profile(row)
