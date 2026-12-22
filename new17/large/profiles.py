"""R17. All comparisons use rational intervals and integer weights."""
import joint
from scalar import F,I,ln,gain,cost
if not __debug__:raise RuntimeError("Enable assertions")
M=10**6
def lg(x):return ln(x)/ln(2)
def lo(x):return (x.lo*M)//1
def hi(x):return -((-x.hi*M)//1)
def print_bounds(label,x): print(label,lo(x),hi(x))
def w(x):return F(x,100000)
def reverse():
 L,a,b=map(w,[293339,113832,274513])
 R=1-1/L+1/a-1/b
 lam=(1/a-1/b)/R
 assert 1<a<b/2<L/2<2 and L<3
 u=(1-1/a)/(2*R)
 j=(1/a-2/b)/(2*R)
 k=(1/b-1/L)/R
 Q=u+2*j+k
 Qp=u+F(5,3)*j+k
 rates=[]
 for e,(x,y) in zip([5,6,7,8,9,10,100000],[(56310,47351),(56667,47652),(56882,47832),(57020,47948),(57115,48028),(57183,48085),(57471,48327)]):
  s=2*(gain(L,a,b,w(x),I(0),F(e))+gain(L,a,b,w(y),ln(2)/2,F(e)))
  if e==5:s5=s
  rates.append(lo(s-s5) if e>5 else 0)
 T=7*s5-17+18*lam-12*Q-12*Qp
 bands=[(1/L,1/b,1),(1/b,1/a,2),(1/a,F(1),1)]
 f=lambda x:x*ln(x)
 dr=2*sum(i*j*(f(h+t)-f(h+r)-f(l+t)+f(l+r)) for l,h,i in bands for r,t,j in bands)/(R*ln(2))
 K=24*(1+cost(L,a,b)/ln(2))+T+10*lam*lg(5)-dr
 print('Reverse s5, T, dr, K-B',lo(s5),hi(T),lo(dr),hi(K),'extra rates',rates)
 d0=rates[1]*6*lg(5)/M
 print_bounds('D0',d0)
 for B in ['11.655073','11.643945']:
  delta=(2*(s5-1)*F('145.06')+2-K-F(B)+F(lo(d0),M)-2*lg(F(32769,32768)))/s5
  print_bounds('delta',delta)
  assert delta.lo>F('15.981')
 print_bounds('2t/s',2*(s5-1)/s5)
 print_bounds('1/s',1/s5)
 assert lo(s5)==1129892 and hi(T)==-5734311 and lo(dr)==2711178 and hi(K)==10284397
 assert lo(d0)==312415 and lo(delta)>=15991000
 assert (2*(s5-1)/s5).lo>F('.2299') and (1/s5).lo>F('.885')
 return rates
rows=[

 (1347,2352,73090,[(37455,28460,1,15875),(39481,29999,23382,19050),(40867,31052,34192,21167),(41876,31751,37455,22679),(42773,31751,39481,23813)]),
 (1400,2456,70274,[(36697,27883,1,15913),(38682,29392,22444,19095),(40039,30423,33499,21217),(41342,31175,36697,22732),(42873,31747,38682,23869)]),
 (1430,2540,69288,[(36197,27504,1,16012),(38155,28991,21837,19214),(39619,30009,32756,21349),(41600,30750,36197,22874),(43140,31314,38155,24018)]),
 (1438,3568,66021,[(39286,25228,1,16285),(40413,26593,18373,19542),(41077,27526,27560,21713),(41503,28387,39286,23264),(41792,29438,40413,24427)])]
def profile(row):
 a,b,v,raw=row
 L,a,b=F(5),F(a,1000),F(b,1000)
 R=1-1/L+1/a-1/b
 lam=(1/a-1/b)/R
 assert 1<L/4<a<L/3 and 1<b/2<2 and b/3<a
 Q2=((1-1/min(a,b/2))/2+max(0,1/a-2/b)+(1/max(a,b/2)-F(1,2))/2+(1-4/L)/4)/R
 Q3=(F(1,6)+1/(6*a)-1/L+max(0,F(1,6)-1/(2*b)))/R
 B3=6*lam-12*Q3
 B2=16*lam-12*Q2-2
 S0,S1=ln(2)/2-ln(3)/4,ln(2)/2+ln(3)/4
 def base(c,x,y):
  return 3*(gain(L,a,b,x,S0,c)+gain(L,a,b,y,S1,c))
 def bonus(c,t):
  assert t*L/3<=1
  trim=lambda z:max(F(1),min(L/3,z))
  q=trim((c-1)/(3*c*t));r=trim(1/(3*t))
  return (1-1/q+c*(1/q-1/r)-3*c*t*ln(r/q))/(3*R)
 ordinary=[]
 ternary=[]
 for e,row in enumerate(raw,5):
  x,y,z,t=map(w,row)
  s=base(F(e,2),x,y)
  if e==5:s5=s
  c=F(e-3,2)
  s0=gain(L,a,b,z,S0,c)
  s1=gain(L,a,b,t,S1,c+1)
  total=6*(c*s0+(c+1)*s1+bonus(c,z)+bonus(c+1,t))+3+B3-e*s5
  ordinary.append(lo((s-s5)*e) if e>5 else 0)
  ternary.append(lo(total))
 assert (3+B3-9*gain(L,a,b,x,S0,F(9,2))-3*gain(L,a,b,y,S1,F(9,2))).lo>0
 assert (3*(s0+s1)-s5).lo>0
 assert ordinary==sorted(ordinary) and ternary==sorted(ternary)
 joint.L,joint.a,joint.b,joint.R=L,a,b,R
 B2a=5*s5-6*(joint.run(w(v),S0)+joint.run(F(0),S1))
 V=12*cost(L,a,b)/ln(2)+(3+B3)*lg(3)
 val=(lo(s5-1),-((-2*lam*M/5)//1),hi(V+B2),hi(V+B2a),ordinary,ternary)
 print(a,b,*val)
 return val
if __name__=='__main__':
 reverse()
 for row in rows:profile(row)
