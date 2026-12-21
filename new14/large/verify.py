from scalar import *
def lg(x):return ln(x)/ln(2)
L,a,b=map(F,['2.99999','1.13117','2.82924'])
R=1-1/L+1/a-1/b
lam=(1/a-1/b)/R
Q=(F(1,2)+1/(2*a)-1/b-1/L)/R
def s(k,w,v):
 return 2*(gain(L,a,b,F(w),I(0),k)+gain(L,a,b,F(v),ln(2)/2,k))
s2=s(F(2),'.54759','.33779')
s4=s(F(4),'.55005','.46254')
s7=s(F(7,3),'.52127','.36924')
b5=5*(s2-lam)
b7=(14*s7-10*lam-4*s4)/2
fee=24*(1+cost(L,a,b)/ln(2))+35*lam-24*Q-b5*lg(5)
import sys
assert __debug__
def upper(a,b):
 assert interval(a).hi<F(b)
def lower(a,b):
 assert interval(a).lo>F(b)
lower(s4,'1.088518674')
lower(b5,'1.696027')
lower(b7,b5.hi)
upper(fee,'15.000823')
upper(lam,'.443172')
print('Forward row checked.')
rev=[(11,9311387378,'11.688679'),(13,9839237394,'11.655073')]
fwd=[(16,11,(42337340892,42337454505),'11.430356'),(19,17,(45544756565,45544778519),'11.417409')]
if '--real' in sys.argv:
 import mesh,mesh14
 for s,D,B in rev:
  p,q=mesh.maps(-5)
  actual,cap=mesh.run(q,p,-1,1,s,6)
  assert D==actual
  print('reverse',s,D,flush=True)
 for s,j,Ds,B in fwd:
  for (l,h),D in zip([(-j,0),(0,j)],Ds):
   actual,cap=mesh14.run(*mesh14.maps(5),l,h,s,7)
   assert D==actual
   print('forward',s,l,h,D,flush=True)
for s,D,B in rev:
 upper(F(D,512*64*8192)-s-12+F(12000,693*16383),B)
for s,j,Ds,B in fwd:
 upper(F(max(Ds),512*128*16384)-s-12+F(12000,693*32767),B)
t=F('.126446215')
E0=F('.314017')
h0=F('144.06')
def K(B):
 return F(B)+24*(1-F('.638583277'))-F('6.1122')+10*F('.416524524')*F('2.3219281')
def d0(B,S):
 return (2*t*(h0+1)+2-K(B)+E0-2*lg(F(4097,4096))+S)/(1+t)
lower(2*t/(1+t),'.224')
lower(1/(1+t),'.887')
lower(d0('11.835',F('2.683525')),'15.6')
for d,y in [('13.25',11),('15.6',13)]:
 assert 2**int(20*F(d)) > (4*2**y+2)**20
for i,(S,H,d) in enumerate([('0','149.298','13.383'),('2.683525','149.225','15.795')]):
 S=F(S)
 _,_,B=rev[i]
 s,j,Ds,bf=fwd[i]
 X=F(2**s,j)
 lower(d0(B,S),d)
 upper(((K(B)+lg(X)-S-E0)/t+lg(4*X+2)-2)/2,['149.211','149.032'][i])
 upper((F('15.000823')+F(bf))/(2*F('.088518674'))+lg(4*X/(4*X-1)),H)
print('Both real splits verified.')
L,a,b=map(F,['4.90','1.38','3.49'])
R=1-1/L+1/a-1/b
lam=(1/a-1/b)/R
Q3=(F(1,3)-1/(2*b)-1/(2*L)+(1/a-3/L)/6)/R
S0=ln(2)/2-ln(3)/4
S1=S0+ln(3)/2
B3=6*lam-12*Q3
def g(i,k,w):
 return gain(L,a,b,F(w),[S0,S1][i],F(k,2))
s5=3*(g(0,5,'.402')+g(1,5,'.258'))
for e,m,n,extra in [(6,'.264','.258','.11869'),(7,'.334','.272','.17670'),(8,'.401','.281','.21523'),(9,'.413','.289','.24035')]:
 k=e-3
 v=3*(k*g(0,k,m)+(k+2)*g(1,k+2,n))+3-e*s5+B3
 lower(v/e,extra)
 assert (e+5)*F('.16921')>e*F(extra)
for e,w,v,extra in [(7,'.4194','.2811','.12343'),(8,'.4238','.2895','.15345'),(9,'.4267','.3002','.17454')]:
 lower(3*(g(0,e,w)+g(1,e,v))-s5,extra)
print('Higher-order charges verified.')
def rootup(y,k):
 # binary search for a rational upper bound on y^(1/k)
 l=0
 h=2*10**10
 while l+1<h:
  m=(l+h)//2
  if m**k*y.denominator < y.numerator*10**(10*k): l=m
  else:h=m
 assert h**k*y.denominator >= y.numerator*10**(10*k)
 return F(h,10**10)
def real(d):
 z=rootup(F(1,2**int(100*d)),100)
 return 6*lg(rootup(2+z/2,3)+rootup(z/2,3))
bins=[E0]+list(map(F,['.5','1','1.5','2','2.5','3','4','5','6']))
def budgets(delta):
 u=F('.142009')
 rate=F('.096102')
 assert u*(1-F('.224'))>rate
 assert u*F('.887')>F('.12596')
 hs=[h0,145,146,147,148,149,F('149.315')]
 budgets=[]
 for D in bins:
  high=max((u*(h-delta-F('.224')*(h-h0))-rate*h+F('1.111')+F('.12596')*E0+real(delta+F('.224')*(l-h0)+F('.887')*(D-E0))).hi for l,h in zip(hs,hs[1:]))
  budgets.append(int(-((-high*1000)//1)))
 return budgets
tables=[budgets(F(z)) for z in ['13.383','15.795']]
print(tables)
from ast import literal_eval
from pathlib import Path
data=Path(__file__).with_name('count.py').read_text().splitlines()
assert tables==literal_eval(next(v for v in data if v.startswith('budgets=')).split('=',1)[1])
print('Budget table matches coefficient traversal.')
