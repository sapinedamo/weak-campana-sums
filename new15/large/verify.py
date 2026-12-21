"""Exact checks and coefficient enumeration. Add --real for the large integer mesh."""
import sys
from profiles import *
assert __debug__
for power,j,values,fee,cap in [(16,11,[84674682542,84674909695],'11.430092','149.296'),(19,17,[91089515505,91089559393],'11.417146','149.223')]:
 if '--real' in sys.argv:
  import mesh
  for l,h,D in [(-j,0,values[0]),(0,j,values[1])]:
   d,b=mesh.run(*mesh.maps(5),l,h,power,7)
   print('mesh',power,l,h,d,flush=True)
   assert d==D
 assert F(max(values),512*128*32768)-power-12+F(12000,693*65535)<F(fee)
 X=F(2**power,j)
 h=(F('15.000823')+F(fee))/(2*F('.088518674'))+lg(4*X/(4*X-1))
 print('Height',float(h.hi),cap)
 assert h.hi<F(cap)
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
@lru_cache(maxsize=None)
def real(d):
 z=rootup(F(1,2**int(100*d)),100)
 return 6*lg(rootup(2+z/2,3)+rootup(z/2,3))
tables=[profile(row) for row in data]
H=[F('144.06'),F('149.298')]
D0=F('.314017')
RHO=F('.887')
dh=F('.224')
costs=[]
dcuts=[D0]+[F(i,2) for i in [1,2,3,4,5,6,8,10,12]]
for delta in [F('13.383'),F('15.795')]:
 for parity in [0,1]:
  bounds=[]
  for D in dcuts:
   row=[]
   for fees,u,s,T,V in tables:
    f=fr(fees[parity])
    def budget(h):
     d=delta+dh*(h-H[0])+RHO*(D-D0)
     return fr(u)*(h-d)-fr(s)*h+f+real(d)
    row.append(up(max(budget(h).hi for h in H)))
   bounds.append(row)
  costs.append(bounds)
  fees,u,s,T,V=tables[1]
  cmin=(fr(s)*H[0]-fr(fees[parity])-real(delta).hi)/fr(u)
  print('C_5 >',float(cmin),'d <',float(H[1]-cmin),'maximum y_C',bounds[0][1]/u,'weights',bounds)
from math import gcd,isqrt
from bisect import bisect_right
N=2**18
L=1024
B0=8133*10**7*L
cuts=[d*L for d in [0,50000,100000,150000,200000,250000,300000,400000,500000,600000]]
budgets=[[8133,8126,8107,8091,8075,8062,8049,8028,8011,7998], [7706,7702,7691,7681,7673,7665,7659,7647,7637,7630]]
def sieve():
 m=bytearray(b'1')*N
 for p in range(2,isqrt(N-1)+1):
  if m[p]==49:
   m[p*p:N:p]=b'0'*len(range(p*p,N,p))
 return [(p,(p**L).bit_length()-1) for p in range(3,N,2) if m[p]==49]
primes=sieve()
def charges(s,p,r):
 e=5+r
 D=39589 if (p,r)==(3,1) else e*(2254 if r==1 else 3599)
 if s==0:
  extra=([11869,17670,21523,24035] if p==3 else [7727,12343,15345,17454])[r-1]*10**5
 else:extra=142009*10**4
 return e*extra+12596*D,D
mi=min(charges(s,p,r)[0] for s in [0,1] for p in [3,5] for r in range(1,5))
assert mi>48*10**8 and 18*L*mi>B0
@lru_cache(maxsize=None)
def nextcosts(s,p,r):
 return tuple((r+5)*(u if s else (V if p==3 else T)[r-1]) for fees,u,sig,T,V in tables)
def dfs(sides,record):
 def descend(k,x,y,c,d,w):
  record(x,y,c,d,w)
  for i in range(k,len(primes)):
   p,h=primes[i]
   if c+h*mi>=B0:break
   for side in sides:
    for r in range(1,5):
     v,b=charges(side,p,r)
     if c+h*v<B0:
      W=tuple(a+h*f for a,f in zip(w,nextcosts(side,3 if p==3 else 5,r)))
      descend(i+1,x*p**r if side==0 else x,y if side==0 else y*p**r,c+h*v,d+h*b,W)
 descend(0,1,1,0,0,(0,0,0))
def collect(out):
 def record(x,y,c,d,w):
  if x*y==1:return
  j=bisect_right(cuts,d)-1
  for i,b in enumerate(budgets):
   for a in [0,1]:
    if c<(b[j]-354*a)*10**7*L and all(k<z*L for k,z in zip(w,costs[i*2+a][j])):
     row=out[i*2+a]
     row[0]+=1
     row[1 if x==1 else 2 if y==1 else 3]+=1
     row[4]=max(row[4],x*y)
     row[5]=max(row[5],y)
     row[6].add(y)
     row[7].add((x,y))
 return record
out=[[0]*6+[set(),set()] for _ in range(4)]
dfs([0,1],collect(out))
other=[[0]*6+[set(),set()] for _ in range(4)]
write=collect(other)
A=[]
C=[]
dfs([0],lambda x,y,c,d,w:A.append((c,x,d,w)))
dfs([1],lambda x,y,c,d,w:C.append((c,y,d,w)))
C.sort()
for a,x,e,g in A:
 for b,y,f,h in C:
  if a+b>=B0:break
  if gcd(x,y)==1:write(x,y,a+b,e+f,tuple(i+j for i,j in zip(g,h)))
assert out==other
print('total a_A=1 a_C=1 both>1 max-product max-a_C number-a_C')
for row in out:print(*row[:6],len(row[6]))
# A separate restriction at five
L1,a1,b1=map(F,['2.99999','1.13117','2.82924'])
R=1-1/L1+1/a1-1/b1
lam=(1/a1-1/b1)/R
def s(k,w,v):
 return 2*(gain(L1,a1,b1,F(w),I(0),k)+gain(L1,a1,b1,F(v),ln(2)/2,k))
s2=s(F(2),'.54759','.33779')
s4=s(F(4),'.55005','.46254')
s7=s(F(7,3),'.52127','.36924')
assert ((14*s7-10*lam-4*s4)/2-5*(s2-lam)).lo > F('.073352')
K=F('11.688679')+24*(1-F('.638583277'))-F('6.1122')+10*F('.416524524')*F('2.3219281')
assert (((K+12-D0)/F('.126446215')+lg(16386)-2)/2).hi<F('148')
assert ((F('15.000823')+F('11.439846')-F('.073352')*lg(5))/(2*F('.088518674'))+lg(F(16384,16383))).hi<F('148.389')
assert (6*lg(rootup(2+F(1,2**41),3)+rootup(F(1,2**41),3))).hi<F('2.001')
for parity,V in enumerate(tables[1][0]):
 assert H[1]-(fr(tables[1][2])*H[1]-fr(V)-F('2.001'))/fr(tables[1][1])<F(['51.312','46.008'][parity])
# Enumeration of the exceptional factor in C
thresholds=[39232,33928,35907,30603]
def exceptional(T):
 def dfs(c,i):
  yield c
  for j in range(i,len(primes)):
   p=primes[j][0]
   if c*p**5>=2**40:break
   t=c*p**(5 if p==5 else 6)
   while t**1000<2**T:
    yield from dfs(t,j+1)
    t*=p
 return sorted(dfs(1,0))
B=[]
for i,t in enumerate(thresholds):
 assert costs[i][0][1]*1000<tables[1][1]*t
 b=exceptional(t)
 assert len(b)==len(set(b))==[227,109,143,66][i]
 print('exceptional upper exponent',t,'/1000, count',len(b))
 B.append(set(b))
from pathlib import Path
import gzip,hashlib
home=Path(__file__).resolve().parent
lines=['even_input,a_A,a_C,survives_S']
ex=['even_input,C_over_C5,within_signed_bound']
for i,side in enumerate(['C','A']):
 assert out[i+2][7] <= out[i][7]
 for x,y in sorted(out[i][7]):
  lines.append(f'{side},{x},{y},{int((x,y) in out[i+2][7])}')
 for n in sorted(B[i]):
  ex.append(f'{side},{n},{int(n in B[i+2])}')
for name,rows in [('coefficients.csv.gz',lines),('exceptional.csv.gz',ex)]:
 raw=('\n'.join(rows)+'\n').encode('ascii')
 if '--lists' in sys.argv:
  (home/name).write_bytes(gzip.compress(raw,mtime=0))
 assert gzip.decompress((home/name).read_bytes())==raw
 print(name,'decompressed SHA256',hashlib.sha256(raw).hexdigest())
assert [row[:6]+[len(row[6])] for row in out]==[[49006,118,41423,7465,707281,130321,119],[12929,61,11388,1480,142805,14641,62],[20230,80,17181,2969,279841,28561,81],[5447,38,4833,576,83521,2401,39]]
