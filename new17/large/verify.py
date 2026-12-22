"""Exact comparisons and joint enumeration for the R17 five-full range."""
from profiles import *
import gzip,hashlib,sys
from pathlib import Path
from functools import lru_cache
from math import isqrt,gcd
home=Path(__file__).resolve().parent
h0,H=F('144.06'),F('149.218')
delta,dh,rho,D0=map(F,['15.991','.2299','.885','.312415'])
rates=reverse()
assert rates==[0,22425,35878,44583,50539,54793,72873]
assert (rates[2]*7*lg(3)).lo>D0*M
assert (rates[-1]*6*lg(3)).lo>D0*M
# Forward and reverse mesh rows.
certs=[(-5,9,17,7,87281494097,87281638048,'11.643945'),
       (5,29,20,8,186470355994,186470430458,'11.416295'),
       (5,9,18,7,88942699558,88942745734,'11.417458')]
for m,p,s,g,neg,pos,B in certs:
 if '--real' in sys.argv:
  import mesh
  assert mesh.n==32768 and mesh.M==40
  f,q=mesh.maps(m)
  if m<0:f,q=q,f
  for l,t,expect in [(-p,0,neg),(0,p,pos)]:
   got,b=mesh.run(f,q,l,t,s,g)
   assert got==expect and b<F(B)
   print('mesh',m,s,l,t,g,got,flush=True)
 assert F(max(neg,pos),512*2**g*32768)-s-12+F(12000,693*65535)<F(B)
 X=F(2**s,p)
 if m==-5:
  assert lg(4*X+2).hi<F('15.981')
  continue
 htest=F('149.20') if p==29 else F(148)
 assert lg(4*X+2).hi<delta+dh*(htest-h0)
 bonus=0 if p==29 else F('.073352')*lg(5)
 cap=(F('15.000823')+F(B)-bonus)/(2*F('.088518674'))+lg(4*X/(4*X-1))
 print_bounds('h',cap)
 assert cap.hi < (H if p==29 else F('148.263'))
tables=[profile(row) for row in rows]
scale=1024
N=2**18
limit=4100000*scale
def root(y,k):
 # Smallest multiple of 10^-12 above or equal to y^(1/k).
 l,h=0,2*10**12
 while l+1<h:
  m=(l+h)//2
  if m**k*y.denominator < y.numerator*10**(12*k):l=m
  else:h=m
 assert h**k*y.denominator>=y.numerator*10**(12*k)
 return F(h,10**12)
@lru_cache(maxsize=None)
def real(d):
 z=root(F(1,2**int(100*d)),100)
 return 6*lg(root(2+z/2,3)+root(z/2,3))
@lru_cache(maxsize=None)
def ceiling(index,parity,k,low=h0):
 s,u,vc,va,*_=tables[index]
 D=max(D0,F(k,20))
 def value(h):
  d=delta+dh*(h-h0)+rho*(D-D0)
  return u*(h-d)-s*h+(va if parity else vc)+M*real(d).hi
 return -((-max(value(low),value(H)))//1)*scale
assert ceiling(0,0,0)<=limit
def sieve():
 bits=bytearray([1])*N
 for p in range(2,isqrt(N-1)+1):
  if bits[p]:
   bits[p*p:N:p]=bytes(len(range(p*p,N,p)))
 return [(p,(p**scale).bit_length()-1) for p in range(3,N,2) if bits[p]]
primes=sieve()
assert tables[0][4][1]*18*scale>limit
@lru_cache(None)
def costrow(z,p,e):
 # Special cases of the prime are 3 and 5. All other p share a table.
 t=[]
 for s,u,vc,va,O,T in tables:
  if z:t.append(u*e)
  elif p==3:t.append(max(T[min(9,e)-5],O[4]*e//9 if e>=12 else 0))
  elif e==5 or e>9:t.append(O[4]*e//9)
  else:t.append(O[e-5])
 return tuple(t)
def dfs(sides,emit):
 def go(j,X,Y,x,y,D,cost):
  emit(X,Y,x,y,D,cost)
  for i in range(j,len(primes)):
   p,b=primes[i]
   if cost[0]+b*tables[0][4][1]>=limit:break
   for z in sides:
    for e in range(5 if p==5 else 6,95):
     # e>=95 would exceed h<149.218 even at p=3.
     C=costrow(z,min(p,7),e)
     assert C[0]>=tables[0][4][1]
     t=tuple(x+b*y for x,y in zip(cost,C))
     if t[0]>=limit:
      # Order five at p=5 can have larger charge than order six.
      if e==5:continue
      break
     k=-1 if e%p==0 else min(e-5,5)
     d=D+e*b*rates[k]
     f=p**e
     r=p**(e%5)
     if z:go(i+1,X,Y*f,x,y*r,d,t)
     else:go(i+1,X*f,Y,x*r,y,d,t)
 go(0,1,1,1,1,0,(0,)*len(tables))
assert 3**95>2**150
out=[set(),set()]
charges={}
def add(X,Y,x,y,D,cost):
 if x*y==1:return
 k=(D*20)//(M*scale)
 for i in [0,1]:
  if all(q<ceiling(j,i,k) for j,q in enumerate(cost)):
   out[i].add((X,Y,x,y))
   charges[X,Y]=(k,cost)
dfs([0,1],add)
first=out
out=[set(),set()]
A=[];C=[]
dfs([0],lambda X,Y,x,y,D,c:A.append((c,X,x,D)))
dfs([1],lambda X,Y,x,y,D,c:C.append((c,Y,y,D)))
C.sort()
for a,X,x,d in A:
 for b,Y,y,e in C:
  if a[0]+b[0]>=limit:break
  if gcd(X,Y)==1:add(X,Y,x,y,d+e,tuple(m+n for m,n in zip(a,b)))
assert out==first
def residues(x,y,sign):
 squares={u*u%25 for u in range(25)}
 vals=[1,7,18,24]
 all_pairs=[(x*u%25,y*v%25) for u in vals for v in vals]
 one=[(a,b) for a,b in all_pairs if (a+sign*b)%25 in squares]
 two=[(a,b) for a,b in one if sign*a*pow(b,-1,25)%25 not in (1,2,13)]
 three=[(a,b) for a,b in two if (a+sign*b)%5]
 return len(one),len(two),len(three)
raw=['even_input,X,Y,a_A,a_C']
for i,side in enumerate('CA'):
 Fset=out[i]
 pairs={(x,y) for X,Y,x,y in Fset}
 print(side,'full',len(Fset),'X',len({X for X,Y,x,y in Fset}),'Y',len({Y for X,Y,x,y in Fset}))
 assert (len(Fset),len(pairs))==[(18474,16920),(1846,1722)][i]
 print('coefficient pairs',len(pairs),sum(x==1 for x,y in pairs),sum(y==1 for x,y in pairs),sum(x*y>max(x,y) for x,y in pairs),max(x*y for x,y in pairs))
 for j,name in enumerate('XY'):
  m=max(r[j] for r in Fset)
  print('maximum',name,m,'log2 up in millibits',-((-lg(m).hi*1000)//1))
 subset=[(x,y) for X,Y,x,y in Fset if X*Y%5]
 plus=[residues(x,y,1) for x,y in subset]
 assert plus==[residues(x,y,-1) for x,y in subset]
 print('joint, 5-unit, residue columns',len(subset),*[sum(x) for x in zip(*plus)])
 for rec in sorted(Fset):
  raw.append(','.join([side]+list(map(str,rec))))
data=('\n'.join(raw)+'\n').encode('ascii')
name=home/'factors.csv.gz'
if '--lists' in sys.argv:name.write_bytes(gzip.compress(data,mtime=0))
assert gzip.decompress(name.read_bytes())==data
assert hashlib.sha256(data).hexdigest()=='f444a9c8ccdd105893cbe29364511f18265f2b112a83e2c99b94423824c746ce'
print(name.name,'decompressed SHA256',hashlib.sha256(data).hexdigest())
# The ratio needs an actual exceptional order on one side.
assert real(F('36')).hi<F('2.002')
for i in [0,1]:
 s,u,vc,va,O,T=tables[0];V=(vc,va)[i]
 extra=min((O[1]*lg(5)).lo,(T[1]*lg(3)).lo,(u*6*lg(3)).lo)
 assert (O[-1]*5//9)>O[1] and 5*u>O[1] and u>s
 dmax=H+(V+2002000-s*H-extra)/u
 c5=(s*h0-V-real(delta).hi*M)/u
 assert dmax<F([46114,37143][i],1000) and c5>F([92768,101739][i],1000)
 print('d upper, C5 lower in millibits',-((-1000*dmax)//1),(1000*c5)//1)
# Height windows for the signed search. Check all factors, including higher orders.
for e in range(5,95):
 for p in (3,5,7):
  if e==5 and p!=5:continue
  for fee,table in zip(costrow(0,p,e),tables):
   assert 6*fee>=e*table[4][1]
assert delta+rho*(68*F('.022425')-D0)>17
assert delta+rho*(80*F('.022425')-D0)>F('17.3')
assert real(F(17)).hi<F('2.107')
assert real(F('17.30')).hi<F('2.100')
print('Both signed window bounds checked.')
assert delta+rho*(66*F('.022425')-D0)>17
assert delta+rho*(64*F('.022425')-D0)>F('16.98')
assert real(F('16.98')).hi<F('2.108')
assert delta+rho*(60*F('.022425')-D0)>F('16.9')
assert real(F('16.9')).hi<F('2.110')
import tail_jobs
for p in [3,5,7]:
 for e in range(5 if p==5 else 6,95):
  assert costrow(0,p,e)[:3]==tuple(tail_jobs.fee(i,p,e) for i in range(3))
assert [t[-1][0] for t in tables[:3]]==[v[0] for v in tail_jobs.ternary]
print('Signed search rates matched to the four-profile calculation.')
assert real(delta).hi<F('2.135')
assert delta+rho*(58*F('.022425')-D0)>F('16.86')
assert real(F('16.86')).hi<F('2.111')
assert delta+rho*(56*F('.022425')-D0)>F('16.82')
assert real(F('16.82')).hi<F('2.112')
assert delta+rho*(54*F('.022425')-D0)>F('16.78')
assert real(F('16.78')).hi<F('2.113')
