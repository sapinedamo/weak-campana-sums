"""Two independent traversals for the relaxed bounds on coefficients."""
from math import gcd,isqrt
from bisect import bisect_right
assert __debug__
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
def dfs(sides,record):
 def descend(k,x,y,c,d):
  record(x,y,c,d)
  for i in range(k,len(primes)):
   p,h=primes[i]
   if c+h*mi>=B0:break
   for side in sides:
    for r in range(1,5):
     v,b=charges(side,p,r)
     if c+h*v<B0:
      descend(i+1,x*p**r if side==0 else x,y if side==0 else y*p**r,c+h*v,d+h*b)
 descend(0,1,1,0,0)
def collect(out):
 def record(x,y,c,d):
  if x*y==1:return
  j=bisect_right(cuts,d)-1
  for i,b in enumerate(budgets):
   for a in [0,1]:
    if c<(b[j]-354*a)*10**7*L:
     row=out[i*2+a]
     row[0]+=1
     row[1 if x==1 else 2 if y==1 else 3]+=1
     row[4]=max(row[4],x*y)
 return record
out=[[0]*5 for _ in range(4)]
dfs([0,1],collect(out))
other=[[0]*5 for _ in range(4)]
write=collect(other)
A=[]
C=[]
dfs([0],lambda x,y,c,d:A.append((c,x,d)))
dfs([1],lambda x,y,c,d:C.append((c,y,d)))
C.sort()
for a,x,e in A:
 for b,y,f in C:
  if a+b>=B0:break
  if gcd(x,y)==1:write(x,y,a+b,e+f)
assert out==other
print('total A=1 C=1 both>1 max-product')
for row in out:print(*row)
assert out==[[78731,1034,49739,27958,22667121],[47323,757,29920,16646,10556001],[44066,713,27910,15443,9150625],[26446,525,16754,9167,4879681]]
