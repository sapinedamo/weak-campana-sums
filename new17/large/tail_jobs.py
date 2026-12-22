"""Create integer-only windows for the maximum-X tail."""
import bisect,gzip,math,sys
from pathlib import Path
if not __debug__:raise RuntimeError("Enable assertions")
def floorroot2(k,n):
 l=1<<(k//n)
 h=2*l
 while l+1<h:
  t=(l+h)//2
  if t**n<=1<<k:l=t
  else:h=t
 return l
def values(low,high,even,den=1):
 with gzip.open(Path(__file__).with_name("factors.csv.gz"),'rt') as f:
  for line in f:
   if not line.startswith(even+","):continue
   side,X,Y,a,b=line.rstrip().split(',')
   X,Y,a,b=map(int,(X,Y,a,b))
   if Y!=den or not 2**low<=X*Y<2**high:continue
   assert X%a==0 and a%2==1
   l,r=0,2**20
   while l+1<r:
    mid=(l+r)//2
    if a*mid**5<=X:l=mid
    else:r=mid
   assert X==a*l**5 and (low<84 or l==a)
   yield X,a,l
M=1000000
# E_A and the ternary surplus, in the order of the first three profiles.
ordinary=[[0,235569,430483,602685,764112],[0,253261,466327,657424,840389],[0,267353,495079,707109,913219]]
ternary=[[316587,636192,953418,1206955,1412295],[361265,672178,982999,1248019,1465387],[406613,714334,1022052,1296391,1523935]]
def fee(i,p,e):
 O,T=ordinary[i],ternary[i]
 if p==3:return max(T[min(e,9)-5],O[4]*e//9 if e>=12 else 0)
 return O[4]*e//9 if e==5 or e>9 else O[e-5]
def windows(row,th,vroot,pure,ea,allowed,den):
 X,m,t=row
 # L is the lower binary log of X times 1024.
 L=(X**1024).bit_length()-1
 J=(den**1024).bit_length()-1
 assert X*den>=2**(54 if ea else 64)
 # Lower D using all of X. Select the corresponding real correction.
 g=15991000+(885*(22425*(L+J)-312415*1024))//1024000
 use_orders=X*den<2**(64 if ea else 74)
 exact=[0,0,0]
 # At lower products also use the actual orders in the joint reverse charge.
 if X*den<2**(64 if ea else 76):
  D=0
  value=X*den
  support=t*den
  p=3
  while support>1:
   if support%p==0:
    e=0
    while support%p==0:support//=p
    while value%p==0:value//=p;e+=1
    assert e>=5
    rate=72873 if e%p==0 else [0,22425,35878,44583,50539,54793][min(5,e-5)]
    logp=(p**1024).bit_length()-1
    D+=e*rate*logp
    if use_orders and X%p==0:
     for i in range(3):exact[i]+=fee(i,p,e)*logp
   p+=2
   if p*p>support and support>1:p=support
  assert value==1
  g=max(g,15991000+(885*(D-312415*1024))//1024000)
 shallow=ea or X*den<2**80
 assert g>=(16780000 if X*den<2**56 else 16820000 if X*den<2**58 else 16860000 if X*den<2**60 else 16900000 if X*den<2**64 else 16980000 if X*den<2**66 else 17000000 if shallow else 17300000)
 A0,A1=th[0],th[-1]
 coeffs=[(95853,113575,235569,118961),(92030,110962,253261,119602)] if ea else [(92030,110962,253261,995842),(89662,110565,267353,907931)]
 Fstar=2113000 if X*den<2**56 else 2112000 if X*den<2**58 else 2111000 if X*den<2**60 else 2110000 if X*den<2**64 else 2108000 if X*den<2**66 else 2107000 if shallow else 2100000
 bases=[]
 for i,(s,q,k,V) in enumerate(coeffs,0 if ea else 1):
  assert ordinary[i][1]==k
  extra=max(k*L*M//6144,exact[i]*M//1024)
  tern=ternary[i][0]*((3**1024).bit_length()-1)*M//1024 if use_orders else 0
  bases.append((s,extra-(V+Fstar)*M,q,tern))
 end=len(allowed)
 for u in range(2 if ea else X%8,end,4 if ea else 8):
  A=X*u**5
  if A>=A1:break
  if A<A0 or not allowed[u] or math.gcd(X*den,u)!=1:continue
  j=bisect.bisect_right(th,A)-1
  h0=144*M+31250*j
  h1=h0+31250
  # Bound log2(|w|^5) via the reverse comparison and two dihedral rows.
  c1=h1-g-2299*(h1-144060000)//10000-(J*M)//1024
  c0=max((s*h0+base+(tern if u%3==0 else 0))//q for s,base,q,tern in bases)
  if c0>=c1:continue
  i0=c0*256//5000000
  i1=-((-c1*256)//5000000)
  lo=vroot[i0];hi=vroot[i1]+1
  assert t*u<2**30
  yield m,(u if pure else t*u),lo,hi
 assert X*end**5>2**150>A1
def main():
 low=int(sys.argv[1]);high=int(sys.argv[2])
 th=[floorroot2(j,32)+int(j%32!=0) for j in range(144*32,150*32+1)]
 assert 149218*32<4775*1000
 th=th[:4775-144*32+1]
 vroot={i:floorroot2(i,256) for i in range(16*256,29*256)}
 even=sys.argv[3] if len(sys.argv)>3 else "C"
 assert even in ('A','C')
 den=int(sys.argv[4]) if len(sys.argv)>4 else 1
 assert den in [1,729,2187,3125,6561,15625,19683,59049,78125,117649] and (den==1 or even=='C')
 rows=sorted(values(low,high,even,den),reverse=True)
 n=2**21
 allowed=bytearray(b'\1')*n
 for step in [5]+[p*p for p in range(2,math.isqrt(n-1)+1)]:
  allowed[::step]=bytes(len(range(0,n,step)))
 print('Range',low,high,len(rows),'factors',file=sys.stderr)
 for m in rows:
  for row in windows(m,th,vroot,low>=84,even=="A",allowed,den):print(*row)
if __name__=='__main__':main()
