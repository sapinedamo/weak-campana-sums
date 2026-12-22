"""Check separate forward profiles using exact rational enclosures."""
import sys
sys.dont_write_bytecode=True
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'new17'/'large'))
from scalar import F,I,ln,gain,cost,atan
if not __debug__:raise RuntimeError('Run with assertions enabled')
def lg(x):return ln(x)/ln(2)
def bound(x):return (int(x.lo*10**9),int(x.hi*10**9)+1)
N=2_000_000
partial=F(sum(10**16//j for j in range(1,N+1)),10**16)
assert 2*(16*atan(5,16)-4*atan(239,5))>F('6.283185307')
assert (partial-ln(N)-F(1,N)+ln(F('6.283185307'))).lo>F('2.415092')
def check(r,a,b,x,y,u,v,D,B,target):
 L=F(3)
 a,b,x,y,u,v=(F(i,10**6) for i in (a,b,x,y,u,v))
 R=1-1/L+1/a-1/b
 lam=(1/a-1/b)/R
 Q=(F(1,2)+1/(2*a)-1/b-1/L)/R
 assert 1<a<b/2<L/2<2
 def score(x,y,k):
  return 2*(gain(L,a,b,x,I(0),k)+gain(L,a,b,y,ln(2)/2,k))
 s4=score(x,y,F(4))
 k=F(2) if r==388 else F(7,3)
 s=score(u,v,k)
 g=5*(s-lam) if r==388 else (14*s-10*lam-4*s4)/2
 phi=cost(L,a,b)-F(2,10**6)*(1+2*lam)/4
 fee=24*(1+phi/ln(2))+35*lam-24*Q-g*lg(5)
 Z=F(2**24,r)
 t=F(target)
 assert lg(4*Z+2).hi<F('16.217')+F('.2299')*(t-F('144.06'))
 assert F(D,512*256*131072)-24-12+F(12000,693*(2*131072-1))<F(B)
 cap=(F(B)+fee)/(2*(s4-1))+lg(4*Z/(4*Z-1))
 print(r,'s4, local gain, fee, height (billionths)',*[bound(z) for z in (s4,g,fee,cap)])
 assert cap.hi<t
check(388,1131262,2829228,550044,462531,547592,337790,814586317020,'11.415231','149.212')
check(453,1126221,2827171,550759,463133,520555,369638,814599139331,'11.415977','148.242')
