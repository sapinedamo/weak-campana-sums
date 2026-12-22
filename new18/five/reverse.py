"""Check the improved reverse bound for the existing R17 profile."""
import sys
from pathlib import Path
sys.dont_write_bytecode=True
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'new17'/'large'))
from scalar import F,ln,gain,I
if not __debug__:raise RuntimeError('Run with assertions enabled')
L,a,b=[F(i,100000) for i in (293339,113832,274513)]
R=1-1/L+1/a-1/b
lam=(1/a-1/b)/R
u=(1-1/a)/(2*R);j=(1/a-2/b)/(2*R);k=(1/b-1/L)/R
Q=u+2*j+k
s=2*(gain(L,a,b,F(56310,10**5),I(0),F(5))+
     gain(L,a,b,F(47351,10**5),ln(2)/2,F(5)))
assert F('1.129892')<s.lo<=s.hi<F('1.129893')
assert lam/4+F(11,12)*(u+j+k)-Q>F('.03437')
assert 4*j/F('1.129893')>F('.22618')
assert F('15.991')+F('.22618')>F('16.217')
print('u_22',j,'= ',float(j))
print('Slack for small derivative defect > 0.03437')
print('s in (1.129892,1.129893)')
print('4 u_22 /s > 0.22618')
print('Revised base d > 16.217')
