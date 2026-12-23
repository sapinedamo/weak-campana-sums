"""Rational interval verification of the reciprocal square comparison."""
from pathlib import Path
from fractions import Fraction as F
import sys
if not __debug__:
    raise RuntimeError('Enable assertions')
root=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(__file__).resolve().parents[5]
sys.path.insert(0,str(root/'new17'/'large'))
sys.dont_write_bytecode=True
from scalar import ln, gain, cost, check_gamma
check_gamma()
L,a,b=F(4),F(5,4),F(15,4)
R=1-1/L+1/a-1/b
lam=(1/a-1/b)/R
q2=((1-1/a)/2+(1/a-2/b)+(2/b-F(1,2))/2)/R
q3=(F(1,3)-1/L)/R
assert (R,lam,q2,q3)==(F(77,60),F(32,77),F(23,77),F(5,77))
g0=gain(L,a,b,F('.43'),ln(2)/2-ln(3)/4,F(3))
g1=gain(L,a,b,F('.31'),ln(2)/2+ln(3)/4,F(3))
s=3*(g0+g1)
B3=6*lam-12*q3
Bact=9*g0+3*g1+4*lam-3
assert Bact.hi<B3 and F('1.18392')<s.lo and s.hi<F('1.184')
phi=cost(L,a,b)
def report(tag,x):
    print(tag,'in millionths',int((x.lo*10**6)//1),-int((-x.hi*10**6)//1))
for tag,x in [('s',s),('active at three',Bact),('Phi/ln2',phi/ln(2))]:
    report(tag,x)
assert F('2.2683')**3-3*F('2.2683')>2*(1+F('1.414214'))
assert F('1.414214')**2>2 and F('2.088')**2<F('4.5366')
assert F('2.088')**3-3*F('2.088')>2*F('1.414214')
V=(6*ln(F('4.5366'))+24*phi+(6+2*B3)*ln(3))/ln(2)
report('V',V)
B=24*(lam-q2)
for n,x in zip(['0','2','4','>=6'],[V+B,V+B+2*s-2,V+12*(lam-q2)+4*s-4,V+16*lam-12*q2+2*s-4]):
    report('n='+n,x)
    assert x.hi<F('18.30')
assert 2*F('.18392')*77/256>F('.110639')
assert (F('.18392')*F('2.55')+F('18.30'))*77/256<F('5.646')
assert (3+2*F('1.414214'))**20<2**51
print('PASS reciprocal constants')
