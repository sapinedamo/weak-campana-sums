"""Intermediate reverse Gaussian mesh with the row constants used in the local projections."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'fifth'))
import verify as v
if not __debug__:raise RuntimeError('Enable assertions')
v.c=0
A=v.A
a=A(3,4);b=A(3,-4)
R=v.mm([-1,1],v.powp([-b,a],5))
S=v.mm([0,4],v.powp([A(-11,-2),A(11,-2)],4))
z,B=v.mesh(S,R,-1,1,13,6,8192)
print(z,B)
assert z==9839237394 and B<v.F('11.655073')
