"""The dyadic loss at order nine, with rational intervals."""
from pathlib import Path
import sys
if not __debug__: raise RuntimeError("enable assertions")
root=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(__file__).resolve().parents[5]
sys.path.insert(0,str(root/'new17/large'))
from scalar import F,ln,gain,cost
L,a,b=map(F,['4.12','1.38','3.6'])
S0=ln(2)/2-ln(3)/4
S1=S0+ln(3)/2
def s(h,w,v):
    return 3*(gain(L,a,b,F(w),S0,F(h))+gain(L,a,b,F(v),S1,F(h)))
diff=9*(s('2.5','.416','.267')-s('2.25','.400','.255'))
R=1-1/L+1/a-1/b
lam=(1/a-1/b)/R
Q3=((1-3/b)/3+(3/b-3/L)/6)/R
base=12*cost(L,a,b)/ln(2)+(3+6*lam-12*Q3)*ln(3)/ln(2)
for label,I in [('loss',diff),('base',base),('total',base+diff)]:print(label,float(I.lo),float(I.hi))
assert F('.598708')<diff.lo<=diff.hi<F('.598709')
assert base.hi<F('.940022') and (base+diff).hi<F('1.540')
