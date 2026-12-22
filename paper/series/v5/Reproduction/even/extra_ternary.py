"""Reciprocal ternary cancellation on the two even pure rows."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(sys.argv[1]).resolve()))
from bounds import *
assert __debug__
for k,L,t,b,E,gain0 in [
 (1,'4.9999','1.3175','3.9524','.78436','1.03321'),
 (2,'4.901','1.2362','3.7083','.74766','1.12910')]:
    L,t,b,E,gain0=map(F,(L,t,b,E,gain0))
    R=1-1/L+1/t-1/b
    assert 1<b/3<t<L/3
    gain=2*lg(3)/R*(1/t-F(1,3))
    assert gain.lo>gain0>E
    print('case',k,'ternary gain exceeds',gain0)
    rho,V,tau,M=rows[k]
    if k==1:
        P,i,A,C=F('.237'),210218,'110.212','107.004'
    else:
        rho,V=F('.0361402'),F('1.399033')
        P,i,A,C=F('.56819'),404213,'111.912','105.744'
    J,H=arch(i)
    x,y=F(i,65536)+(M+J-E)/tau,(V+H-P)/rho
    assert max(x,y)<F(A) and max(x,y)-F(i,65536)<F(C)
    print('i',i,'a <',A,'c <',C)
