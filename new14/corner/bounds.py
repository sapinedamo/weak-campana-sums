"""Check the three upper strips by rational enclosures with the two fixed profiles."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'seven'))
from core import bound,F
assert __debug__
for sign,t,l,h,i,base in [(0,'129.125','119.63','119.85',622200,605000),(1,'129.125','119.63','119.88',622200,605000),(1,'121','108.40','108.93',825000,791000)]:
    m,v,r,sf=('21.200145','2.104259','.2330221','.0363439') if i==622200 else ('15.700631','2.067710','.2313470','.0360513')
    t=F(t)
    x,y=bound(m,v,r,i,sign)
    y=y*F('.036509')/F(sf)
    assert y<t and t-F(i,65536)>F(l)
    assert F(base,65536)<t-F(h)
    _,b=bound(m,v,r,base,sign)
    loss=b*F('.036509')-t*F(sf)
    assert loss<F('.04')<F('.189')
    print(sign,float(t),i,base,float(y),float(t-F(i,65536)),float(loss))
