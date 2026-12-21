from core import *
from functools import cache
assert __debug__
@cache
def caps(k,i,loss=0):
    sig=int(k>0)
    m,v,r,sf=('21.200145','2.104259','.2330221','.0363439') if k<2 else ('15.700631','2.067710','.2313470','.0360513')
    x,y=bound(F(m)-F(loss,100),v,r,i,sig)
    return x,y*F('.036509')/F(sf),F(sf)
def cut(k,lower,upper):
    t=F(lower,1000);z=F(upper,1000)
    def index(ltest):
        l=0;h=15*65536
        while h-l>1:
            j=(l+h)//2
            if ltest(j):h=j
            else:l=j
        return h
    i=index(lambda j:caps(k,j)[1]<t)
    j=index(lambda j:caps(k,j)[0]>=z)
    low=(1000*(t-F(i,65536)))//1
    high=ceil(1000*(max(caps(k,j)[0],z)-F(j,65536)))
    base=(65536*(lower-high))//1000
    _,y,sf=caps(k,base)
    loss=ceil(1000000*(y-t)*sf)
    assert loss<189000 and low> (116000 if k<2 else 100000)
    assert caps(k,i)[1]<t and low<high and z<=F('129.125')
    l=index(lambda j:caps(k,j,55)[0]>=z)
    high3=ceil(1000*(max(caps(k,l,55)[0],z)-F(l,65536)))
    assert high3<high
    print(k,lower,upper,low,high,i,j,base,loss,l,high3,flush=True)
if __name__=='__main__':
    for t in range(129000,127999,-125):
        for k in [0,1]:cut(k,t,t+125)
        if t>=128125:cut(2,120750-2*(129000-t),121000-2*(129000-t))
