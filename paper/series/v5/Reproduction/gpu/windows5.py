"""Directed projection for the difference with an even term. Argument: repo/new18/direct."""
import sys,math
sys.dont_write_bytecode=True
sys.path.insert(0,sys.argv[1])
from bounds import cut,rows,F
assert __debug__
def root(h,e):
    i=int(2**(float(h)/e))
    def ok(x):return x**(e*h.denominator)>=1<<h.numerator
    while not ok(i):i+=1
    while ok(i-1):i-=1
    return i
def rectangle(k,h):
    b=F(h,100);top=b+F(1,100)
    m,n=((5,0),(0,7))[k-1]
    r,V=rows[k][:2]
    z=2**(float((r*b-V)/6))
    t=-3*math.log2((z**3-2)/(3*z))
    i=math.floor(t*65536)+2
    assert cut(k,i)[1]<b
    l=F((b-F(i,65536))*1000//1,1000)
    j=65536*(3 if k==1 else 7)
    for step in (100000,10000,1000,100,10,1):
        while cut(k,j)[0] < top:j+=step
        while j>0 and cut(k,j)[0]>=top:j-=step
    v=F(-(-(top-F(j,65536))*1000//1),1000)
    assert max(top,cut(k,j)[0])-F(j,65536)<=v
    x,X=root(b-m,4),root(top-m,4)
    y,Y=root(l-n,6),root(v-n,6)
    assert x**4<<m>Y**6<<n
    print(k,h,i,j,x,X,y,Y,flush=True)
for k,low,high in ([(1,11218,11400),(2,11954,12100)] if len(sys.argv)==2 else [(2,11834,11859)] if sys.argv[2]=='last' else [(1,11094,11218),(2,11859,11954)]):
    for h in range(high-1,low-1,-1):rectangle(k,h)
