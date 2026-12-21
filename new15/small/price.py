from scalar import F, I, gain, cost, ln, interval
L,a,b=map(F,['2.99999','1.1785','2.7701'])
R=1-1/L+1/a-1/b
lam=(1/a-1/b)/R
Q=(F(1,2)+1/(2*a)-1/b-1/L)/R
T=24*(lam-Q)-10
phi=cost(L,a,b)/ln(2)
def lg(p):return ln(F(p))/ln(2)
extra=24*(1+phi)+T+10*lam*lg(5)
table=[(5,553859,465738,0),(6,557374,468694,22422),(7,559482,470467,35874),(8,560847,471614,44577),(9,561780,472399,50532),(10,562447,472959,54786),(11,562940,473374,57930),(100000,565280,475342,72863)]
s=F('.127236571')
extraK=F('13.797008')
assert extra.hi<extraK
assert 1<a<b/2<L/2<F('1.5')
for e,w,v,r in table:
    w,v=F(w,1000000),F(v,1000000)
    u=2*(gain(L,a,b,w,I(0),F(e))+gain(L,a,b,v,ln(2)/2,F(e)))
    assert u.lo>1+s+F(r,1000000)
def rate(p,e):
    return F(72863 if not e%p else table[min(e,11)-5][3],1000000)
def charge(p,e):
    return rate(p,e)*e*lg(p).lo
n=8192
def real(r):
    import mesh
    p,q=mesh.maps(-5)
    w=(r-1)**2/(4*r)
    u=-((-w*2**16)//1)
    assert F(u,2**16)>=w
    D,B=mesh.run(p,q,0,u,16,6)
    return int(u),D,-((-B*10**6)//1)
def row(r,B):
    K=F(B,10**6)+extraK
    cost=0
    heights=[]
    for p,e in [(5,6),(7,6),(3,7)]:
        cost+=charge(p,e)
        h=((K-cost)/s+lg(r).hi)/2
        heights.append(-((-h*1000)//1))
    return heights
if __name__=='__main__':
 import sys
 print('Extra',float(extra.hi))
 for t in ['1.5','2','3','4','4.5','5','5.5','6']:
    r=F(t);u,D,B=real(r)
    print(t,u,D,B,row(r,B),flush=True)
