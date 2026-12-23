"""Exceptional coefficients and the cuts that suffice for the two even differences."""
from windows import *
from math import floor
def certify(k,P,E,H):
    P,E,H=map(F,(P,E,H))
    r,V,t,M=map(float,rows[k])
    z=2**((r*float(H)-V+float(P))/6)
    i=int(-3*log2((z**3-2)/(3*z))*N)+2
    assert 0<i and max(A(k,i,P),C(k,i,E))<H,(k,float(P),float(E),float(H),i,float(A(k,i,P)),float(C(k,i,E)))
    print('enclosure',k,round(float(P),6),round(float(E),9),float(H),i)
def cost(k,p):
    return 7*F('.04823' if k==1 else '.046')*lg(p).lo
def late(k,h):
    b=F(h,100)
    _,j=cuts(k,b,b)
    assert C(k,j)<b
    cap=int(-((-(b-F(j,N))*1000)//1))
    print('after',k,h,j,cap)
out=open('families.txt','w')
def generate(k,tag,p,e,lo,hi,P,E):
    for h in reversed(range(lo,hi)):
        row=band(k,h,3**5 if tag==1 else 1,p**e,P,E)
        if row:print(*row,tag,p,e,file=out,flush=True)
# 1: A has 3^5, 2: A has 3^4, 3: 3 does not divide A.
for k,H,p0,r8 in [(1,10900,29,'.08110'),(2,11780,19,'.078')]:
    minimum=F(H,100)
    E=cost(k,p0)
    R8=8*F(r8)*lg(5).lo
    assert min(cost(k,5)+cost(k,7),7*F('.180')*lg(7).lo,8*F(r8)*lg(7).lo,
               9*F('.099')*lg(5).lo,F('2.26'))>E
    certify(k,0,E,minimum)
    if k==1:
        assert F('.0635')*5*lg(7).lo>F('.886')
        certify(k,'.886',0,minimum)
        certify(k,'.576',cost(k,5),minimum)
        certify(k,'.576',0,'110.85')
        certify(k,'.237',cost(k,11),minimum)
        certify(k,'.237',cost(k,5),'110.22')
        certify(k,'.237',R8,minimum)
        certify(k,0,R8,'109.41')
        generate(1,1,1,0,10900,11085,F('.576'),0)
        generate(1,2,5,7,10900,11022,F('.237'),cost(k,5))
        generate(1,3,5,8,10900,10941,0,R8)
    else:
        certify(k,0,R8,minimum)
    for p,end in ([(5,11214),(11,11068),(13,11037),(17,10988),(19,10968),(23,10933)]
                    if k==1 else [(5,11930),(11,11834),(13,11814),(17,11782)]):
        certify(k,0,cost(k,p),F(end,100))
        generate(k,3,p,7,H,end,0,cost(k,p))
    late(k,H)
