from core import *
L,a,b=map(F,'4.9999 1.3333 3.9998'.split())
R=1-1/L+1/a-1/b
f=lambda x:x*ln(x)
D=sum(F(i*j,4)*(f(h+t)-f(h+r)-f(l+t)+f(l+r)) for l,h,i in [(1/L,1/b,1),(1/b,1/a,2),(1/a,F(1),1)] for r,t,j in [(1/L,1/b,1),(1/b,1/a,2),(1/a,F(1),1)])
U=12*D/(R*ln(2))
E=7*F('.04864')*lg(11)
print('U E',fmt(U),fmt(E))
K=F('20.753219')-(U+E).lo
print('K',float(K))
assert U.lo>F('5.404795') and E.lo>F('1.177867')
assert K<F('14.170557')
for j,V,M,d in [(643627,'2.12610','14.170557','.17982055'),(498811,'1.58110','16.00675','.1835246'),(469490,'1.39510','16.00675','.1835246')]:
    x,y=bound(M,V,d,j,1)
    a=max(x,y);c=a-F(j,65536)
    print(j, float(a),float(c))
    assert a<128 and c<F('118.18')
