from core import *
def check(m,a,b,w,v,x,y):
 L,a,b,w,v=map(F,['5',a,b,w,v])
 R=1-1/L+1/a-1/b
 lam=(1/a-1/b)/R
 Q3=((1-1/a)/2+1/a-3/L)/(3*R)
 b3=6*lam-12*Q3
 G0=lambda h,k:gain(L,a,b,F(k),S0,F(h))
 G1=lambda h,k:gain(L,a,b,F(k),S1,F(h))
 s=3*(G0(2,w)+G1(2,v))
 B4=4*s-3+3*lam-6*Q3-9*G1('1.5','.231')
 B5=5*s-3-6*G0(1,'.313')-12*G1(2,v)
 B6=6*s-3-9*G0('1.5','.313')-15*G1('2.5','.309')
 B7=9*G0(2,w)+3*G1(2,v)-3
 T=12*cost(L,a,b)/ln(2)+(3+b3)*lg(3)
 H=F(m,2)
 J=6*(local(H*F(x),S0,L,a,b,R,m,'wide')+local(H*F(y),S1,L,a,b,R,m,'wide'))
 V=T+s*m-J
 assert s.lo>F('.033123' if m==10 else '.033479')+1
 assert V.hi<F('-2.56119' if m==10 else '-2.16872')
 assert V.hi+F('6.36832')-83*(s.lo-1)<F('1.058' if m==10 else '1.421')
 for r,B in zip(['.178','.87','1.92','2.45'],[B4,B5,B6,B7]):assert ((b3-B)*lg(3)).lo>F(r)
 print('m s T J V available',m,*map(fmt,(s,T,J,V,V+F('6.36832')-83*(s-1))))
 for e,u,j in [(5,'.40','.30'),(6,'.42','.31'),(7,'.44','.32'),(8,'.45','.32'),(1000000,'.51','.32')]:
    ex=3*(G0(F(e,2),u)+G1(F(e,2),j))-s
    if e in [5,6,1000000]:assert ex.lo>F({5:'.07789',6:'.11597',1000000:'.21258'}[e])
    if e==5:
        for p,r in [(7,'1.09'),(11,'1.34'),(13,'1.421')]:assert (ex*5*lg(p)).lo>F(r)
    if e in [6,1000000]:assert (ex*(6 if e==6 else 5)*lg(5)).lo>F('1.421')
    print(e,fmt(ex),[fmt(ex*e*lg(p))for p in (5,7,11,13,17,19,23,29)])
 print('three',*[fmt((b3-B)*lg(3)) for B in [B4,B5,B6,B7]])
check(10,'1.122','2.2441','.3621','.2751','.4864','.2034')
check(11,'1.1176','2.2353','.3626','.2756','.435','.2121')

assert 6*lg(upperroot(1,2)).hi<F('6.36832')
from budget import params
for m,(s,V) in params.items():
 for ep in [0,1]:
    k,A=[(44341,'90.69'),(63680,'92.86'),(76436,'92.64'),(92971,'94.49')][(m-10)*2+ep]
    x,y=bound('16.250632',V,'.18119504',k,ep,s)
    print('cut',m,ep,k,float(x),float(y))
    assert max(x,y)<F(A) and max(x,y)-F(k,65536)<F('93.1')
L,a,b,w,v=map(F,'4.9999 1.311 3.9329 .4036 .27745'.split())
def rate(w,v,j):return 3*(gain(L,a,b,w,S0,F(j,2))+gain(L,a,b,v,S1,F(j,2)))
for j,r in [(7,'.04808'),(8,'.07979')]:
    t=rate(F('.4078'),F('.2973'),j)-rate(w,v,6)
    assert t.lo>F(r)
    print('Row I extra',j,fmt(t))
assert 50000**60>1<<931
