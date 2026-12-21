from core import *
def up(x,b):assert interval(x).hi<F(b),fmt(x)
def down(x,b):assert interval(x).lo>F(b),fmt(x)
def decide(M,V,rho,sign,s='.036509'):
    l,h=0,20*65536
    while l+1<h:
        j=(l+h)//2
        X,Y=bound(M,V,rho,j,sign,s)
        if X<Y:l=j
        else:h=j
    T,i=min((max(bound(M,V,rho,k,sign,s)),k) for k in (l,h))
    A=F(1+((100*T)//1),100)
    C=F(1+((100*(T-F(i,65536)))//1),100)
    print('cut',M,V,rho,sign,s,i,float(A),float(C),flush=True)
    assert T<A and T-F(i,65536)<C
    return i,A,C
def reverse(n,params):
    L,a,b,w,v,x,y=map(F,params.split())
    assert 1<L/4<a<b/2<2 and 1<b/3<a<L/3<3 and L<5
    R=1-1/L+1/a-1/b
    lam=(1/a-1/b)/R
    Q=(F(1,2)-1/L+1/(2*a)-1/b)/R
    Q3=(F(1,3)-1/(2*b)+1/(6*a)-1/L)/R
    b3=6*lam-12*Q3
    def g(j,h):return gain(L,a,b,[w,v][j],[S0,S1][j],F(h,2))
    s=3*(g(0,6)+g(1,6))
    for e in range(6,10):
        f=6 if e==6 else min(6,e-3)
        B=3*((e-3)*g(0,f)+(e-1)*g(1,min(6,e-1)))+3-e*s+b3
        down(B,'.68')
    down(3*(g(0,7)+g(1,7))-s,'.044' if n==9 else '.04')
    down(3*(g(0,8)+g(1,8))-s,'.071' if n==9 else '.05')
    T=24*cost(L,a,b)/ln(2)+(6+2*b3)*lg(3)+6*lg(F('4.5366'))
    J=6*(local(x,S0,L,a,b,R,n)+local(y,S1,L,a,b,R,n))
    K=T+n*s-4+12*((2-F(n-4,6))*lam-Q)-J
    f=lambda x:x*ln(x)
    D=sum(F(i*j,4)*(f(h+t)-f(h+r)-f(l+t)+f(l+r)) for l,h,i in [(1/L,1/b,1),(1/b,1/a,2),(1/a,F(1),1)] for r,t,j in [(1/L,1/b,1),(1/b,1/a,2),(1/a,F(1),1)])
    U=12*D/(R*ln(2))
    print('reverse n s T J K U K-U',n,*map(fmt,(s,T,J,K,U,K-U)))
    if n==9:
        down(s,'1.1824731')
        up(K,'13.437')
    else:
        rho=F((s.lo*10**7)//1,10**7)-1
        M=F(1+((K.hi*10**6)//1),10**6)
        assert rho==F('.1860427') and M==F('16.557904')
        for sign in [1,0]:decide(M,'1.460',rho,sign)
        Ms=F(1+(((K-U).hi*10**6)//1),10**6)
        assert Ms==F('11.177965')
        decide(Ms,'1.460',rho,1)
def diff():
 L,a,b,w,v=map(F,'5 1.1355 2.2711 .35984 .27333'.split())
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
 extra=3*(G0('2.5',w)+G1('2.5',v))-s
 down(extra*5*lg(5),'.768')
 down(s,'1.031970')
 up(T,'1.282506')
 for e,B in enumerate((B4,B5,B6,B7),4):down((b3-B)*lg(3),['.17','.87','1.92','2.45'][e-4])
 down(F('.768')*lg(7)/lg(5),'.92')
 down(F('.768')*lg(11)/lg(5),'.941')
 down(F('.768')*6*lg(7)/(5*lg(5)),'.941')
 up(6*lg(upperroot(1,2)), '6.36832')
 for m,x,y,cap,ratios in [(12,'.4872','.2262','-3.1012',[76,78,81,84,87,90]),(13,'.4474','.2378','-2.7749',[52,54,56,58,60,63,65,67])]:
    H=F(m,2)
    J=6*(local(H*F(x),S0,L,a,b,R,m,'wide')+local(H*F(y),S1,L,a,b,R,m,'wide'))
    V=T+s*m-J
    print('m s T J V',m,*map(fmt,(s,T,J,V)))
    up(V,cap)
    assert F(cap)+6-F('.768')<83*F('.031970')
    for M in ['16.250632','15.469142']:
        decide(M,cap,'.18119504',0,'.031970')
        decide(M,cap,'.18119504',1,'.031970')
    for h,k in enumerate(ratios,83):
        x=F(k,100)
        val=F(cap)+6*lg(upperroot(cbrt(x),1)).hi
        assert val<h*F('.031970')
if __name__=='__main__':
    reverse(9,'4.98 1.282 3.648 .414 .272 1.076 .508')
    reverse(7,'4.901 1.2362 3.7083 .41759 .27994 .38576 .27081')
    diff()
