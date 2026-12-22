"""R17 local constants. All displayed rate and budget units are millionths."""
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(ROOT/'new16'/'seven'))
from profiles import *
from reciprocal import Reciprocal,PLAIN
class Sharp(Reciprocal):
    def __init__(self,row):
        self.z,self.t=map(F,row.split()[5:])
        super().__init__(' '.join(row.split()[:5]),0)
    @cache
    def ternary(self,e):
        if e!=7:return super().ternary(e)
        L,a,b=self.row
        # Short H=2, D=1. On the long rows inertia descent gives D=H=3.
        z,t=self.z,self.t
        assert L*z<3
        f=6*z
        q=clip_integral(b/3,a,2,-f)+clip_integral(1,b/3,3,-f)+clip_integral(a,L/3,-3,f)
        short=2*gain(L,a,b,z,S0,F(2))+q/(3*self.R)
        long=3*gain(L,a,b,t,S1,F(10**6))
        return int(((3+self.B0-7*self.s+6*(short+long))*lg(3)).lo*S)
DS=[Sharp(row) for row in [
    '4.646 1.33334 3.99999 .41436 .30841 .30574 .32854',
    '4.476 1.31142 3.93424 .42173 .31422 .31120 .33440',
    '4.42424 1.29384 3.88151 .42580 .31603 .31419 .33766',
    '4.71 1.33334 3.99999 .41296 .30632 .30500 .32762']]
assert DS[0].ternary(7)>PLAIN.ternary(7)
class Direct:
    def __init__(self,row):
        L,a,w,v,k=map(F,row.split())
        d=L/4;t=1/(4*k)
        assert 5<=L<6 and 1<a<d<t<2 and 4*k>F(1,2)
        R=1+1/a-F(1,2)-1/L
        lam=(1/a-F(1,2))/R
        bands=[(1/L,F(1,2),1),(F(1,2),1/a,2),(1/a,F(1),1)]
        f=lambda x:x*ln(x) if x else I(0)
        phi=I(0)
        for l,h,i in bands:
            phi+=F(i*i,2)*(f(h)-f(l)-f(h-l)-(h-l)*F('2.41509'))
            for r,t0,j in bands:
                if h<=r:phi-=F(i*j,2)*(f(t0-l)-f(r-l)-f(t0-h)+f(r-h))
                phi+=F(i*j,4)*(f(h+t0)-f(h+r)-f(l+t0)+f(l+r))
                for p,pe in [(2,2),(3,3),(2,4),(5,5)]:
                    phi+=i*j*ln(p)*max(0,min(h,t0/pe)-max(l,r/pe))
        phi/=2*R*ln(2)
        g=lambda i,z,u:gain(L,a,F(2),F(u),[S0,S1][i],F(z))
        s=3*(g(0,2,w)+g(1,2,v))
        Q3=((1-1/a)/2+1/a-3/L)/(3*R)
        b3=6*lam-12*Q3
        b6=6*s-3-9*g(0,'1.5','.313')-15*g(1,'2.5','.309')
        b7=9*g(0,2,w)+3*g(1,2,v)-3
        # Short weight 1/10 in the 11,21 joint calculation needs 3x<=1/2.
        # If L>5, reduce it to 1/(2L), uniformly over the orbit.
        de=(ln(L/(3*a))/2+ln(F(3,2))/2-S0)/(2*L*R)
        b4=4*s-3+3*lam-6*Q3-9*g(1,'1.5','.231')-6*de
        fifth=3+b3-5*s
        for i,z in enumerate(map(F,['.2763','.2652'])):
            h=F(1+i)
            assert z*L/3<1
            q=clip_integral(1,a,h,-3*z*h)
            q+=clip_integral(a,L/3,-3,3*z*h) if i else 1/a-3/L
            fifth+=6*(h*g(i,h,z)+q/(3*R))
        self.tern=[int((v0*lg(3)).lo*S)for v0 in [b3-b4,fifth,b3-b6,b3-b7]]
        assert min(self.tern)>0
        H=F(5,4)*(1-1/a)-k*ln(a)-(1/a-1/d)/4-(1/d-F(1,2))+k*ln(t/d)+(1/t-F(1,2))/2-k*ln(2/t)
        V=12*phi+(3+b3)*lg(3)-6*(H-2*k*S0)/R
        self.M=ceil(V.hi*S)
        self.rate=int((s.lo-1)*S)
        self.ex=[int(S*(3*(g(0,F(e,2),x)+g(1,F(e,2),y))-s).lo) for e,x,y in
             [(5,'.404','.307'),(6,'.426','.318'),(10**6,'.51','.319')]]
        assert min(self.ex)>0
        print('Direct',row,'rate M ternary(4 5 6 >=7) extra(5 6 free)',self.rate,self.M,*self.tern,*self.ex)
    def penalty(self,p,e):
        if p==3:
            return min(self.tern[e-4],self.tern[-1])
        k5,k6,k0=self.ex
        return (5*(k0 if p==5 else k5) if e==5 else 6*k6)*low(p)//1024
FF=[Direct(row)for row in [
    '5.01857 1.16219 .36910 .28046 .13624',
    '5.01067 1.14645 .37051 .28153 .13727',
    '5.00693 1.13967 .37113 .28200 .13774']]
class Improved(Profile):
    def __init__(self,row,mode):
        self.x,self.y=map(F,row.split()[3:])
        super().__init__(' '.join(row.split()[:3]),mode)
        self.show()
    @cache
    def rate(self,k):
        L,a,b=self.params
        t=2*sum(gain(L,a,b,w,i*ln(2)/2,F(k,2))for i,w in enumerate([self.x,self.y]))
        return int((t.lo-1)*S)
GG=[DIFF,Improved('3.13149 1.09766 3 .53477 .44970',-1),
    Improved('3.09080 1.08839 2.99037 .53810 .45249',-1)]
