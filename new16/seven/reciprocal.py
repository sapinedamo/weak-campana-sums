"""Two further reciprocal dihedral tests with the R15 ternary pivot."""
from profiles import *
from local import weights
class Reciprocal:
    def __init__(self,params,signed):
        L,a,b,x,y=map(F,params.split())
        self.row=L,a,b
        assert 1<L/4<a<b/2<2 and 1<b/3<a<L/3<3 and L<5
        self.R=R=1-1/L+1/a-1/b
        lam=(1/a-1/b)/R
        Q=(F(1,2)-1/L+1/(2*a)-1/b)/R
        Q3=(F(1,3)-1/(2*b)+1/(6*a)-1/L)/R
        self.B0=B0=6*lam-12*Q3
        self.s=3*(gain(L,a,b,x,S0,F(7,2))+gain(L,a,b,y,S1,F(7,2)))
        self.rate=int((self.s.lo-1)*S)
        T=24*cost(L,a,b)/ln(2)+(6+2*B0)*lg(3)+6*lg(F('4.5366'))
        f=lambda x:x*ln(x)
        B=[(1/L,1/b,1),(1/b,1/a,2),(1/a,F(1),1)]
        D=sum(F(i*j,4)*(f(h+t)-f(h+r)-f(l+t)+f(l+r)) for l,h,i in B for r,t,j in B)
        saving=12*D/(R*ln(2)) if signed else 0
        delta=24/R*((1-4/L)/8+(ln(4*a/L)+ln(4/b))/16-S0/8)
        M=T+24*(F(3,2)*lam-Q)-delta-saving
        self.M=ceil(S*M.hi)
        print('Reciprocal',params,'signed',signed,'rate M ternary7',self.rate,self.M,self.ternary(7))
    @cache
    def ternary(self,e):
        L,a,b=self.row
        t=3+self.B0-e*self.s
        for i,z in enumerate(weights.get(e,('.425','.323'))):
            H=F(e-3+2*i,2)
            d=H-(F(1,2) if (2*H)%3==0 else 1)
            w=F(z)
            assert w*L/3<1 and 3*d>=H
            f=3*w*H
            q=clip_integral(b/3,a,H,-f)+clip_integral(1,b/3,2*H-d,-f,H-d)+clip_integral(a,L/3,-3*d,f)
            t+=6*(H*gain(L,a,b,w,(S0,S1)[i],H/(H-d))+q/(3*self.R))
        return int((t*lg(3)).lo*S)
    @cache
    def bonus(self,k):
        L,a,b=self.row
        x,y={8:('.418','.317'),9:('.421','.320'),10:('.423','.321'),11:('.423','.321'),12:('.425','.323'),13:('.425','.323')}.get(k,('.427','.324'))
        t=3*(gain(L,a,b,F(x),S0,F(k,2))+gain(L,a,b,F(y),S1,F(k,2)))-self.s
        assert t.lo>0
        return int(S*t.lo)
    @cache
    def extra(self,w):
        p=3;r=0
        while w>1:
            if w%p==0:
                e=0
                while w%p==0:w//=p;e+=1
                if p==3:r+=1024*self.ternary(e)
                else:r+=e*self.bonus(10**6 if e%p==0 else e)*low(p)
            p+=2
        return r//1024
    def test(self,c,w,C):
        return self.rate*c//B+self.extra(w)+(self.ternary(7) if C%3==0 and w%3 else 0)-self.M
PLAIN=Reciprocal('4.646 1.33334 3.99999 .41436 .30841',0)
SIGNED=Reciprocal('4.84 1.33334 3.99999 .410 .302',1)
