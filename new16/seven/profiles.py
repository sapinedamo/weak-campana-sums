"""Directed constants for three additional Gaussian comparisons."""
import sys
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]/'new15/seven'))
from projection import *
class Profile:
    def __init__(self,params,mode):
        L,a,b=self.params=tuple(map(F,params.split()))
        assert 1<a<b/2<L/2<2 and 3<=L<4 and b<=3
        self.mode=mode  # -1 difference, 1 sum, 0 direct
        R=1-1/L+1/a-1/b
        lam=(1/a-1/b)/R
        self.lam=ceil(lam*S)
        Q=(F(1,2)+1/(2*a)-1/b-1/L)/R
        f=lambda x:x*ln(x) if x else I(0)
        phi=I(0)
        bands=[(1/L,1/b,1),(1/b,1/a,2),(1/a,F(1),1)]
        for l,h,i in bands:
            phi+=F(i*i,2)*(f(h)-f(l)-f(h-l)-(h-l)*F('2.41509'))
            for r,t,j in bands:
                if h<=r:phi-=F(i*j,2)*(f(t-l)-f(r-l)-f(t-h)+f(r-h))
                phi+=F((mode or 1)*i*j,4)*(f(h+t)-f(h+r)-f(l+t)+f(l+r))
                for p in (2,3):
                    phi+=i*j*ln(p)*max(0,min(h,t/p)-max(l,r/p))
        self.M=ceil(S*(4+4*phi/(R*ln(2))+(12 if mode else 14)*lam-8*Q-(2 if mode else 0)).hi)
    @cache
    def rate(self,k):
        # k is twice the lower bound for the effective depth.
        L,a,b=self.params
        h=F(k,2)
        # For convenience use rational approximations to the maximizing weights.
        weights={
            -1: {7:('.5362','.4509'),8:('.5418','.4556'),9:('.5455','.4587'),10:('.5482','.4610'),12:('.5517','.4639'),16:('.5551','.4668'),20:('.5567','.4682'),10**6:('.5595','.4705')},
            1: {7:('.5452','.4585'),8:('.5509','.4632'),9:('.5547','.4665'),10:('.5575','.4688'),12:('.5610','.4717'),16:('.5645','.4747'),20:('.5661','.4760'),10**6:('.5690','.4784')},
            0: {8:('.5337','.4488'),10:('.5401','.4541'),12:('.5435','.4570'),16:('.5466','.4599'),20:('.5484','.4614'),10**6:('.5512','.4635')}}[self.mode]
        w=weights[max(j for j in weights if j<=k)]
        t=2*sum(gain(L,a,b,F(u),i*ln(2)/2,h)for i,u in enumerate(w))
        return int((t.lo-1)*S)
    def show(self):
        print('Gaussian mode M lambda, rates for 7*,8,9,10,12,14,16,20,infinite',self.mode,self.M,self.lam,*[self.rate(k) for k in (7,8,9,10,12,14,16,20,10**6) if self.mode or k>=8])
DIFF=Profile('3.12 1.09 3',-1)
SUM=Profile('3 1.095 2.905',1)
FOR=Profile('3.1 1.222 2.86',0)
if __name__=='__main__':
    for p in (DIFF,SUM,FOR):p.show()
