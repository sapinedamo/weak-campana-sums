"""Unit-gap numerical implications in R18 §§32 and 34. Python 3 standard library, no floating-point decisions.
The analytic comparison and local inequalities are inputs. No assumption on the outcome of the finite search.
"""
from fractions import Fraction as F
from functools import lru_cache

def q(x):return F(str(x))
@lru_cache(None)
def series(x):
    assert 1<=x<=2
    z=(x-1)/(x+1)
    a=2*sum((z**j)/j for j in range(1,85,2))
    return I(a,a+2*z**85/(85*(1-z*z)))
class I:
    def __init__(self,a,b=None):
        if isinstance(a,I):self.l,self.u=a.l,a.u
        else:self.l,self.u=q(a),q(a) if b is None else q(b)
        assert self.l<=self.u
    def __neg__(self):return I(-self.u,-self.l)
    def __add__(self,y):y=I(y);return I(self.l+y.l,self.u+y.u)
    __radd__=__add__
    def __sub__(self,y):return self+(-I(y))
    def __rsub__(self,y):return I(y)+(-self)
    def __mul__(self,y):
        y=I(y);a=[j*k for j in (self.l,self.u) for k in (y.l,y.u)]
        return I(min(a),max(a))
    __rmul__=__mul__
    def __truediv__(self,y):
        y=I(y);assert y.l>0;return self*I(1/y.u,1/y.l)
    def __lt__(self,y):return self.u<I(y).l
    def __gt__(self,y):return self.l>I(y).u
    def __repr__(self):return f'{float(self.u):.10f}'
@lru_cache(None)
def log(x):
    x=q(x)
    assert x>0
    k=0
    while x>2:x/=2;k+=1
    while x<1:x*=2;k-=1
    # Enclose by rational endpoints on a common denominator.
    v=series(x)+k*series(F(2))
    t=10**34
    return I(F((t*v.l)//1,t),F(1+(t*v.u)//1,t))
l2,l3=log(2),log(3)
# Machin formula for pi, lower bound on gamma, and strict cost parameter.
def atan(b,n):return sum(F((-1)**i,(2*i+1)*b**(2*i+1)) for i in range(n))
pi0=16*atan(5,12)-4*atan(239,3)
T=10**16
n=300000
gamma0=F(sum(T//k for k in range(1,n+1)),T)-log(n)-F(1,n)
G=q('2.41509')
assert gamma0+log(2*pi0)>G
def f(x):return x*log(x) if x else I(0)
def cost(a,b,L,rel=False):
    R=1-1/L+1/a-1/b
    lam=(1/a-1/b)/R
    bands=[(1/L,1/b,1),(1/b,1/a,2),(1/a,F(1),1)]
    C=I(0)
    contacts=[(2,2),(2,4),(3,3)]+([(2,8),(3,9)] if rel else [])
    for l,h,i in bands:
        C+=F(i*i,2)*(f(h)-f(l)-f(h-l)-(h-l)*G)
        for r,t,j in bands:
            if h<=r:C-=F(i*j,2)*(f(t-l)-f(r-l)-f(t-h)+f(r-h))
            C+=F(i*j,4)*(f(h+t)-f(h+r)-f(l+t)+f(l+r))
            C+=F(i*j,2 if rel else 1)*sum(log(p)*max(0,min(h,t/d)-max(l,r/d)) for p,d in contacts)
    phi=C/(2*R)
    if rel:phi+=(1+2*lam)*log(12)/8
    def g(w,d,H):
        w,d=q(w),q(d)
        ans=-H*w
        for u,v,i in [(F(1),a,1),(a,b,2),(b,L,1)]:
            d0=d if i==2 else F(1)
            x=max(u,min(v,d0/w))
            z=max(u,min(v,(2-d0)/w))
            ans+=F(i,2)*(w*log(x/u)+d0*(1/x-1/z)+2*(1/z-1/v)-w*log(v/z))
        return ans/R
    return R,lam,phi,g

def absolute():
    a,b,L=map(q,('1.49','3.60','4.999'))
    R,lam,phi,g=cost(a,b,L)
    H=[l2/2-l3/4,l2/2+l3/4]
    s=3*(g('.4005','2/3',H[0])+g('.2645','2/3',H[1]))
    e=3*(g('.41046','3/4',H[0])+g('.28014','3/4',H[1]))-s
    assert s>'1.162262' and e>'.076278' and phi<'-.295238'
    print('Degree 24  s, e, Phi upper',s,e,phi)
    B=6/R; E=24/R*(1/(2*a)-1/b);D=24/R*(F(1,4)-1/L)
    B3=24/R*(F(1,3)-1/L-(1/b-1/(3*a))/2)
    def gain(w,k,z):
        return z*D+24*w/R*(log(16*a/(L*b))/2+k*log(b/(2*a))-H[0])
    P=[24*lam-B-E-D-gain(F(3,16),0,F(3,4)),3*s+12*lam-B-E/2-D-gain(1/(2*b),F(1,2),1)]
    P+=[m*s-B-D-gain(F(1,4),F(1,4),F(m-2,4)) for m in (4,5,6)]
    P+=[4*s-3*(B+D+gain(F(1,4),F(1,4),1))/4]
    Q=[I(24*lam-B3)]
    for n,w0,w1 in ((3,26777,24951),(4,38818,27224),(5,40626,29052),(6,41333,30561)):
        c0=n-F(3,2);c1=n-F(1,2)
        f0=g(F(w0,100000),1-1/c0,H[0]);f1=g(F(w1,100000),1-1/c1,H[1])
        Q.append(21*lam+n*s-3*(c0*f0+c1*f1)-F(3,2)-3*B3/4)
    assert 3*(f0+f1)>s
    print('P',P,'Q',Q)
    p='-.29637 -.63210 -2.1 -1.55793 -.64686 -1.06628'.split()
    t='5.77417 5.72489 5.30299 4.96399 4.68870'.split()
    assert all(x<y for x,y in zip(P,p)) and all(x<y for x,y in zip(Q,t))
    r=F(2000,64*2**82)
    assert r<F(1,10**18) and (q('1.000001')*q('9.000001')**3)<730
    assert (q('.0214')-r-F(3,10**6))**9>9**9*F(730,64*2**82)
    def cut(i,j,v=0):
        return ((6+q(p[i]))*l2+(6+q(t[j]))*l3-24*q('.295238')+q('.0214')-q('.076278')*v)/(q('.162262')*l2)
    bounds=[cut(0,0),cut(0,0,4*log(5)),cut(5,0),cut(0,2)]
    assert all(x<y for x,y in zip(bounds,['87.351','82.985','82.62','82.76']))
    print('Degree 24  all, ordinary defect, dyadic, ternary',bounds)
    # The degree 24 unit-gap proof only needs 2^83 for noncubes and cube roots below 2^32.
    assert bounds[0]<96 and all(x<83 for x in bounds[1:])

# Independent evaluation of the dyadic recursion.
@lru_cache(None)
def propagate(j,x):
    best=x[j]
    for h,depth in enumerate(x):
        if h==j or not depth:continue
        a=[F(2)**(i-h) for i in range(len(x))]
        b=[min(1,t)*F(1,2) for t in a]
        z=tuple(F(0) if i in (h,j) else max(0,min(a[i]*depth,xi)-b[i]) for i,xi in enumerate(x))
        best=max(best,min(a[j]*depth,b[j]+propagate(j,z)))
    return best

def read(c,D,seq,k):
    low,high=D*k/8,D*(k+1)/8
    n=max(seq)+1
    counts=[0]*n
    score=F(0)
    for j in seq:
        x=[F(0) if not h else c+low*(h==2) for h in counts]
        y=[low*(h==2) for h in counts]
        for r in range(3):
            x,y=[[propagate(i,tuple(t)) for i in range(n)] for t in (x,y)]
            for i,h in enumerate(counts):
                if h:x[i],y[i]=max(x[i],c+y[i]),max(y[i],x[i]-c)
        if not counts[j]:
            inc=min(x[j],c+y[j])
        else:
            assert counts[j]==1
            z=tuple(max(0,y[i]+min(1,F(2)**(i-j))*(c-F(1,2))) if i!=j and e else F(0) for i,e in enumerate(counts))
            inc=D-high+min(propagate(j,z)+low,y[j])
        score+=inc/(2**j)
        counts[j]+=1
    return score

def dyadic(c,D):
    c,D=q(c),q(D)
    weights=[F(88,645),F(56,645),F(8,43)]
    seqs=['322103','322110','22110'] if c else ['223301','112203','11220']
    scores=[min(read(c,D,list(map(int,seq)),k) for k in range(8)) for seq in seqs]
    return F(11,43)*D-sum(s*w for s,w in zip(scores,weights))

def ternary(D):
    D=q(D)
    v=min(D,F(1,2)+(D-F(1,2))/3,F(2,3))
    savings=[min(4*D/9,F(1,9)+v/3),min(D/3,F(2,9)),F(1,6),F(1,3)]
    return F(11,43)*D-sum(w*s/645 for w,s in zip([33,63,212,44],savings))

def root_upper(a,m):
    k=10**15
    lo,hi=0,k
    assert 0<a<1
    while hi-lo>1:
        mid=(lo+hi)//2
        if F(mid,k)**m>=a:hi=mid
        else:lo=mid
    return F(hi,k)

def relative():
    R,lam,phi,g=cost(F(12,5),F(48,5),F(11),True)
    assert R==F(215,176) and lam==F(11,43) and phi<'.145624'
    a,s,b,t=[12*g(F(1,6),d,l2) for d in ('1/2','2/3','3/4',1)]
    assert all(i<j and j<k for i,j,k in [('1.0882065',a,'1.0882066'),('1.3663667',s,'1.3663668'),('1.4535392',b,'1.4535393'),('1.5592022',t,'1.5592023')])
    print('Degree 48  s_d, Phi upper',a,s,b,t,phi)
    data=[('3/8','3/2','539/5160'),('3/8',1,'-121/5160'),('7/16','3/2','357/3440'),('1/2',1,'-16/645'),('5/8','1/2','-63/430'),('3/4',0,'-563/2580'),('7/8',0,'-1163/5160'),(1,0,'-10/43'),('5/16',2,'1241/5160'),('1/4',2,'53/215'),('3/16',2,'1321/5160'),('1/8',2,'137/516'),('1/16',2,'959/3440'),(0,'3/2','93/688'),(0,'7/6','223/3440')]
    L=[dyadic(c,D) for c,D,_ in data]
    assert L==[q(x) for _,_,x in data]
    M=[ternary(d) for d in ('1/2','4/3','9/8',2,'5/3','17/12','61/36')]
    assert M==list(map(q,('44/1935','29/129','59/344','17/43','40/129','127/516','491/1548')))
    losses2=[I(48*L[1])]+[m*s+48*L[m+1] for m in range(3,7)]+[7*s-2*b+36*L[7]-F(3,2)/R]
    losses3=[I(12*M[0]+36*M[1]),I(48*M[2]),3*s-2*b+36*M[1]-1/R]
    print('Degree 48  unit gap, dyadic',losses2,'ternary',losses3)
    assert all(x<'-1.1255' for x in losses2) and all(x<'8.4665' for x in losses3)
    # Only unit-gap rows are required here.
    Y=2**81-1
    eps=18*log(1+root_upper(F(114,10*Y),18))+6*root_upper(F(32,Y),6)+F(32,2**81)+s/Y
    assert eps<'.889292'
    c=(6-q('1.1255'))*l2+q('8.4665')*l3+48*q('.145624')+q('.889292')
    d=81*q('.3663667')*l2
    print('Degree 48  E bound, C upper, 81(s-1)ln 2 lower',eps,c,d)
    assert c<'20.560' and d>'20.569' and c<d and 46*lam/q('.3663667')<q('32.12')

if __name__=='__main__':
    absolute()
    relative()
    print('All numerical unit-gap checks passed.')
