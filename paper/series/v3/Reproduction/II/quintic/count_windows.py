"""Independent verification of the u and signed w counts by Moebius inversion.
Run in the directory containing windows.txt and results.txt. Requires NumPy."""
import math,numpy as np
from functools import lru_cache
from collections import defaultdict
assert __debug__
def floorroot(n,k):
    low,high=0,1<<((n.bit_length()+k-1)//k)
    while high-low>1:
        m=(low+high)//2
        if m**k<=n:low=m
        else:high=m
    return low
D=1<<15
mu=np.ones(D+1,dtype=np.int64)
mu[0]=0
for t in range(2,D+1):
    if all(t%d for d in range(2,math.isqrt(t)+1)):
        mu[t::t]*=-1
        mu[t*t::t*t]=0
@lru_cache(None)
def base(side,X,Y):
    # u=scale*z, where z is odd, squarefree and coprime to 3,5,X,Y.
    scale=(2 if side=='A' else 1)*(3 if X%3 else 1)
    mod=10 if side=='A' else 40
    m=3*X*Y
    divisors=[(1,1)]
    p=3
    while m>1:
        if m%p==0:
            divisors.extend([(d*p,-sign) for d,sign in divisors])
            while m%p==0:m//=p
        p+=2
    q=[d for d in range(1,D+1) if mu[d] and math.gcd(d,30*X*Y)==1]
    weights=mu[q]
    a=np.array(q,dtype=np.int64)**2
    result=[]
    for d,b in divisors:
        assert d<int(2**32)
        v=a*d
        inv=np.array([pow(t,-1,mod) if math.gcd(t,mod)==1 else 0 for t in range(mod)])
        for s in range(1,mod,2):
            if s%5==0 or (side=='C' and scale*s%8!=X%8):continue
            # Count z=v*k with k == res mod mod.
            res=inv[v%mod]*s%mod
            r=next(r for r in range(120 if side=='A' else 60)
                   if r%3==1 and (r%8==1 if side=='A' else r%4==2) and (Y*r+X*scale*s)%5==0)
            result.append((v,res,b*weights,r))
    return scale,mod,result
def rows(side,x,y,i,l,h,m,n):
    assert 0<l<h<2**30 and 0<m<=n<2**28
    assert (x*(l-1)**5)**8 < 1<<(1152+i) <= (x*l**5)**8
    assert (x*(h-1)**5)**8 < 1<<(1153+i) <= (x*h**5)**8
    scale,mod,params=base(side,x,y)
    step=120 if side=='A' else 60
    low,high=(l-1)//scale,(h-1)//scale
    nm=nt=0
    for v,res,w,r in params:
        top=np.searchsorted(v,high,'right')
        a,b=v[:top],res[:top]
        mult=int(w[:top]@(((high//a-b)//mod)-((low//a-b)//mod)))
        cnt=(n-r)//step-(m-1-r)//step+(n+r)//step-(m-1+r)//step
        nm+=mult;nt+=mult*cnt
    return 1,nm,nt
def read(fn):
    with open(fn) as fl:
        for l in fl:
            side,*ls=l.split()
            yield side,*map(int,ls)
expected=defaultdict(lambda:[0,0,0]);actual={}
for side,x,y,*q in read('windows.txt'):
    k=side,x,y
    expected[k]=[a+b for a,b in zip(expected[k],rows(*k,*q))]
for side in 'CA':
    tmp=[v for k,v in expected.items() if k[0]==side]
    print('Expected',side,len(tmp),*[sum(z) for z in zip(*tmp)],flush=True)
for side,x,y,*q in read('results.txt'):
    k=side,x,y
    assert k not in actual and q[-1]==0
    actual[k]=q
    assert q[:3]==expected[k],(k,q[:3],expected[k])
assert set(actual)==set(expected) and len(actual)==158
for side in 'CA':
    vals=[v for k,v in actual.items() if k[0]==side]
    print(side,len(vals),*[sum(z) for z in zip(*vals)])
print('All',len(actual),*[sum(z) for z in zip(*actual.values())])
