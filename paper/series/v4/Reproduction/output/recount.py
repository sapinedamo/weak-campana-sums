"""Check the two signed progressions and independent counts using Moebius inversion."""
import math,numpy as np
from collections import defaultdict
from itertools import groupby
from pathlib import Path
import sys
assert __debug__
D=32768
mu=np.ones(D+1,dtype=np.int64)
mu[0]=0
for p in range(2,D+1):
    if all(p%d for d in range(2,math.isqrt(p)+1)):
        mu[p::p]*=-1
        mu[p*p::p*p]=0
def factors(n):
    p=3
    while n>1:
        assert p**6<=n
        if n%p==0:
            if p not in (3,5):yield p
            while n%p==0:n//=p
        p+=2
def setup(f,X,Y):
    divs=[(1,1)];mu1=mu[:f+1].copy()
    for p in factors(X*Y):
        divs.extend([(d*p,-s) for d,s in divs])
        mu1[p::p]=0
    for p in [2,3,5]:mu1[p::p]=0
    idx=mu1.nonzero()[0]
    for d,sgn in divs:
        assert d<1<<32
        yield idx**2*d,mu1[idx]*sgn
def expected(s,X,Y,special,jobs):
    ea=s=='A'
    scale=2 if ea else 1
    # m indexes z with u=scale*z. The denominator includes 3 even if 3|Y.
    m=(10 if ea else 40)*(27 if special else 3)
    a=8 if ea else 4
    b=5*a
    step=b*(27 if special else 3 if Y%3 else 1)
    rem={}
    for t in range(1,m,2):
        if math.gcd(t,15)!=1:continue
        u=scale*t
        if not ea and u%8!=X%8:continue
        if Y%3==0 and X*u%3!=1:continue
        # Chinese remaindering, using the inverse 11 to 5 modulo 18.
        r2=Y%8 if ea else 2
        r5=(-X*u*pow(Y,-1,5))%5
        r=r2+a*((r5-r2)*pow(a,-1,5)%5)
        A=X*pow(u,5,27)%27
        if special:
            r3=pow((9-A)*pow(Y,-1,27),11,27)
            r+=b*((r3-r)*pow(b,-1,27)%27)
        elif Y%3:
            r3=(1-A)*Y%3
            r+=b*((r3-r)*pow(b,-1,3)%3)
        assert 0<=r<step and (r%a)==r2
        assert (X*u**5+Y*r**5)%25==0
        assert (A+Y*r**5)%(27 if special else 3)==(9 if special else 1)
        rem[t]=r
    assert len(rem)==(72 if special else 8 if Y%3 else 4)
    inv=np.array([pow(t,-1,m) if math.gcd(t,m)==1 else 0 for t in range(m)])
    windows=[]
    for i,l,h,u0,u1 in jobs:
        assert 0<l<h<2**30 and 0<u0<=u1<2**28
        assert (X*(l-1)**5)**8<1<<(1152+i)<=(X*l**5)**8
        assert (X*(h-1)**5)**8<1<<(1153+i)<=(X*h**5)**8
        windows.append(((l-1)//scale,(h-1)//scale,u0,u1))
    rows=tests=0
    f=math.isqrt(max(w[1] for w in windows))
    for v,weight in setup(f,X,Y):
        z=inv[v%m]
        for t,r in rem.items():
            res=z*t%m
            for lo,hi,left,right in windows:
                k=np.searchsorted(v,hi,'right')
                if k==0:continue
                a,c=v[:k],res[:k]
                q=int(weight[:k]@(((hi//a-c)//m)-((lo//a-c)//m)))
                w=(right-r)//step-(left-1-r)//step+(right+r)//step-(left-1+r)//step
                rows+=q
                tests+=q*w
    return len(jobs),rows,tests
def read(path):
    with open(path) as f:
        for line in f:
            s,*arr=line.split()
            yield s,*map(int,arr)
def counts():
    for special in [0,1]:
        for k,lines in groupby(read('windows.txt'),key=lambda r:r[:3]):
            s,X,Y=k
            if special and Y%3==0: continue
            jobs=[r[3:] for r in lines]
            print(special,s,X,Y,*expected(*k,special,jobs),flush=True)
def check():
    with open('independent.txt') as f:a=[l.split() for l in f]
    with open('results.txt') as f:b=[l.split() for l in f]
    assert len(a)==len(b) and len(a)==len(set(tuple(r[:4]) for r in a))
    acc=defaultdict(list)
    for i,j in zip(a,b):
        assert i==j[:7] and j[-1]=='0',(i,j)
        acc[i[0],i[1]].append(list(map(int,j[4:])))
    for k in sorted(acc):
        print(*k,len(acc[k]),*map(sum,zip(*acc[k])))
    print('total',len(b),*map(sum,zip(*(list(map(int,j[4:])) for j in b))))
if __name__=='__main__':
    if len(sys.argv)>1:counts()
    else:check()
