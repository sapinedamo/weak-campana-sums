"""A directed projection for C>A in the difference at (2,4,6)."""
from math import gcd, isqrt
from functools import cache
from collections import Counter
from bisect import bisect_left
from pathlib import Path
import sys
if not __debug__:raise RuntimeError('keep assertions enabled')
# The 24 fractional bits in the logarithm are always rounded down.
B=24
D=1<<B
Q=D*10**8
@cache
def lb(x):
    k=x.bit_length()-1
    v=(x<<96)>>k
    for i in range(B):
        v=(v*v)>>96
        k*=2
        if v>=2<<96:
            v>>=1
            k+=1
    return k
@cache
def gain(i):
    # i/D is the cut used for t. Bound G(1+sqrt(t)) from above.
    l=2*D
    u=3*D
    while u-l>1:
        w=(u+l)//2
        a=(w**3-3*w*D**2)**2-4*D**6
        if a>0 and a*a>16*D**11*i:u=w
        else:l=w
    # (4.5366/g^2) lower as multiple of 2^-48
    k=6*10**8*(lb(45366*D**4//(10000*u*u))-2*B*D)
    return k
@cache
def height(P,E):
    # P,E in units 1/Q. Any choice of the split i in [1,D]
    # yields a valid upper bound, including the endpoint i=D.
    def pair(i):
        a=379510000*D-P-103650900*(lb(i)-B*D)
        b=2075321900*D-E-gain(i)
        return a,b
    low,high=1,D
    while high-low>1:
        i=(low+high)//2
        a,b=pair(i)
        if a*17982055>b*3650900:low=i
        else:high=i
    scores=[(1024*pair(D)[1]//(17982055*D)+1,D)]
    for i in [low,high]:
        a,b=pair(i)
        scores.append((1+max(1024*a//(3650900*D),1024*b//(17982055*D)),i))
    h,i=min(scores)
    a,b=pair(i)
    assert h*17982055*D>1024*b and (i==D or h*3650900*D>1024*a)
    return h
@cache
def upper(h):
    # Greatest integer below 2^(h/1024) by ten exact square roots.
    x=(1<<h)-1
    for _ in range(10): x=isqrt(x)
    return x

def six(x):
    z=1<<(x.bit_length()//6+1)
    a=0
    while z>a+1:
        j=(a+z)//2
        if j**6<=x:a=j
        else:z=j
    return a
def primes_bases():
    P=[]; L=289560
    b=bytearray(L);f=bytearray(L)
    for p in range(2,L):
        if b[p]:continue
        if p>2 and p**7<2**106:P.append(p)
        for i in range(p*p,L,p):b[i]=1
        k=p if p<5 else p*p
        for i in range(k,L,k):f[i]=1
    assert P[-1]**7<2**106 and L**7>2**106
    return P,[x for x in range(1,L) if not f[x]]
P,Y=primes_bases()
def cost(p,e):
    if p==3:return [247,226,259,373,350,384][min(e,11)-6]*Q//100
    rate=19052 if e%p==0 else [4864,8110,10435,12093][min(e,10)-7]
    return lb(p)*1000*rate*e
def products(k=0,d=1,E=0):
    yield d,E
    for j in range(k,len(P)):
        p=P[j];e=6 if p==3 else 7
        z=d*p**e
        if z>=1<<106:break
        while z<1<<106:
            F=E+cost(p,e)
            if F+gain(D)+86*17982055*D<2075321900*D:yield from products(j+1,z,F)
            z*=p;e+=1
def main():
    cnt=Counter(); cs=set();fs=[]; tops={}
    for d,E in products():
        square=isqrt(d)**2==d
        q=0 if d%4==1 else 886
        q1=1168 if d%4==1 else 886
        h=height((q1 if square else q)*Q//1000,E)
        if h<=86*1024:continue
        cap=upper(h) if h<106*1024 else (1<<106)-1
        if d==1:cap=289560**6-1
        if cap<d:continue
        h2=height(q1*Q//1000,E)
        limit=cap if h==h2 else upper(h2)
        top=six(cap//d); start=six(((1<<86)-1)//d)+1
        for y in Y[bisect_left(Y,start):bisect_left(Y,top+1)]:
            if gcd(d,y)>1 or (y==1 and (d%729 or d%2187==0)):continue
            C=d*y**6
            assert C not in cs and C>=1<<86
            cs.add(C)
            tag='pure' if d==1 else 'square' if square else 'non1' if d%4==1 else 'non3'
            cnt[tag]+=1
            tags=['all',tag,'div3' if C%3==0 else 'away']
            if d!=1:tags.append('extra')
            if C>limit:
                assert h2*17982055*D+1024*(E+gain((D+2)//3))>1024*2075321900*D
                assert not square and d%4==1
                fs.append(C)
                tags.append('force')
            elif d>1:tags.append('extraexc')
            for a in tags:tops[a]=max(tops.get(a,0),C)
    assert len(cs)==sum(cnt.values())
    print(cnt,len(cs),'forced',len(fs))
    print('largest per class and directed upper heights in units 1/1024')
    for tag,m in sorted(tops.items()):
        print(tag,m,(m**1024).bit_length())
    print('by floor(c) heights 86 to 108')
    print('total',*[sum(c.bit_length()==i+1 for c in cs) for i in range(86,109)])
    print('forced',*[sum(c.bit_length()==i+1 for c in fs) for i in range(86,109)])
    for low in (86,87,88,89,90):
        keep=cs.difference(fs)
        print('at least',low,'after forced',sum(c>=1<<low for c in keep),'square',sum(c>=1<<low and isqrt(c)**2==c for c in keep))
    if '--emit' in sys.argv:
        Path('forced.txt').write_text(''.join(str(c)+'\n' for c in sorted(fs)))
        Path('list.txt').write_text(''.join(str(c)+'\n' for c in sorted(cs)))
if __name__=='__main__':main()
