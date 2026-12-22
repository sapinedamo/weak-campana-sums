"""Independent enumeration using C = m^ell * R with exponents ell+1,...,2ell-1 in R."""
from bisect import bisect_right
from math import isqrt

def root(n,k):
    lo,hi=0,1<<((n.bit_length()+k-1)//k)
    while hi-lo>1:
        a=(lo+hi)//2
        if a**k<=n:lo=a
        else:hi=a
    return lo

def count(ell,b,d,D):
    L=(1<<b)-1
    n=root(L,ell+1)
    sieve=bytearray([1])*(n+1)
    for i in range(2,isqrt(n)+1):
        if sieve[i]:sieve[i*i::i]=bytes((n-i*i)//i+1)
    P=[(i,i**(ell+1)) for i in range(2,n+1) if sieve[i]]
    def residues(v,i):
        yield v
        for h in range(i,len(P)):
            p,pk=P[h]
            a=v*pk
            if a>L:break
            for j in range(ell+1,2*ell):
                if a>L:break
                yield from residues(a,h+1)
                a*=p
    T=[1+root(j**d-1,3) for j in range(1,D+1)]
    U=[a-j for j,a in enumerate(T,1)]
    assert T[-1]>L and sorted(U)==U
    nr=nc=nt=0
    for R in residues(1,0):
        nr+=1
        m=root(L//R,ell)
        nc+=m
        for z in range(1,m+1):
            C=z**ell*R
            nt+=min(L-C,bisect_right(U,C))+min(C-1,bisect_right(T,C))
    return nr,nc,nt
for e,b,d,D,target in [(6,109,50,94,(469415,7398974,2061,1022323056)),(5,91,40,114,(211521,4521865,6033,750910714))]:
    nr,nc,nt=count(e,b,d,D)
    low=count(e,34,d,D)[2]
    assert (nr,nc,low,nt-low)==target
    print('ell',e,'b',b,'R',nr,'C',nc,'low',low,'high',nt-low,'total',nt)
