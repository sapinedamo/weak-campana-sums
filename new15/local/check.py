"""Exact small tests for local/section.tex. Python >=3.10, standard library only.
The finite rings exercise divisibilities in a model with parameter z.
The carry test enumerates all jump locations of the signed constituents and
of the truncated dyadic majorant. It does not test asymptotic statements.
"""
from fractions import Fraction as F
from math import gcd, floor, ceil
from collections import Counter
from itertools import product
import json

counts=Counter()

def mul(a,b,p,n):
    out=[0]*n
    for i,x in enumerate(a):
        if not x:continue
        for j,y in enumerate(b[:n-i]):
            out[i+j]=(out[i+j]+x*y)%p
    return out


def inverse_unit(a,p,n):
    u=[pow(a[0],-1,p)]
    for k in range(1,n):
        u.append(-u[0]*sum(a[i]*u[k-i] for i in range(1,k+1))%p)
    return u


def invert(T,p,n):
    a,b,c,d=T
    det=[(x-y)%p for x,y in zip(mul(a,d,p,n),mul(b,c,p,n))]
    inv=inverse_unit(det,p,n)
    assert mul(inv,det,p,n)==[1]+[0]*(n-1)
    return tuple(mul(poly,inv,p,n) for poly in (d,[-x for x in b],[-x for x in c],a))


def monomial(T,i,p,n):
    # Product of i first rows and n-i second rows, index k counts first entries.
    out=[[1]+[0]*(n-1)]
    for a,b in [T[:2]]*i+[T[2:]]*(n-i):
        nxt=[[0]*n for _ in range(len(out)+1)]
        for j,col in enumerate(out):
            for pos,item in ((j,b),(j+1,a)):
                v=mul(col,item,p,n)
                nxt[pos]=[(x+y)%p for x,y in zip(nxt[pos],v)]
        out=nxt
    return out


def check_ring(T,p,n):
    X,Y=T[0][0],T[3][0]
    assert (X*Y)%p and T[1][0]==0
    for i in range(n+1):
        row=monomial(T,i,p,n)
        assert row[i][0]==(X**i*Y**(n-i))%p
        for k,z in enumerate(row):
            assert not any(z[:max(i-k,0)])
            for t in range(n+1):
                assert not any(z[:max(0,min(i,t)-min(k,t))])
                counts['level_entry_checks']+=1
    counts['substitution_matrices']+=1


def local_tests():
    for p,n,t in product((2,3,5,7),range(1,11),range(3)):
        v=[[((j+1)*(i+t+2)+i*i+1)%p for i in range(n)] for j in range(4)]
        v[0][0]=1+t%(p-1)
        v[1][0]=0
        v[3][0]=1+(t+1)%(p-1)
        check_ring(tuple(v),p,n)
        check_ring(invert(v,p,n),p,n)
    for n in range(1,129):
        J=n*(n+1)*(n+2)//6
        for x,z in ((-3,1),(2,3),(1,0),(0,3)):
            pivot=sum(sum(i*x+(n-i)*(z-x) for i in range(t+1,n+1)) for t in range(n))
            assert 4*pivot==2*J*(2*x-z)+(n+1)*n*n*z
            counts['pivot_identities']+=1


def mu(d):
    h=-1
    for i in range(2,d+1):
        if d%i==0:
            if d%(i*i)==0:return 0
            return h*mu(d//i)
    return 1


def setup(p,h0,l,r,Y):
    """Represent each elementary function by a list (coefficient,U,V,shift)."""
    parts=[]
    slopes=[]
    for d in range(1,Y+1):
        c=mu(d)
        if d%p==0 or not c:continue
        U=1/(p*d*r)
        V=1/(p*d*l)-U
        parts.append((c,U,V,(-pow(d*h0,-1,p))%p))
        slopes.append((c,V))
    s=sum(c*x for c,x in slopes)
    if s:
        D=max(1,ceil(Y*l*abs(s)))
        slopes.extend([(-1 if s>0 else 1,abs(s)/D)]*D)
    assert sum(c*x for c,x in slopes)==0
    totals=[]
    for sign in (-1,1):
        vals=[x for c,x in slopes if c==sign]
        while len(vals)>1:
            U=vals.pop()
            V=vals.pop()
            vals.append(U+V)
            parts.append((-sign,U,V,0))
        totals.append(sum(vals))
    assert totals[0]==totals[1]
    return parts


def jumps(seq,p,h,X):
    """All jumps from zero to the excluded cutoff, grouped by time."""
    out=Counter()
    for c,U,V,shift in seq:
        th=F((h*shift)%p,p)
        for k,a,w in ((c,U+V,th),(-c,U,th),(-c,V,0)):
            for i in range(1,ceil(X*a+w)):
                t=(i-w)/a
                if t<X:out[t]+=k
    return out


def carry_test(p,h0,l,r,Y,K):
    parts=setup(p,h0,l,r,Y)
    T=Y*l
    X=T*(1<<K)
    times=[T*(1<<j) for j in range(K+1)]
    sup=[0]*K
    table={}
    for h in range(1,p):
        events=jumps(parts,p,h,X)
        for t in [0,l,r]+times[:-1]:
            events[t]+=0
        table[h]=events
        f=0
        for u in sorted(events):
            f+=events[u]
            if u<T:assert f==int(h==h0 and l<=u<r)
            else:
                j=int(u/T).bit_length()-1
                sup[j]=max(sup[j],abs(f))
    dyadic=[(s,1/(2*t),1/(2*t),0) for s,t in zip(sup,times)]
    G=jumps(dyadic,p,1,X)
    for h,events in table.items():
        f=g=0
        for u in sorted(set(events)|set(G)):
            f+=events[u]
            g+=G[u]
            if u<T:assert not g and f==int(h==h0 and l<=u<r)
            else:assert f-g<=0<=f+g
            counts['carry_subintervals']+=1
        counts['side_tests']+=1
    counts['unit_prescriptions']+=1


def main():
    if not __debug__:raise ValueError('Assertions must be enabled')
    local_tests()
    for p in (3,5,7):
        for h0 in range(1,p):
            for l,r in ((F(1),F(5,4)),(F(5,4),F(15,4)),(F(15,4),F(4))):
                for Y in (8,13):carry_test(p,h0,l,r,Y,4)
    print(json.dumps(dict(counts),indent=2,sort_keys=True))

if __name__=='__main__':main()
