"""Exact rank tests for common cuts and counts of reflected automorphisms.
Run python3 -B check.py. No input data or external libraries.
"""
from fractions import Fraction as F
from itertools import permutations
from math import factorial

assert __debug__

def split(x,y): return x,y-x

def reflect(v):
    s=F(2,3)*sum(v)
    return [t-s for t in v]

def matrix_image(x,other):
    # Each ordered pair comes from a common subspace/quotient map.
    sources=[split(x[2*j],x[2*j+1]) for j in range(7)]
    ans=[]
    for j in range(2):
        a,b,c,w_up,w_down,side_up,side_down=[p[j] for p in sources]
        v=[a,b,c]
        if other: v=reflect(v)
        # Increase V_0 by quotient, then decrease V_2 by graph.
        v[0]+=w_up
        w_down-=v[2]
        if other: v=reflect(v)
        ans.extend(split(w_up,side_up))
        ans.extend(v)
        ans.extend(split(w_down,side_down))
    return ans

def active_coordinates(mask,other):
    sources=[sorted(((mask>>(2*j))&1,(mask>>(2*j+1))&1)) for j in range(7)]
    out=[]
    for j in range(2):
        a,b,c,u,d,e,f=[p[j] for p in sources]
        if other and (u>min(a,b,c) or d<max(a,b,c)):
            return None
        u,a=min(a,u),max(a,u)
        c,d=min(c,d),max(c,d)
        out.extend(sorted((u,e)))
        out.extend((a,b,c))
        out.extend(sorted((d,f)))
    return [i for i,v in enumerate(out) if v]

def test(other):
    rows=[matrix_image([int(i==j) for i in range(14)],other)
          for j in range(14)]
    count=0
    for mask in range(1<<14):
        active=active_coordinates(mask,other)
        if active is None: continue
        piv={}
        absdet=1
        for i in range(14):
            if not ((mask>>i)&1): continue
            v=rows[i].copy()
            for c in reversed(range(14)):
                if not v[c]: continue
                if c not in piv:
                    absdet*=abs(v[c])
                    piv[c]=v
                    break
                w=piv[c]
                z=F(v[c],w[c])
                for k in range(c+1): v[k]-=z*w[k]
            else: raise AssertionError("row dependence")
        assert sorted(piv)==active and absdet==1,(other,mask,active,piv)
        count+=1
    return count

def test_orbits():
    count=0
    for d in range(2,7):
        G=list(permutations(range(d)))
        for k in range(d//2+1):
            c=[i^1 if i<2*k else i for i in range(d)]
            hits=0
            for tau in G:
                conj=[tau.index(c[tau[i]]) for i in range(d)]
                for g in G:
                    cg=tuple(conj[i] for i in g)
                    hits+=int(g.index(0)==cg.index(0))
            assert d*hits==(d-2*k)*factorial(d)**2
            count+=1
    return count

if __name__=="__main__":
    print("class masks",test(False))
    print("exterior masks",test(True))
    print("permutation actions",test_orbits())
