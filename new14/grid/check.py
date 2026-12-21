"""Exact finite controls for the ray subdivision and first-return count.

Run from this directory with python3 check.py. Standard library only.
These checks test finite identities and order compatibility.
"""
from itertools import combinations
from fractions import Fraction as Rat
from math import gcd, lcm, ceil
from heapq import merge
from collections import Counter
import json


def meet(left, right):
    return tuple(map(min, left, right)), tuple(map(max, left, right))


def split(vertices, reverse):
    """Choose either label and its complement, and split by the real comparator."""
    u, v = vertices[0], vertices[-1]
    assert all(x <= y for x, y in zip(u, v))
    order = lambda x, y: y+x if reverse else x+y
    if len(vertices) == 2:
        return [(u, v, order(u, v))]
    middle = len(vertices)//2
    w = vertices[middle]
    lo, hi = meet(order(u, v), w+w)
    assert lo == order(u, w)
    assert hi == order(w, v)
    return split(vertices[:middle+1], reverse) + split(vertices[middle:], reverse)


def grid(S, Z, d, count):
    D = max(S)
    L = lcm(*S)
    cuts = sorted({j*(L//s)*Z for s in S for j in range(s+1)})
    cells = len(cuts)-1
    assert cells <= 1+sum(s-1 for s in S)
    def w(t):
        return tuple(t*s//L for s in S)
    q = Z//d
    gap = d*L
    retained = []
    nodes = []
    events = []
    for i, (a,b) in enumerate(zip(cuts, cuts[1:])):
        lower = tuple(Z*(a*s//(Z*L)) for s in S)
        upper = tuple(t+Z for t in lower)
        assert all(x <= y for x,y in zip(lower, w(a)))
        assert all(x <= y for x,y in zip(w(b), upper))
        ts = sorted({a,b} | {t for t in range(0,Z*L+1,gap) if a<=t<=b})
        path = [lower]+[w(t) for t in ts]+[upper]
        pieces = split(path,False)
        nodes.append(pieces)
        count['cells'] += 1
        for j, ((x,y,_), t,u) in enumerate(zip(pieces[1:-1],ts,ts[1:]),1):
            assert all(0<=v-r<=d*D for r,v in zip(x,y))
            if t%gap==0 and u%gap==0:
                assert u-t==gap
                retained.append(t//gap)
            else:
                count['short'] += 1
            events.append((i,j))
        if i+1 < cells:
            events.append((i+1,0))
            events.append((i,len(pieces)-1))
    assert nodes[0][0][0]==nodes[0][0][1]
    assert nodes[-1][-1][0]==nodes[-1][-1][1]
    events = [(0,0)] + events + [(cells-1,len(nodes[-1])-1)]
    # Each original list is used in increasing order. Each reversed packet
    # contributes the earlier of its two pieces at the head of the next cell.
    for i,pieces in enumerate(nodes):
        assert [k for r,k in events if r==i] == list(range(len(pieces)))
        if i==0:
            continue
        head, tail = pieces[0], nodes[i-1][-1]
        assert head[1] == tail[0]
        assert all(v-u in (0,Z) for u,v in zip(head[0], tail[1]))
        backwards=split([head[0],head[1],tail[1]],True)
        for (u,v,a),(s,t,b) in zip([head,tail],backwards):
            assert (u,v)==(s,t)
            assert meet(a,b)==(u+u,v+v)
            # Same-frequency and within-automorphism gaps have one sign.
            assert all(x<=y for x,y in zip(a[:len(S)],b[:len(S)]))
            assert all(x>=y for x,y in zip(a[len(S):],b[len(S):]))
            count['paired_comparisons']+=1
    missed = sorted({t//gap for t in cuts[1:-1] if t%gap})
    assert retained == [k for k in range(q) if k not in missed]
    retained_lists = [[r+k*d for k in retained] for r in range(d)]
    merged=list(merge(*retained_lists))
    missing=[i for i in range(Z) if i%d+d*q==i or i//d in missed]
    assert len(missing)<=d*cells
    assert list(merge(merged,missing))==list(range(Z))
    count['profiles_Z_d']+=1
    count['coordinates']+=Z
    if Z in (7,15,31,63,127) and S in [(1,2),(1,2,3,4,5,6),(2,5,7),(3,6,9)]:
        lists = [[i*Z+j for i in A for j in B] for A in retained_lists for B in retained_lists]
        fresh = [i*Z+j for i in range(Z) for j in range(Z) if i in missing or j in missing]
        assert list(merge(*lists,fresh))==list(range(Z*Z))
        assert len(fresh) <= 2*Z*d*cells
        count['product_orders']+=1
        count['ordered_pairs']+=Z*Z


def returns(count):
    for m in range(5,256,2):
        Q = (m-1)//2
        for sign in (1,-1):
            by_k=Counter()
            weight=Rat(0)
            for j in range(2,Q+1):
                if gcd(j,m)!=1:
                    continue
                h = (sign*pow(j,-1,m))%m
                k = (j*h-sign)//m
                assert 1<=k<=Q and j*h==k*m+sign
                by_k[k]+=1
                count['return_pairs']+=1
                weight+=Rat(1,j*h)
            rhs=Rat(0)
            for k in range(1,Q+1):
                r=k*m+sign
                # Enumerate divisors independently with the two size cutoffs.
                divisors=[j for j in range(2,Q+1) if r%j==0 and r//j<m]
                assert len(divisors)==by_k[k]
                rhs+=Rat(len(divisors),r)
            assert rhs==weight
        count['odd_moduli']+=1


def main():
    if not __debug__:
        raise ValueError('Enable assertions')
    count=Counter()
    for k in range(1,7):
        for S in combinations(range(1,7),k):
            for Z in range(4,32):
                for d in range(1,Z//max(4,max(S))+1):
                    grid(S,Z,d,count)
    for S in [(1,2),(1,2,3,4,5,6),(2,5,7),(3,6,9)]:
        for Z in (7,15,31,63,127):
            if Z<32 and max(S)<=6:
                continue
            for d in range(1,Z//max(4,max(S))+1):
                grid(S,Z,d,count)
    returns(count)
    print(json.dumps(dict(count), sort_keys=True, indent=2))


if __name__=='__main__':
    main()
