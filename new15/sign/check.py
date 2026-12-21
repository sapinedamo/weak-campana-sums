"""Integer controls for the clipping table and the signed pair count.
No numerical approximation or external libraries. Run python3 -B check.py.
"""
from collections import Counter
from itertools import permutations,product
from math import factorial
import json

assert __debug__

def clip_pair(k,h,end,a,b,same,up,dn,counts):
    # 2k is the symmetric degree. Unequal offsets can be nonzero even
    # where the order vanishes. They need not be multiples of 2k.
    n=2*k
    means=(a*k+7*h+1,b*k+3*end+2)
    def target(q):
        return [[B+order*max(-q,min(q,i-k)) for i in range(n+1)]
                for B,order in zip(means,(a,b))]
    def dot():
        return sum(x*y for x,y in zip(V[0], V[1] if same else reversed(V[1])))
    V=target(h)
    initial=dot()
    costs=0
    # The increase and decrease schedules can have different orders.
    for phase,schedule in ((1,up),(-1,dn)):
        for label in schedule:
            if same and label: continue
            active=(same or label==0,same or label==1)
            if not any(on and s>0 for on,s in zip(active,(a,b))): continue
            for x in range(h+1,k+1):
                i=k+phase*x
                y=min(x,end)
                old,new=phase*h,phase*y
                outside=-h if phase==1 else end
                W=[B+s*(new if on else outside)
                   for B,s,on in zip(means,(a,b),active)]
                old_product=W[0]*W[1]
                for side,on in enumerate(active):
                    B,s=means[side],(a,b)[side]
                    if on:
                        V[side][i],W[side]=W[side],V[side][i]
                        assert W[side]==B+s*old
                    elif phase==1:
                        assert W[side]<=min(V[side])
                    else:
                        assert W[side]>=max(V[side])
                costs+=W[0]*W[1]-old_product
                counts['exchanges']+=1
    assert V==target(end)
    width=end-h
    observed=dot()-initial+costs
    assert observed==(0 if same else a*b*(width**3-width)//3)
    if end==k:
        J=n*(n+1)*(n+2)//6
        assert 2*(dot()-(n+1)*means[0]*means[1])==(1 if same else -1)*J*a*b
    counts['pairs']+=1

def kernel(d,twos,counts):
    G=list(permutations(range(d)))
    c=[i^1 if i<2*twos else i for i in range(d)]
    totals=Counter()
    # Evaluate an unordered edge once, then enter both directions
    # on the marked square. Include the independent conjugate factor
    # only implicitly. In the identity case each lift reverses it.
    for tau in G:
        j=tuple(tau.index(c[tau[i]]) for i in range(d))
        if twos:
            edges=[(g,h) for g in G if g < (h:=tuple(j[i] for i in g))]
            assert len(edges)==len(G)//2
        else:
            edges=[(g,g) for g in G]
        for g,h in edges:
            # Group all keys by equality of the pulled-back lines.
            # For each key there is exactly one column with the minus sign.
            for x,y in zip(g,h):
                totals[x,y]+=1
                totals[y,x]+=1
        counts['unordered_edges']+=len(edges)
    # Count with multiplicity of the two directed versions of a pair.
    for x,y in product(range(d),repeat=2):
        fixed=sum(tau.index(c[tau[x]])==y for tau in G)
        assert totals[x,y]==fixed*factorial(d)*(1 if twos else 2)
        counts['kernel_entries']+=1
    counts['actions']+=1

def main():
    counts=Counter()
    schedules=((0,1),(1,0))
    for k in range(1,11):
        for h in range(k+1):
            for end in range(h,k+1):
                for a,b in product(range(4),repeat=2):
                    for up,dn in product(schedules,repeat=2):
                        clip_pair(k,h,end,a,b,False,up,dn,counts)
                    if a*b>0:
                        clip_pair(k,h,end,a,b,True,schedules[0],schedules[0],counts)
    for d in range(2,6):
        for twos in range(d//2+1):
            kernel(d,twos,counts)
    print(json.dumps(counts,indent=2,sort_keys=True))

if __name__=='__main__': main()
