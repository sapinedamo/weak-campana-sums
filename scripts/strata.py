"""Partition C by binary magnitude without floating-point conversion."""
from collections import Counter
import csv,gzip,hashlib
from pathlib import Path
from math import gcd
root=Path(__file__).resolve().parents[1]
def table(p):
    with gzip.open(root/p,'rt') as f:
        r=csv.reader(f)
        assert next(r)==['C','w','difference','sum','sum_with_S']
        a={}
        for row in r:
            c,w,*t=map(int,row)
            assert c not in a and w>=1 and c%w==0
            assert 0<=t[2]<=t[1]<=2 and 0<=t[0]<=2 and any(t)
            a[c]=(w,*t)
        return a
old=table('new14/corner/final.csv.gz')
mid=table('new15/seven/projected.csv.gz')
new=table('new15/corner/final.csv.gz')
assert len(new)==77318 and len(mid)==83539 and len(old)==103728
for U,V in [(old,mid),(mid,new)]:
    for c,v in V.items():
        assert U[c][0]==v[0] and all(s<=t for s,t in zip(v,U[c]))
by={}
for c,(w,d,s,r) in new.items():
    assert c>=1<<81 and c%2==1
    x=c//w
    l=0;h=1<<18
    while h-l>1:
        i=(h+l)//2
        if i**7<=x:l=i
        else:h=i
    assert l**7==x and gcd(l,7*w)==1
    j=c.bit_length()-1
    q=by.setdefault(j,Counter())
    q['all']+=1
    q['both']+=bool(d and s)
    q['tri']+=c%3==0
    for k,f in enumerate((d,s,r)):
        if f:q[k,f]+=1
print('floor_log2_C,distinct_C,both_signs,divisible_by_3,diff_type1,diff_type2,sum_type1,sum_type2,S_type1,S_type2')
for j,q in sorted(by.items()):
    print(j,q['all'],q['both'],q['tri'],*[q[k,f]for k in range(3) for f in (1,2)],sep=',')
assert sum(q['all']for q in by.values())==77318 and sum(q['both']for q in by.values())==34796
