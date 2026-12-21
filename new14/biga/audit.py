"""Check the odd six-full domain and the actual number of signed inputs by a distinct enumeration."""
from math import isqrt
from bisect import bisect_left,bisect_right
from pathlib import Path
import full,extra,domain,numpy as np
assert __debug__
def primes(n):
    s=bytearray([1])*(n+1)
    for p in range(2,isqrt(n)+1):
        if s[p]:s[p*p:n+1:p]=bytes(1+(n-p*p)//p)
    return [p for p in range(2,n+1) if s[p]]
P=primes(47000)
assert P==full.primes() and [p for p in P if p<=18000]==domain.primes()
cap=1<<93
C=[]
def bgen(b,k):
    y=1
    while (d:=b*y**6)<cap:
        if d>1<<80:C.append(d)
        y+=2
    for j in range(k,len(P)):
        p=P[j]
        if b*p**7>=cap:break
        for e in range(7,12):
            if b*p**e>=cap:break
            bgen(b*p**e,j+1)
bgen(1,1)
C.sort()
assert len(set(C))==len(C)==162427
big={p**6 for p in P if p>18000}
Y=[p**6 for p in range(1,47000,2) if p%3 and p**6<cap]
print('all C, large-prime C, pure C',len(C),len(set(C)&big),len(Y))
T={12:[0]*4,13:[0]*4}
rows=Path('extra.txt').read_text().splitlines()
for idx,A,D in full.domain(P):
    m,i,k,t=map(int,rows[idx].split())
    vals=Y if i>=(699 if m==12 else 710) else C
    cut=domain.H[i]*t//100
    assert cut>=1<<80 and D==vals[bisect_right(vals,cut):bisect_left(vals,domain.H[i+1])]
    E=sorted(z for z in D if z in big and vals is C)
    count=len(A)*len(D)
    occupied=extra_n=0
    for xx in A[:,0].tolist():
        a=(k<<m)*xx**4
        occupied+=bisect_left(D,a)
        extra_n+=bisect_left(E,a)
    for j,val in enumerate([count,occupied,len(A)*len(E),extra_n]):T[m][j]+=val
print('m, positions, A>C, extra positions, extra A>C')
for k,v in T.items():print(k,*v)
print('total',*[sum(v[i]for v in T.values())for i in range(4)])
assert T[12][0]-T[12][2]==979051827
assert T[13][0]-T[13][2]==2014905396
