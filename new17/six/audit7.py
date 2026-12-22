"""Independent domain and ordered-position counts. Does not test powerfulness."""
from math import isqrt
from collections import defaultdict
from bisect import bisect_left,bisect_right
from pathlib import Path
assert __debug__
tagfile='7'
N=793
upper=isqrt(isqrt(isqrt(2**N-1)))
floor=94
Pmax=44000
P=defaultdict(int)
A=[]
LG={}
for line in Path('ranges'+tagfile+'.txt').read_text().splitlines():
    tag,*numbers=line.split()
    n=list(map(int,numbers))
    if tag=='A':A.append(n)
    if tag=='P':
        ep,i,j,k=n
        P[ep,i,j]=k
    if tag=='L':LG[n[0]]=n[1]
pp=[p for p in range(3,Pmax,2)if all(p%d for d in range(3,isqrt(p)+1,2))]
assert pp==list(LG)
assert all((1<<LG[p])<=p**128<(1<<(LG[p]+1))for p in pp)
factor=[0]*Pmax
for p in pp:
    for k in range(p,Pmax,p):factor[k]=p
def icbrt(n):
    x=0
    for j in reversed(range((n.bit_length()+2)//3)):
        if (x+2**j)**3<=n:x+=2**j
    return x
def sixth(n):return isqrt(icbrt(n))
C=defaultdict(list)
def build(d,k,orders):
    m=sixth((2**floor-1)//d)+1
    n=sixth((upper)//d)
    assert n<Pmax
    for y in range(m|1,n+1,2):
        t=y
        vals=orders.copy()
        if not factor[y] and y>1:continue
        while t>1:
            p=factor[t];vals[p]=vals.get(p,0)+6;t//=p
        s=sum(1077 if p==3 else 0 if e==6 else (46 if e==7 else 78 if e==8 else 99 if e==9 else 114 if e<12 else 134)*LG[p]*e//128 for p,e in vals.items())
        z=y**6*d
        j=(z**8).bit_length()-1
        assert 8*floor<=j<N
        C[j].append((z,s))
    for h in range(k,len(pp)):
        p=pp[h]
        if d*p**7>upper:break
        for e in range(7,12):
            if d*p**e>upper:break
            build(d*p**e,h+1,{**orders,p:e})
build(128,0,{})
cnt=0
for j in C:
    C[j].sort()
    assert all(a[0]!=b[0]for a,b in zip(C[j],C[j][1:]))
    cnt+=len(C[j])
print('independent C',cnt,flush=True)
assert cnt==85451
# A fourth-power interval is counted by cumulative squarefree counts.
size=max(row[-1] for row in A)+1
sq=bytearray(size)
for d in (2,3,*[p*p for p in pp if p*p<size]):
    sq[::d]=bytes([1])*(1+(size-1)//d)
step=1024
counts=[0]
for u in range(0,size,step):
    counts.append(counts[-1]+sq.count(0,u,u+step))
def below(x):
    j=x//step
    return counts[j]+sq.count(0,j*step,x)
for m,ep,i,q,t,l,a,b in A:
    assert m==t==0 and q==ep==1 and (a-1)**32<2**i<=a**32
    assert b**32<2**(i+1)<=(b+1)**32
    n=below(b+1)-below(a)
    nc=tot=0
    for j in sorted(C):
        k=P[ep,i,j]
        if k==0:continue
        for z,r in C[j]:
            if r>=k:continue
            hi=(z*1048576-1)//l
            if hi**8<2**i:continue
            nc+=1
            assert z<a**4
            tot+=below(max(a,min(isqrt(isqrt(hi))+1,b+1)))-below(a)
    print(m,ep,i,q,t,n,nc,tot)
