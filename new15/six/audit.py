"""Independent domain and ordered-position counts. Does not test powerfulness."""
from math import isqrt
from collections import defaultdict
from bisect import bisect_left,bisect_right
from pathlib import Path
assert __debug__
P=defaultdict(int)
A=[]
LG={}
for line in Path('ranges.txt').read_text().splitlines():
    tag,*numbers=line.split()
    n=list(map(int,numbers))
    if tag=='A':A.append(n)
    if tag=='P':
        ep,i,j,k=n
        P[ep,i,j]=k
    if tag=='L':LG[n[0]]=n[1]
pp=[p for p in range(3,50000,2)if all(p%d for d in range(3,isqrt(p)+1,2))]
assert pp==list(LG)
assert all((1<<LG[p])<=p**128<(1<<(LG[p]+1))for p in pp)
factor=[0]*60000
for p in pp:
    for k in range(p,60000,p):factor[k]=p
def icbrt(n):
    x=0
    for j in reversed(range((n.bit_length()+2)//3)):
        if (x+2**j)**3<=n:x+=2**j
    return x
def sixth(n):return isqrt(icbrt(n))
C=defaultdict(list)
def build(d,k,orders):
    m=sixth((2**80-1)//d)+1
    n=sixth((2**95-1)//d)
    assert n<60000
    for y in range(m|1,n+1,2):
        t=y
        vals=orders.copy()
        if not factor[y] and y>1:continue
        while t>1:
            p=factor[t];vals[p]=vals.get(p,0)+6;t//=p
        s=sum(1087 if p==3 else 0 if e==6 else (48 if e==7 else 79)*LG[p]*e//128 for p,e in vals.items())
        z=y**6*d
        j=(z**8).bit_length()-1
        assert 640<=j<760
        C[j].append((z,s))
    for h in range(k,len(pp)):
        p=pp[h]
        if d*p**7>=2**95:break
        for e in range(7,12):
            if d*p**e>=2**95:break
            build(d*p**e,h+1,{**orders,p:e})
build(1,0,{})
cnt=0
for j in C:
    C[j].sort()
    assert all(a[0]!=b[0]for a,b in zip(C[j],C[j][1:]))
    cnt+=len(C[j])
print('independent C',cnt,flush=True)
assert cnt==218203
sq=bytearray(1<<22)
for p in pp:
    if p*p>=len(sq):break
    sq[p*p::p*p]=bytes([1])*((len(sq)-1)//(p*p))
for m,ep,i,q,t,l,a,b in A:
    assert ((a-1)**4*(q<<m))**8<2**i<=(a**4*(q<<m))**8
    assert (b**4*(q<<m))**8<2**(i+1)<=((b+1)**4*(q<<m))**8
    good=[]
    for j in range(max(i-30,640),i+1):
        k=P[ep,i,j]
        if k==0:continue
        skip=ep and j>=688 and j<728 and (1<<(i+1))<=(37<<85)**8
        for z,r in C[j]:
            if r<k and not(skip and r==0) and ((z*1000-1)//l)**8>=2**i:
                good.append(z)
    assert l>=130
    n=tot=0
    for x in range(((a+q-1)//q|1)*q,b+1,2*q):
        if sq[x]or t==1 and x%3 or t==0 and x%3==0:continue
        z=x**4*(q<<m)
        n+=1
        tot+=bisect_left(good,z)-bisect_right(good,l*z//1000)
    print(m,ep,i,q,t,n,len(good),tot)
