"""Independent domain and ordered-position counts. Does not test powerfulness."""
from math import isqrt
from collections import defaultdict
from bisect import bisect_left,bisect_right
from pathlib import Path
assert __debug__
N=773
upper=isqrt(isqrt(isqrt(2**N-1)))
floor=7
Pmax=40000
P=defaultdict(int)
A=[]
LG={}
for line in Path('lower.txt').read_text().splitlines():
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
        s=sum(({6:2560,7:2326,8:2606}.get(e,3614)) if p==3 else 0 if e==6 else
              (180 if e%p==0 else 46 if e==7 else 78 if e==8 else 99 if e==9 else
               114 if e==10 else 125 if e==11 else 134)*LG[p]*e//128 for p,e in vals.items())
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
assert cnt==133869
from math import prod
# The multiplier and the chosen condition at three determine a mandatory
# squarefree divisor d of x. Count x=d*r with squarefree r prime to 6d.
groups=defaultdict(list)
for k,(m,ep,i,q,t,l,a,b) in enumerate(A):
    assert m==0 and ep==1 and (t or q%3)
    d=prod(p for p in pp if (p==3 and t) or q%p==0)
    groups[d].append(k)
outputs=[None]*len(A)
for d,indices in groups.items():
    size=2+max(A[k][-1] for k in indices)//d
    sq=bytearray(size)
    for g in (2,3,*[p for p in pp if d%p==0],*[p*p for p in pp if p*p<size]):
        sq[::g]=bytes([1])*(1+(size-1)//g)
    step=512
    counts=[0]
    for u in range(0,size,step):counts.append(counts[-1]+sq.count(0,u,u+step))
    def upto(x):
        v=x//d+1
        j=v//step
        return counts[j]+sq.count(0,j*step,v)
    for ix in indices:
        m,ep,i,q,t,l,a,b=A[ix]
        assert ((a-1)**4*q)**8<2**i<=(a**4*q)**8
        assert (b**4*q)**8<2**(i+1)<=((b+1)**4*q)**8
        base=upto(a-1)
        n=upto(b)-base
        nc=tot=0
        for j in range(56,min(N,i+1)):
            k=P[ep,i,j] if i-j<120 else 10**9
            if k==0:continue
            if l and ((1<<(j+1))<<224)<=l**8<<i:continue
            for z,r in C[j]:
                if r>=k:continue
                if l:
                    hi=((z<<28)-1)//l
                    if hi**8<2**i:continue
                    upper_x=isqrt(isqrt(hi//q))
                else:upper_x=b
                nc+=1
                assert z<a**4*q
                tot+=upto(max(a-1,min(upper_x,b)))-base
        outputs[ix]=m,ep,i,q,t,n,nc,tot
for row in outputs:print(*row)
