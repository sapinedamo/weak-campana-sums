from math import isqrt,gcd
from bisect import bisect_right
from pathlib import Path
import numpy as np
import hashlib
def roots(i):
    a=isqrt(isqrt(isqrt(1<<i)))
    return a+int(a**8<1<<i)
H=[roots(i)for i in range(785)]
cuts=[tuple(map(int,l.split())) for l in Path(__file__).with_name("cuts.txt").read_text().splitlines()]
assert all(i==r[0]for i,r in enumerate(cuts)) and len(cuts)==233
from functools import lru_cache
@lru_cache(maxsize=None)
def lg(p):return (p**1024).bit_length()-1
def domain(primes):
    assert 18000**6 > 1<<84
    G=[]
    def cg(x,i,v):
        if (1<<69)<=x<(1<<93):
            h=bisect_right(H,x)-1
            assert H[h]<=x<H[h+1]
            G.append((x,h,v//1024+182473*h//8))
        for j in range(i,len(primes)):
            p=primes[j];t=x*p**6
            if t>=1<<93:break
            e=6
            while t<1<<93:
                if p==3:r=680000
                else:r=e*(0 if e==6 else 44000 if e==7 else 71000)
                cg(t,j+1,v+r*lg(p));t*=p;e+=1
    cg(512,1,0)
    assert len(set(x for x,_,_ in G))==len(G)
    lim=0;bands=[]
    for h in range(664,784):
        L=[]
        for x,c,e in G:
            if c>h or (h<688 and c<624):continue
            _,v,m=cuts[h-c]
            if e<m and v>36509*h//8:
                L.append((v-36509*h//8,x))
                lim=max(lim,v-36509*h//8)
        bands.append(sorted(L,reverse=True))
    assert lim<2800000 and 315000*lg(18000)>lim*1024
    Q=[]
    def ag(q,d,i,r):
        Q.append((q,d,r//1024))
        for j in range(i,len(primes)):
            p=primes[j];f=lg(p)
            if r+315000*f>=1024*lim:break
            for e in range(5,30):
                s=r+e*f*(63000 if e==5 else 91000)
                if s>=1024*lim:break
                ag(q*p**(e-4),d*p,j+1,s)
            else:raise AssertionError()
    for q,r in [(1,0),(3,545000),(9,1436000),(27,1436000)]:
        ag(q,1 if q==1 else 3,2,r*1024)
    assert len(set(q for q,_,_ in Q))==len(Q)
    print('G Q lim',len(G),len(Q),lim,flush=True)
    for h,L in enumerate(bands,664):
        if not L:continue
        cc=[x for _,x in L]
        aa=[]
        for q,d,r in Q:
            if r>=L[0][0]:continue
            l=isqrt(isqrt((H[h]-1)//(q)))+1
            u=isqrt(isqrt((H[h+1]-1)//(q)))
            l+=(d-l)%(2*d)
            if u<l:continue
            assert 0<q*u*u<1<<64 and u<1<<32 and q<1<<32
            n=next((j for j,(b,x) in enumerate(L)if b<=r),len(L))
            x=np.arange(l,u+1,2*d,dtype=np.uint32)
            aa.append(np.column_stack((x,np.full(len(x),q,dtype=np.uint32),np.full(len(x),n,dtype=np.uint32))))
        if not aa:continue
        yield h,np.vstack(aa),cc
def primes():
    return [x for x in range(2,18001)if all(x%m for m in range(2,isqrt(x)+1))]
def digest(h,A,C):
    z=A.astype('<u4').tobytes()+b''.join(x.to_bytes(16,'little') for x in C)
    return (h,len(A),len(C),int(A[:,2].sum()),hashlib.sha256(z).hexdigest())
if __name__=='__main__':
    t=0
    for h,A,C in domain(primes()):
        rec=digest(h,A,C)
        print(*rec);t+=rec[3]
    print('pairs',t)
