"""The remaining reflected values of C, with fourth powers in residue progressions."""
import sys,hashlib,gzip,csv
import numpy as np
from pathlib import Path
from math import gcd,isqrt
from functools import cache
from bisect import bisect_right
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]/'new15/seven'))
from projection import makecuts,ternary
assert __debug__
M=225*2
@cache
def root(i):
    # Least x with x^512 >= 2^i.
    v=(1<<i)-1
    for _ in range(9):v=isqrt(v)
    return v+1
@cache
def allowed(t):
    return [(r,int(r%3==0)) for r in range(1,M,2)
            if gcd(gcd(t,r),15)==1 and r%9 and r%25 and
            all((r**4+t)%p or (r**4+t)%(p*p)==0 for p in (3,5))]
def source():
    f=here/'final.csv.gz'
    if not f.exists():f=here.parents[1]/'new15/corner/final.csv.gz'
    data=gzip.decompress(f.read_bytes())
    assert hashlib.sha256(data).hexdigest()=='3c1346e224d848d1f206f542fb47a28ba39c7eeba00636fa73204be93f6795cd'
    return [tuple(map(int,r)) for r in list(csv.reader(data.decode().splitlines()))[1:]]
@cache
def tables():return makecuts(1)
def packed(bit,sources):
    V,R,G,T=tables()
    rows=[]
    seen=0
    for C,w,d,s,q in sources:
        if not q or C.bit_length()!=bit+1:continue
        assert q==w==1 and C%4==3
        if C>=(44236249019732460736066597035363 if C%3==0 else 127925242094397648523780754629571):continue
        seen+=1
        i=(C**128).bit_length()-1
        j=max(bisect_right(R,232274*i//128+(0 if C%3 else ternary(7))-15828410),bisect_right(T,54100*i//128))
        l=root(i+j)
        upper=[]
        for z in [0,1]:
            def survives(k):
                a=i+k
                # Recover 6 log2 H from the old table and use forward profile II.
                return (2*a<237*128 and G[k]>(177150*i)//896 and V[k]>36509*i//128 and
                     360513*a//1280+189000*z<V[k]-58390+(36509*k+127)//128)
            lo=j-1;hi=30*128
            while lo+1<hi:
                k=(lo+hi)//2
                if survives(k):lo=k
                else:hi=k
            upper.append(min(root(i+1+hi),root(15168)))
        for r,z in allowed(C%M):
            x=l+(r-l)%M;h=upper[z]
            if x<h:
                assert x**4>C and (h-1)**4+C<1<<119 and h<1<<30
                rows.append((C&((1<<64)-1),C>>64,1,0,x,h))
    a=np.zeros((len(rows),10),dtype='<u4')
    a[:,:8].view('<u8')[:]=np.array([t[:4]for t in rows],dtype='<u8')
    a[:,8:]=np.array([t[4:]for t in rows],dtype='<u4')
    print('box',bit,1,len(rows),int(((a[:,9]-a[:,8]+M-1)//M).sum()),hashlib.sha256(a).hexdigest(),seen,flush=True)
    return a
if __name__=='__main__':
    inp=source()
    for b in range(100,107):
        packed(b,inp)
