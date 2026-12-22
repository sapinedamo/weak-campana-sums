"""Certified partner intervals for the difference at seven, from the R15 endpoint."""
from pathlib import Path
from functools import cache
from math import gcd, isqrt
import sys, csv, gzip, hashlib, struct
if not __debug__:
    raise RuntimeError("Use Python with assertions enabled")
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]/'new15/seven'))
from projection import bitfloor,makecuts,extra,ternary,bisect_right
@cache
def lower(n):
    return (n**1024).bit_length()-1

def charge(p,e):
    if p==3:
        return [1400000,2521000,2378000,2701000,3383000,3294000,3588000,4000000][min(e,12)-5]
    v=156560 if e%p==0 else [63130,91090,107140,117510,124660,129850][min(e,10)-5]
    return e*v*lower(p)//1024

@cache
def coefficients(P):
    H=2**(P//315650+1)
    assert H<=262144
    composite=bytearray(H)
    for r in range(2,isqrt(H)+1):
        if not composite[r]:
            composite[r*r::r]=bytes([1])*len(composite[r*r::r])
    primes=[r for r in range(3,H,2) if not composite[r]]
    def visit(i,W,cost):
        yield W,cost,41140*lower(W)//1024
        for idx in range(i,len(primes)):
            p=primes[idx]
            if W*p**5>=1<<118 or cost+315650*lower(p)//1024>=P:
                break
            power=p**5
            e=5
            while W*power<1<<118:
                cost1=cost+charge(p,e)
                if cost1<P:
                    yield from visit(idx+1,W*power,cost1)
                if p!=3 and e>=10 and cost+129850*e*lower(p)//1024>=P:
                    break
                e+=1
                power*=p
    return sorted(visit(0,1,0),key=lambda item:item[1])

def source():
    filename=here/'final.csv.gz'
    if not filename.exists():
        filename=here.parents[1]/'new15/corner/final.csv.gz'
    data=gzip.decompress(filename.read_bytes())
    assert hashlib.sha256(data).hexdigest()=='3c1346e224d848d1f206f542fb47a28ba39c7eeba00636fa73204be93f6795cd'
    return [tuple(map(int,row)) for row in list(csv.reader(data.decode().splitlines()))[1:]]


import numpy as np
@cache
def boundary(n):
    v=(1<<n)-1
    for _ in range(7):v=isqrt(v)
    return v
def first(n,W):
    return isqrt(isqrt(boundary(n)//W))+1
@cache
def table():
    return makecuts(0)
def ranges(src):
    V,R,G,T=table()
    for C,w,d,s,q in src:
        b=C.bit_length()-1
        if not d or b<93 or C>=(148197044781522153427263780050647796 if not C%3 else 446765158185150055548452779926009013):continue
        i=bitfloor(C)//4;v=bitfloor(w)//4
        E,D=extra(w)
        if C%3==0 and w%3:E+=ternary(7)
        j=max(bisect_right(R,232274*i//128+E-21125780),bisect_right(T,54100*i//128+D),
              (54953*i-1560274*128)//1000000)
        if j>=len(V):continue
        budget=V[j]-36509*i//128
        assert budget<3500000
        for W,p,g in coefficients(3500000):
            if p>=budget:break
            if W>1 and (d==1 or i>=14112 or 100*(i+j)>=11715*128):break
            if W%4!=C%4 or gcd(W,C)>1:continue
            def survives(k,z):
                return (2*(i+k)<255*128 and (W==1 or 100*(i+k)<11715*128)
                    and V[k]>36509*i//128+p and G[k]>(177150*i+423590*v)//896+g
                    and (W!=1 or 363439*(i+k)//1280+189000*z<V[k]-21841+(36509*k+127)//128))
            if not survives(j,0):continue
            def upper(z):
                l=j-1;h=len(V)
                while l+1<h:
                    k=(l+h)//2
                    if survives(k,z):l=k
                    else:h=k
                return min(first(i+1+h,W),first(16320,W)) if l>=j else 0
            l=first(i+j,W)|1
            h=upper(0)
            if l<h:
                assert W*(h-1)**4 < 1<<128 and h+450*256<1<<32 and W*l**4>C
                yield b,C,w,W,l,h,upper(1) if W==1 else h

@cache
def classes(c,t,M):
    return [(x,x%3==0) for x in range(1,M,2)
            if all((x%p or (c*t%p and x%(p*p))) and
            ((t*x**4-c)%p or (t*x**4-c)%(p*p)==0)
            for p in ((3,5) if M==450 else (3,)))]
def packets():
    groups={}
    for b,C,w,W,l,h,h3 in ranges(source()):
        tag=200+b if W>1 else 100+b if w>1 else b
        groups.setdefault(tag,[]).append((C,W,l,h,h3))
    return groups
def pack(tag,group):
    M=18 if tag>=293 else 450
    buf=bytearray()
    for C,W,l,h,h3 in group:
        prefix=C.to_bytes(16,'little')+W.to_bytes(16,'little')
        for r,z in classes(C%M,W%M,M):
            x=l+(r-l)%M;top=h3 if z else h
            if x<top:buf+=prefix+struct.pack('<II',x,top)
    return M,np.frombuffer(buf,dtype='<u4').reshape(-1,10)
def schedule():
    return [*range(293,311),*range(193,215),*range(93,101),118,*range(101,118)]
if __name__=='__main__':
    groups=packets()
    assert sorted(groups)==sorted(schedule())
    for b in schedule():
        m,a=pack(b,groups[b])
        print(b,m,len(a),int(((a[:,9]-a[:,8]+m-1)//m).sum()),hashlib.sha256(a).hexdigest(),flush=True)
