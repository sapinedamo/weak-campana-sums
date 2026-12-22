"""Partition odd fourth-full partners for the middle range at seven."""
from pathlib import Path
from functools import cache
from math import gcd, isqrt
import sys, csv, gzip, hashlib, struct
if not __debug__:
    raise RuntimeError("Use Python with assertions enabled")
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent / 'upper'))
sys.path.insert(0,str(here.parents[1]/'new15/seven'))
from projection import makecuts,extra,ternary,bisect_right
from core import F, cbrt, upperroot, lg, ceil

def ceiling_sqrt(z):
    return F(1+isqrt((z.numerator<<160)//z.denominator),1<<80)

@cache
def rates(i,plus):
    z=1<<(640-i)
    for _ in range(3):
        z=isqrt(z)
    t=F(z+1,1<<80)
    h=upperroot(cbrt(t) if i else F(1),1+plus*t)
    P=F('2.1261')+6*lg(h).hi
    root=ceiling_sqrt
    G=F('3.199')+2*lg(1+2*root(t)+root(4*root(plus*t*t+t)+4*root(t))).hi
    return ceil(10**6*P),ceil(10**6*G)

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
            if W*p**5>=1<<116 or cost+315650*lower(p)//1024>=P:
                break
            power=p**5
            e=5
            while W*power<1<<116:
                cost1=cost+charge(p,e)
                if cost1<P:
                    yield from visit(idx+1,W*power,cost1)
                if p!=3 and e>=10 and cost+129850*e*lower(p)//1024>=P:
                    break
                e+=1
                power*=p
    return sorted(visit(0,1,0),key=lambda item:item[1])

@cache
def first(i,W):
    # x^4 >= 2^(i/8) / W, or W^8 x^32 >= 2^i.
    z=((1<<i)-1)//(W**8)
    for _ in range(5):
        z=isqrt(z)
    return z+1

def source():
    filename=here/'final.csv.gz'
    if not filename.exists():
        filename=here.parents[1]/'new15/corner/final.csv.gz'
    data=gzip.decompress(filename.read_bytes())
    assert hashlib.sha256(data).hexdigest()=='3c1346e224d848d1f206f542fb47a28ba39c7eeba00636fa73204be93f6795cd'
    return [tuple(map(int,row)) for row in list(csv.reader(data.decode().splitlines()))[1:]]


import numpy as np
@cache
def table(plus):
    _,R,_,T=makecuts(plus)
    return R,T
def reverse(C,w,v,plus):
    E,D=extra(w)
    if C%3==0 and w%3:E+=ternary(7)
    R,T=table(plus)
    j=max(bisect_right(R,232274*v//8+E-21125780),bisect_right(T,54100*v//8+D))
    return j//16
@cache
def allterms(plus):
    return coefficients(rates(0,plus)[0]-36509*85)
def template(v,m,j,res,flag,plus):
    # v <= 8c < v+1, m <= log2 w, j <= 8u. The parameter m is a multiple of 8.
    L=v+j
    rhs=(423590*(v+1-8*m)+55)//56
    def passes(i,p,g):
        y,z=rates(max(0,i-v-1),plus)
        return 36509*i//8+p<y and 85820*i//8+g<z+rhs
    assert not passes(928,0,0)
    if L>=928:return
    budget=rates(max(0,j-1),plus)[0]-36509*L//8
    for W,p,g in allterms(plus):
        if p>=budget or (flag==1 and W>1):break
        if W%4!=res or not passes(L,p,g):continue
        a,b=L,928
        while a+1<b:
            i=(a+b)//2
            if passes(i,p,g):a=i
            else:b=i
        l,h=first(L,W)|1,first(b,W)
        if l<h:
            assert W*(h-1)**4+(1<<97)<1<<117 and h<1<<30
            yield W&((1<<64)-1),W>>64,l,h

def packed(bit,sign,sources):
    assert 85<=bit<=96
    plus=int(sign>0)
    groups={}
    for C,w,d,s,q in sources:
        flag=s if plus else d
        if C.bit_length()!=bit+1 or not flag:continue
        v=(C**8).bit_length()-1
        m=(w.bit_length()-1)//8*8
        j=reverse(C,w,v,plus)
        groups.setdefault((v,m,j,(-sign*C)%4,flag,plus),[]).append(C)
    blocks=[]
    for args,values in sorted(groups.items()):
        data=list(template(*args))
        if not data:continue
        sub=np.zeros((len(values),len(data),10),dtype='<u4')
        sub[:,:,4:8].view('<u8')[:]=np.array([t[:2] for t in data],dtype='<u8')
        sub[:,:,8:]=np.array([t[2:] for t in data],dtype='<u4')
        for i,C in enumerate(values):
            sub[i,:,:4]=np.frombuffer(C.to_bytes(16,'little'),dtype='<u4')
        blocks.append(sub.reshape(-1,10))
    rows=np.concatenate(blocks)
    total=int(((rows[:,9]-rows[:,8]+1)//2).sum())
    print('box',bit,sign,len(rows),total,hashlib.sha256(rows).hexdigest(),flush=True)
    first.cache_clear()
    return rows
if __name__=='__main__':
    sources=source()
    for b in range(85,int(sys.argv[1]) if len(sys.argv)>1 else 92):
        for sign in (-1,1):
            packed(b,sign,sources)

