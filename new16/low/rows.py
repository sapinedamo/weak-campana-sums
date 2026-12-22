"""Partition odd fourth-full partners for the complete lower range at seven."""
from pathlib import Path
from functools import cache
from math import gcd, isqrt
import sys, csv, gzip, hashlib, struct
if not __debug__:
    raise RuntimeError("Use Python with assertions enabled")
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent / 'upper'))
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
            if W*p**5>=1<<105 or cost+315650*lower(p)//1024>=P:
                break
            power=p**5
            e=5
            while W*power<1<<105:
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

def ranges(bit,sign,sources):
    assert 81<=bit<=84
    plus=int(sign>0)
    L=85*8
    maxP=rates(L-8*(bit+1),plus)[0]-36509*85
    terms=coefficients(maxP)
    for C,w,d,s,q in sources:
        if C.bit_length()!=bit+1:
            continue
        flag=s if plus else d
        if not flag:
            continue
        v=(C**8).bit_length()
        rhs=(423590*(lower(C)-lower(w)+1)+7167)//7168
        def pass_at(i,p,g):
            y,z=rates(i-v,plus)
            return 36509*i//8+p<y and 85820*i//8+g<z+rhs
        # The uniform failure at 105 also bounds W in the recursion.
        assert not pass_at(840,0,0)
        budget=rates(L-v,plus)[0]-36509*85
        for W,p,g in terms:
            if p>=budget or (flag==1 and W>1):
                break
            if (W+sign*C)%4 or gcd(W,C)>1 or not pass_at(L,p,g):
                continue
            a,b=L,840
            while a+1<b:
                i=(a+b)//2
                if pass_at(i,p,g):a=i
                else:b=i
            lo,hi=first(L,W)|1,first(b,W)
            if hi<=lo:
                continue
            assert W*(hi-1)**4+C<1<<106 and W*lo**4>C
            yield C,W,lo,hi

def encode(row):
    C,W,l,h=row
    return C.to_bytes(16,'little')+W.to_bytes(16,'little')+struct.pack('<II',l,h)

def summary(bit,sign,sources):
    counts=[0]*5
    dig=hashlib.sha256()
    for row in ranges(bit,sign,sources):
        C,W,l,h=row
        counts[0]+=1
        counts[1]+=(h-l+1)//2
        counts[2]=max(counts[2],W.bit_length())
        counts[3]=max(counts[3],h)
        counts[4]=max(counts[4],(W*(h-1)**4+C).bit_length())
        dig.update(encode(row))
    print('box',bit,sign,*counts,dig.hexdigest(),flush=True)

if __name__=='__main__':
    inputs=source()
    for bit in range(81,int(sys.argv[1]) if len(sys.argv)>1 else 85):
        for sign in (-1,1):
            summary(bit,sign,inputs)

