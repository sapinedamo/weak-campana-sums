"""Coherent costs for odd fourth-full inputs. Uses the verified projection and ceilings."""
from refine import *
from functools import cache
import sys
from math import gcd
assert __debug__
@cache
def low(p):return (p**1024).bit_length()-1
@cache
def extra(w):
    v=0;p=3
    while w>1:
        if w%p==0:
            e=0
            while w%p==0:w//=p;e+=1
            assert e>=8 or (p==7 and e==7)
            if p==3:r=(848000,1090000,1279000)[min(e-8,2)]
            else:r=e*(110800 if e==7 or e>=14 else 34680 if e==8 else 58580 if e==9 else 75580 if e<12 else 97590)
            v+=r*low(p)
        p+=2
        assert p<150005
    return v
@cache
def options(g,res):
    # A product with two or more higher primes
    t=[(1771800,205700*low(15)//1024)]
    # A single prime to an order above four
    for p in (3,5,7,11,13):
        if g%p==0:continue
        for e in (5,6):
            if p%4==3 and pow(p,e,4)!=res:continue
            if p%4==1 and res==3:continue
            P=(1400000 if e==5 else 2521000) if p==3 else (546540 if e==6 else 782800 if p==5 else 315650)*low(p)//1024
            t.append((P,41140*e*low(p)//1024))
    p=17 if res==1 else 19
    t.append((315650*low(p)//1024,205700*low(p)//1024))
    return list(set(t))
def main2():
    cuts=[makecuts(s) for s in (0,1)]
    with gzip.open('refined.csv.gz','rt') as f:
        raw=f.read()
    assert hashlib.sha256(raw.encode()).hexdigest()=='fea835f217ce325dcb5739fbfbc3db1faad923ce8e68a6da5b7c3ea60399c9d0'
    out=[]
    for r in csv.reader(raw.splitlines()[1:]):
        C,w,*old=map(int,r)
        c=lower(C);v=lower(w)
        E=(extra(w)+(387000*low(3) if C%3==0 and w%3 else 0))//1024
        status=[]
        for prev,(sign,M) in zip(old,[(0,21125780),(1,21125780),(1,15828410)]):
            if not prev:status.append(0);continue
            V,R,G=cuts[sign]
            j=max((85*128-c-1)//8,bisect_right(R,232274*c//128+E-M))
            if j>=480:status.append(0);continue
            a=V[j]-36509*c//128
            b=G[j]-(177150*c+423590*v)//(7*128)
            res=(-C if sign else C)%4
            if prev==2 and any(a>p and b>q for p,q in options(gcd(C,15015),res)):status.append(2)
            elif res==1 and min(a,b)>0:status.append(1)
            else:status.append(0)
        if any(status):out.append((C,w,*status))
    for k in [2,3,4]:
        a=[r for r in out if r[k]]
        print(k,len(a),sum(r[k]==1 for r in a),sum(r[k]==2 for r in a),len(set(r[1] for r in a)),min(r[0] for r in a),max(r[0] for r in a))
    print('union',len(out),len(set(r[1] for r in out)),sum(bool(r[2] and r[3]) for r in out))
    table='C,w,difference,sum,sum_with_S\n'+''.join(','.join(map(str,r))+'\n'for r in out)
    print('csv',hashlib.sha256(table.encode()).hexdigest())
    if '--emit' in sys.argv:Path('coherent.csv.gz').write_bytes(gzip.compress(table.encode(),mtime=0))
if __name__=='__main__':main2()
