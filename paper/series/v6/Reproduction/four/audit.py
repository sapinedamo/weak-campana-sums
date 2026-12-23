"""Independent counts by Möbius inversion, and ordered-list comparisons with the device transcript."""
from collections import Counter
from functools import lru_cache
from pathlib import Path
from math import gcd,isqrt,prod
from hashlib import sha256
import sys
assert __debug__
here=Path(__file__).resolve().parent
cap=32768
mu=[1]*(cap+1)
sieve=[True]*(cap+1)
squares=[]
for p in range(2,cap+1):
    if not sieve[p]:continue
    if p>=5:squares.append(p*p)
    for d in range(p,cap+1,p):
        sieve[d]=False
        mu[d]=-mu[d]
    for d in range(p*p,cap+1,p*p):mu[d]=0
@lru_cache(None)
def classes(k,tag,p,e):
    f,g=(32,1) if k==1 else (1,128)
    g*=p**e
    nine=(tag==3 and f%3==g%3)
    m=18*p if nine else 6*p
    prefix={}
    for r in range(9 if nine else 1):
        a=[0]
        for i in range(m):
            ok=gcd(i,6*p)==1 and (not nine or (f*(r*r*i)**4-g)%9==0)
            a.append(a[-1]+int(ok))
        prefix[r]=a
    return m,[(d*d,mu[d],prefix[d%9 if nine else 0]) for d in range(1,cap+1) if mu[d] and gcd(d,6*p)==1]
def number(l,r,k,tag,p,e):
    assert 0<l<=r<=cap**2
    if tag==2:l,r=(l+2)//3,(r+2)//3
    m,arr=classes(k,tag,p,e)
    t=0
    for d,c,h in arr:
        if d>=r:break
        a,b=divmod((l-1)//d,m)
        x,y=divmod((r-1)//d,m)
        t+=c*((x-a)*h[-1]+h[y+1]-h[b+1])
    return t
def allrows():
    counts=Counter()
    transcript=[]
    for k in (1,2):
        lines=(here/f'phase{k}.log').read_text().splitlines()
        assert lines[-1].startswith('total ')
        assert int(lines[-1].split()[3])==int(lines[-1].split()[4])==0
        summary=list(map(int,lines[-1].split()[1:]))
        matrix=[list(map(int,r.split())) for r in lines[2:-1]]
        assert summary==[len(matrix),*(sum(v[i] for v in matrix) for i in range(7,11))]
        transcript+=lines[2:-1]
    rows=(here/'families.txt').read_text().splitlines()
    assert len(rows)==len(transcript)
    for row,t in zip(rows,transcript):
        k,h,i,j,x,X,y,Y,tag,p,e=map(int,row.split())
        xx=number(x,X,k,tag,p,e)
        yy=number(y,Y,k,0,p,0)
        vals=list(map(int,t.split()))
        assert vals[:10]==[k,h,tag,p,e,xx,yy,xx*yy,0,0]
        for a,v in enumerate((1,xx,yy,xx*yy,vals[10])):
            counts[(k,tag,p,e),a]+=v
            counts[(k,0,0,0),a]+=v
    for case in sorted({k for k,i in counts}):
        print('family',*case,*(counts[case,i] for i in range(5)))
def pure():
    import numpy as np
    def units(lo,hi,x3):
        a=lo|1
        ok=np.ones((hi-a+1)//2,dtype=bool)
        for s in ([9] if x3 else [3])+squares:
            if s>=hi:break
            ok[(-a*((s+1)//2))%s::s]=False
        return (a+2*np.flatnonzero(ok)).astype('<u4')
    src=Path(sys.argv[1]).resolve()/'paper/series/v5/Reproduction/gpu/split5.py'
    data=src.read_bytes().replace(b'\r\n',b'\n')
    lines=(here/'pure.log').read_text().splitlines()
    assert 'fallback=false' in lines[0] and lines[0].split()[-2] in {sha256(x).hexdigest() for x in (data,data.replace(b'\n',b'\r\n'))}
    assert 'primes 1228861 cuda 2.0.0 ' in lines[2] and lines[3]=='rough 839131 19271951'
    assert lines[-1].startswith('FINISHED 248 ')
    boxes=[s.split() for s in lines if s.startswith('box ')]
    assert [b[1:8] for b in boxes[:2]]==[['1','0','41','4','164','80','41'],['2','0','41','4','164','97','43']]
    records=Counter()
    seen=set()
    for line in lines:
        if line.startswith('record '):
            from sympy import factorint
            k,h,x,y=map(int,line.split()[1:])
            assert gcd(x,y)>1 and (k,x,y) not in seen
            seen.add((k,x,y));records[k,h]+=1
            v=32*x**4-y**6 if k==1 else x**4-128*y**6
            factors=factorint(v)
            assert v>0 and min(factors.values())>=2 and prod(p**e for p,e in factors.items())==v
    rows=(here/'pure.txt').read_text().splitlines()
    assert len(boxes)==250 and len(rows)==248
    tot=Counter()
    for row,t in zip(rows,boxes[2:]):
        k,h,i,j,x,X,y,Y=map(int,row.split())
        L=units(x,X,k==1);R=units(y,Y,False)
        assert len(L)==number(x,X,k,0,1,0)+(number(x,X,k,2,1,0) if k==1 else 0)
        assert len(R)==number(y,Y,k,0,1,0)
        assert list(map(int,t[1:6]))==[k,h,len(L),len(R),len(L)*len(R)]
        assert sha256(L.tobytes()+R.tobytes()).hexdigest()==t[8]
        assert int(t[7])==records[k,h] and len(bytes.fromhex(t[9]))==32
        for a,v in enumerate([1,*map(int,t[5:8])]):tot[k,a]+=v
    for k in (1,2):print('pure',k,*(tot[k,i] for i in range(4)))
if __name__=='__main__':
    if 'cpu' not in sys.argv[2:]:pure()
    if 'gpu' not in sys.argv[2:]:allrows()
