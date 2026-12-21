"""Integer ceiling and floor tests for odd seven-full smaller inputs."""
from core import *
from math import isqrt
from bisect import bisect_right
from hashlib import sha256
def sqrtup(x):return F(1+isqrt((x.numerator<<128)//x.denominator),1<<64)
def root(i):
    z=1<<i
    for _ in range(3):z=isqrt(z)
    return z
def rt(i):return F(root(8*64+i)+1,1<<64)
def logup(x):return lg(F(x)).hi
def up(x):return ceil(x*10**6)
q=F('.42359')/7
def cuts():
    vv=[];mm=[];gg=[]
    for j in range(241):
        r=rt(-j)
        ps=2*logup(1+2*sqrtup(r)+sqrtup(4*sqrtup(r*r+r)+4*sqrtup(r)))
        if j==240:assert (F('.08582')-q)*85+q*30>F('3.199')+ps
        hh=upperroot(1 if j==0 else cbrt(r),1+r)
        if j==0:hh=upperroot(r,1+r)
        g=upperroot(1,4*rt(j+1)+2)
        vv.append(up(F('2.12610')+6*logup(hh)-F('.036509')*j/8))
        mm.append(up(F('21.12578')+6*logup(2*g/F('4.5366'))))
        gg.append(up(F('3.199')+ps-F('.08582')*j/8))
    assert list(reversed(sorted(vv)))==vv and sorted(mm)==mm and list(reversed(sorted(gg)))==gg
    return vv,mm,gg
V,M,G=cuts()
primes=bytearray([1])*150001
for i in range(2,388):
    if primes[i]:primes[2*i::i]=bytes(150000//i-1)
P=[(p,p**7,(p**1024).bit_length()-1)for p in range(3,150001,2) if primes[p]]
assert 150000**7>1<<120
def cost(p,e):
    if p==3:return (387000,848000,1090000,1279000)[min(e-7,3)]
    return e*((110800 if p==7 else 0) if e==7 else 34680 if e==8 else 58580 if e==9 else 75580 if e<12 else 97590 if e<14 else 110800)
def ceilroot(i):
    r=root(i)
    return r+int(r**8<1<<i)
HH=[ceilroot(i) for i in range(961)]
def cg(x,y,b,e,idx):
    if x>=1<<55:
        i=bisect_right(HH,x)-1
        j=bisect_right(M,232274*i//8+e//1024)
        j=max(j,85*8-i-1)
        if j<240 and V[j]>36509*i//8 and G[j]>(177150*i*128+423590*b)//(7*1024):
            yield x,y,i,j
    for k in range(idx,len(P)):
        p,t,lg=P[k]
        n=x*t
        if n>=1<<120:break
        m=7
        while n<1<<120:
            free=m==7 and p!=7
            yield from cg(n,p*y if free else y,b if free else b+m*lg,e+lg*cost(p,m),k+1)
            n*=p;m+=1
print('Cut threshold check',F(85820*7-423590,8),flush=True)
assert F(85820*7-423590,8)==F(177150,8)
out=[(x,y,i,j) for x,y,i,j in cg(1,1,0,0,0)]
print('all',len(out))
print('minimum and maximum C',min(out),max(out))
print('y',min(y for x,y,i,j in out),max(y for x,y,i,j in out))
print('max w',max(x//y**7 for x,y,i,j in out))
print('w count',len(set(x//y**7 for x,y,i,j in out)))
assert not any(y==1 and x%7**7==0 and x%7**8 for x,y,i,j in out)
out=[r for r in out if r[1]!=1]
print('After deleting y=1',len(out))
print('W count',len(set(x//y**7 for x,y,i,j in out)))
print('Minimum y',min(y for x,y,i,j in out))
print('Minimum C',min(out))
print('classes mod 4',*[sum(x%4==r for x,y,i,j in out)for r in (1,3)])
assert min(out)[0]>1<<64
print('sha256',sha256(''.join(str(x)+'\n' for x,y,i,j in sorted(out)).encode()).hexdigest())
assert len(out)==105843 and len(set(x//y**7 for x,y,i,j in out))==875
assert min(out)[0]==569**7 and len(set(x for x,y,i,j in out))==len(out)
assert sha256(''.join(str(x)+'\n' for x,y,i,j in sorted(out)).encode()).hexdigest()=='9501ef918af4c2f4fa1f6b16b00497e01cbb25458cec9a8b734b553679c90b92'
import sys
if '--emit' in sys.argv:
    from pathlib import Path
    import gzip
    raw=('C,y,w,i,j_min\n'+''.join(f'{x},{y},{x//y**7},{i},{j}\n' for x,y,i,j in sorted(out))).encode()
    Path('projection.csv.gz').write_bytes(gzip.compress(raw,compresslevel=6,mtime=0))
