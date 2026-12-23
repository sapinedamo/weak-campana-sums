"""Analytic constants and outward domain cuts for the two even seven-full cases.
python3 rows.py [repository root], from the Reproduction/sevenparity directory.
Pass --emit as second argument to write the full m=5 domain to standard output.
"""
from fractions import Fraction as F
from pathlib import Path
import sys
from math import isqrt
from bisect import bisect_right
sys.dont_write_bytecode=True
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'dihedral'))
import check_profiles as p
sys.path.insert(0,str(p.root/'new14/seven'))
from bounds import bound, eighth, ceilp
from core import row, upperroot,cbrt,lg
def log(*args):
    print(*args,file=sys.stderr,flush=True)
a,b=F('1.134'),F(2)
R=1-1/p.L+1/a-1/b
lam=(1/a-1/b)/R
q2,q3=p.savings(a,b)
g=lambda i,z,h:p.isolated(a,b,i,F(z),F(h))
g0,g1=g(0,'.372',2),g(1,'.2825',2)
s=3*(g0+g1)
b3=6*lam-12*q3
b5=5*s-3-6*g(0,'.313',1)-12*g1
b6=6*s-3-9*g(0,'.313','1.5')-15*g(1,'.309','2.5')
b7=9*g0+3*g1-3
savings=[p.down((b3-t)*p.ln(3)/p.ln(2)) for t in (b5,b6,b7)]
log('direct ternary lower millionths',*savings)
assert all(x>=y for x,y in zip(savings,[545000,1436000,1436000]))
base=12*p.cost(p.L,a,b)/p.ln(2)+(3+b3)*p.ln(3)/p.ln(2)
V5=base+5*s-6*(p.dyadic(a,b,F('.831'))+p.dyadic(a,b,F(0)))
V7=base+14*lam-12*q2-2
assert V5.hi<F('.053') and V7.hi<F('1.460')
p.L,a,b=F('4.7'),F('1.334'),F('3.99')
R=1-1/p.L+1/a-1/b
lam=(1/a-1/b)/R
q2,q3=p.savings(a,b)
with __import__('contextlib').redirect_stdout(sys.stderr):
    s7,M7,S,M0,J=row(7,'4.7 1.334 3.99 .414 .306 .374 .252')
M5=M0-6*lam
J2=6*(p.dyadic(a,b,F('.374'))+p.dyadic(a,b,F('.252'))-F('.252')*(p.S[1]-p.S[0])/R)
assert J2.lo<=J.hi and J2.hi>=J.lo and J2.lo>F('6.19057')
assert M5.hi<F('18.799') and M7.hi<F('16.7469')
log('V5 V7 M5 M7 upper millionths',*[p.up(x) for x in [V5,V7,M5,M7]])
X,Y=bound('18.799','.053','.232274',332284,1)
assert max(X,Y)<F('98.91') and max(X,Y)-F(332284,65536)<F('93.84')
assert bound('18.799','.053','.232274',8*65536,1)[1]<85
log('initial rectangle',float(X),float(Y))
def cuts(d):
    t=1/eighth(max(0,d-1))[0]
    u=eighth(d+1)[1]
    v=F('.053')+6*lg(upperroot(cbrt(t) if t<1 else 1,1+t)).hi
    m=F('18.799')+6*lg(2*upperroot(1,4*u+2)/F('4.5366')).hi
    return ceilp(v),ceilp(m)
C=[]
primes=[n for n in range(3,12001,2) if all(n%r for r in range(3,isqrt(n)+1,2))]
def low(p): return (p**1024).bit_length()-1
def cg(x,k,v):
    if 1<<77<=x<1<<94:
        j=(x**8).bit_length()-1
        C.append((x,j,v//1024+232274*j//8))
    for r in range(k,len(primes)):
        p=primes[r];t=x*p**7
        if t>=1<<94:break
        e=7
        while t<1<<94:
            if p==3:b=(387000,848000,1090000,1279000)[min(3,e-7)]
            else:b=e*((110800 if p==7 else 0) if e==7 else 34680 if e==8 else 58580 if e==9 else 75580 if e<12 else 97590 if e<14 else 110800)
            cg(t,r+1,v+b*low(p));t*=p;e+=1
cg(1,0,0)
assert len(C)==len(set(x for x,j,b in C))==50377 and 12000**7>1<<94
table=[cuts(d)for d in range(176)]
cells={}
lim=0
for i in range(680,792):
    B=[]
    for x,j,b in C:
        if j>i:continue
        v,m=table[i-j]
        h=v-36509*i//8
        if b<m and h>0:B.append((h,x,j));lim=max(lim,h)
    cells[i]=sorted(B,reverse=True)
assert 315000*low(12000)>1024*lim and 91000*30*low(5)>1024*lim
Q=[]
def ag(q,d,k,v):
    Q.append((q,d,v//1024))
    for r in range(k,len(primes)):
        p=primes[r];f=low(p)
        if v+315000*f>=1024*lim:break
        for e in range(5,30):
            w=v+e*f*(63000 if e==5 else 91000)
            if w>=1024*lim:break
            ag(q*p**(e-4),d*p,r+1,w)
for q,r in ((1,0),(3,545000),(9,1436000),(27,1436000)):
    ag(q,1 if q==1 else 3,1,r*1024)
log('C Q lim',len(C),len(Q),lim)
def upper(i):
    return isqrt(isqrt(isqrt((1<<i)-1)))
total=old=0
for i,L in cells.items():
    for q,d,r in Q:
        a=isqrt(isqrt(upper(i)//(32*q)))+1
        b=isqrt(isqrt(upper(i+1)//(32*q)))
        a+=(d-a)%(2*d)
        if a>b:continue
        k=(b-a)//(2*d)+1
        for h,x,j in L:
            if r>=h:break
            total+=k
            if i>=704 or j>=656:old+=k
            if '--emit' in sys.argv:print(i,q,a,b,2*d,x>>64,x%2**64)
log('positions, earlier subdomain',total,old)
assert old==3308917355
