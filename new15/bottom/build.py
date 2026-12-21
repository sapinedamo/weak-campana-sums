"""Build a complete row list for the bottom range of C. Run from this directory."""
import sys, csv, gzip, hashlib
from pathlib import Path
from math import gcd
from functools import cache
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'corner'))
from core import *
assert __debug__
def sq(z):return F(1+isqrt((z.numerator<<160)//z.denominator),1<<80)
@cache
def rates(i):
    z=1<<(8*80-i)
    for _ in range(3):z=isqrt(z)
    t=F(z+1,1<<80)
    h=upperroot(cbrt(t),1+t)
    return ceil(10**6*(F('2.1261')+6*lg(h).hi)),ceil(10**6*(F('3.199')+2*lg(1+2*sq(t)+sq(4*sq(t*t+t)+4*sq(t))).hi))
@cache
def low(x):return (x**1024).bit_length()-1
@cache
def powercost(p,e):
    if p==3:return [1400000,2521000,2378000,2701000,3383000,3294000,3588000,4000000][min(e,12)-5]
    v=156560 if e%p==0 else [63130,91090,107140,117510,124660,129850][min(e,10)-5]
    return e*v*low(p)//1024
def partners(P):
    # Every selected prime is charged at least .31565 log2 p.
    H=2**(P//315650+1)
    assert H<=65536
    primes=[p for p in range(3,H,2) if all(p%d for d in range(3,isqrt(p)+1,2))]
    def visit(i,W,c):
        yield W,c,41140*low(W)//1024
        for b in range(i,len(primes)):
            p=primes[b]
            for e in range(5,66):
                price=c+powercost(p,e)
                if price<P:yield from visit(b+1,W*p**e,price)
                if e>=12 and c+129850*e*low(p)//1024>=P:break
            else:raise AssertionError
    return list(visit(0,1,0))
@cache
def root(i,W):
    lo,hi=0,1<<26
    while lo+1<hi:
        m=(lo+hi)//2
        if (W*m**4)**8 < (1<<i):lo=m
        else:hi=m
    assert (W*lo**4)**8 < 1<<i <= (W*hi**4)**8
    return hi
def build(limit=81):
    raw=gzip.decompress((Path(__file__).resolve().parents[2]/'new14/corner/final.csv.gz').read_bytes())
    assert hashlib.sha256(raw).hexdigest()=='b67cfcc4217077490eb1bb6f871207a3179a37c15779dee93e4b0e4f586febb1'
    L=8*85
    maxP=rates(L-limit*8)[0]-36509*85
    terms=partners(maxP)
    print('maxP',maxP,'products',len(terms))
    stats={}
    rows=[]
    for r in list(csv.reader(raw.decode().splitlines()))[1:]:
        C,w,d,s,q=map(int,r)
        if C>=1<<limit:break
        assert q<=s
        u=(C**8).bit_length()
        t=low(C)-low(w)+1
        def test(i,P,G):
            v,g=rates(i-u)
            return 36509*i//8+P<v and 85820*i//8+G<g+ceil(F(423590*t,7168))
        for sign,flag in [(-1,d),(1,s)]:
            if not flag:continue
            stat=stats.setdefault((C.bit_length(),sign),[0]*5)
            stat[0]+=1
            for W,P,G in terms:
                if flag==1 and W>1 or (W+sign*C)%4 or gcd(C,W)>1:continue
                if not test(L,P,G):continue
                a=L;b=8*102
                assert not test(b,P,G)
                while a+1<b:
                    m=(a+b)//2
                    if test(m,P,G):a=m
                    else:b=m
                x0,x1=root(L,W),root(b,W)
                if x0==x1:continue
                assert W<2**64 and W*(x1-1)**4+C < 1<<103
                rows.append((C.bit_length(),sign,C,W,x0,x1))
                stat[1]+=1;stat[2]+=x1-x0;stat[3]=max(stat[3],b);stat[4]=max(stat[4],x1)
    for k,v in sorted(stats.items()):print(*k,*v)
    print('all',len(rows),sum(x[-1]-x[-2] for x in rows),max(x[3]for x in rows))
    return rows
if __name__=='__main__':
    z=build(int(sys.argv[1]) if len(sys.argv)>1 else 81)
    out=''.join(' '.join(map(str,r))+'\n' for r in z)
    if '--emit' in sys.argv:Path('rows.txt').write_text(out)
    else:assert Path('rows.txt').read_text()==out
