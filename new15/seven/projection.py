
"""Reproject the R14 surviving odd inputs. Run with --emit to create the CSV."""
from local import *
from bisect import bisect_right
from pathlib import Path
from math import gcd
import csv,sys,gzip,hashlib
N=128
B=512
S=10**6
@cache
def rt(j):
    t=1<<(N*64+j)
    for _ in range(7):t=isqrt(t)
    return F(t+1,1<<64)
def sq(x):return F(isqrt((x.numerator<<128)//x.denominator)+1,1<<64)
def ul(x):
    k=x.numerator.bit_length()-x.denominator.bit_length()
    x/=F(2)**k
    if x<1:x*=2;k-=1
    assert 1<=x<2
    m=ceil(x*(1<<96))
    for _ in range(32):
        m=(m*m+(1<<96)-1)>>96
        k*=2
        if m>=1<<97:m=(m+1)>>1;k+=1
        assert 1<<96<=m<=1<<97
    return F(k+1,1<<32)
def makecuts(sign):
    V,R,G,T=[],[],[],[]
    for j in range(30*N):
        t=rt(-j)
        x=rt(j+1)
        w=F(j,N)
        h=upperroot(t if j==0 else cbrt(t),1+sign*t)
        g=upperroot(1,4*x+2*sign)
        V.append(ceil(S*(F('2.1261')+6*ul(h)-F('.036509')*w)))
        R.append(ceil(S*6*ul(2*g/F('4.5366'))))
        G.append(ceil(S*(F('3.199')+2*ul(1+2*sq(t)+sq(4*sq(sign*t*t+t)+4*sq(t)))-F('.08582')*w)))
        T.append(ceil(S*(F('.480')+(ul(4*(sq(x)+sq(1+x))**2) if sign else F('1.1992')+F(j+1,N)))))
    assert V==sorted(V,reverse=True) and R==sorted(R) and G==sorted(G,reverse=True) and T==sorted(T)
    return V,R,G,T
@cache
def low(p):return (p**1024).bit_length()-1
@cache
def extra(w):
    v=r=0;p=3
    while w>1:
        if w%p==0:
            e=0
            while w%p==0:w//=p;e+=1
            assert e>=8 or (p==7 and e==7)
            k=10**6 if e%p==0 else e
            if p==3:v+=1024*ternary(e)
            else:v+=e*higher(k)*low(p)
            r+=e*(gauss(k)-54100)*low(p)
        p+=2
        assert p<150005
    return v//1024,r//1024
@cache
def options(g,res):
    t=[(1771800,205700*low(15)//1024)]
    for p in (3,5,7,11,13):
        if g%p==0:continue
        for e in (5,6):
            if pow(p,e,4)!=res:continue
            P=(1400000 if e==5 else 2521000) if p==3 else (546540 if e==6 else 782800 if p==5 else 315650)*low(p)//1024
            t.append((P,41140*e*low(p)//1024))
    p=17 if res==1 else 19
    t.append((315650*low(p)//1024,205700*low(p)//1024))
    return list(set(t))
@cache
def bitfloor(n):
    if "--exact" in sys.argv:return (n**512).bit_length()-1
    k=n.bit_length()-1
    l=(n<<64)>>k
    h=l+1
    for _ in range(9):
        k*=2
        l=l*l>>64
        h=(h*h+(1<<64)-1)>>64
        if l>=1<<65:
            k+=1
            l>>=1
            h=(h+1)>>1
        if h>=1<<65:return (n**512).bit_length()-1
    return k
def main():
    assert gauss(7)>54100
    raw=gzip.decompress(Path('input.csv.gz').read_bytes())
    assert hashlib.sha256(raw).hexdigest()=='b67cfcc4217077490eb1bb6f871207a3179a37c15779dee93e4b0e4f586febb1'
    cuts=[makecuts(s) for s in (0,1)]
    print("cuts verified",flush=True)
    out=[]
    for row in csv.reader(raw.decode().splitlines()[1:]):
        C,w,*old=map(int,row)
        c=bitfloor(C);v=bitfloor(w)
        E,D=extra(w)
        if C%3==0 and w%3:E+=ternary(7)
        status=[]
        for prev,(sign,M,h,top,z) in zip(old,[(0,21125780,129125,11715,11025),(1,21125780,129125,11728,11036),(1,15828410,121000,10572,9646)]):
            if not prev:status.append(0);continue
            V,R,G,T=cuts[sign]
            j=max((85*B-c-1)//4,bisect_right(R,232274*c//B+E-M),bisect_right(T,54100*c//B+D))
            if j>=30*N or 1000*(c+4*j)>=h*B:status.append(0);continue
            a=V[j]-36509*c//B
            b=G[j]-(177150*c+423590*v)//(7*B)
            res=(-C if sign else C)%4
            if prev==2 and 100*(c+4*j)<top*B and 100*c<z*B and any(a>p and b>q for p,q in options(gcd(C,15015),res)):status.append(2)
            elif res==1 and min(a,b)>0:status.append(1)
            else:status.append(0)
        assert status[2]<=status[1]
        if any(status):out.append((C,w,*status))
    for k in [2,3,4]:
        a=[r for r in out if r[k]]
        print(k,len(a),sum(r[k]==1 for r in a),sum(r[k]==2 for r in a),len(set(r[1] for r in a)),min(r[0] for r in a),max(r[0] for r in a),sum(r[0]%3==0 for r in a))
    print('union',len(out),len(set(r[1] for r in out)),sum(bool(r[2] and r[3]) for r in out))
    table='C,w,difference,sum,sum_with_S\n'+''.join(','.join(map(str,r))+'\n'for r in out)
    print('csv',hashlib.sha256(table.encode()).hexdigest())
    if '--emit' in sys.argv:Path('projected.csv.gz').write_bytes(gzip.compress(table.encode(),mtime=0))
if __name__=='__main__':main()
