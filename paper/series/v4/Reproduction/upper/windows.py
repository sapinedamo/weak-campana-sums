"""Rational outer windows for the common upper interval. Use: python3 windows.py path/to/new18/five 150 212 > windows.txt"""
import gzip,csv,sys,math,functools
sys.dont_write_bytecode=True
sys.path.insert(0,sys.argv[1])
from refine import HERE,F,M,profiles,ell,endpoint,factors,reverse,charge
assert __debug__
p=profiles()
def root(n,e):
    l,h=0,1<<((n.bit_length()+e-1)//e)
    while l+1<h:
        x=(l+h)//2
        if x**e<=n:l=x
        else:h=x
    return l
@functools.lru_cache(None)
def arg(t):return root(1<<t.numerator,t.denominator)
def lower(h,x):
    v=root(arg(h)//x,5)
    return v if h.denominator==1 and v**5*x==1<<h.numerator else v+1
@functools.lru_cache(None)
def grid(k):
    # floor of 2^(k/1024)
    x=1<<k
    for _ in range(10):x=math.isqrt(x)
    return x
def windows(s,x,y,h0,h1,dc):
    fs=factors(x)
    D=max(F('.312415'),F(sum(reverse(p,e) for p,e in fs+factors(y)),1024*M))
    _,_,f=endpoint(h0,D)
    _,z,_=endpoint(h1,D)
    u0=lower(h0,x);u1=lower(h1,x)
    if u0>=u1:return
    hi=z-F(ell(y),1024)
    lo=h0-dc-F(ell(y)+1,1024)
    for sig,q,c,a,o,t in p:
        E=F(sum(charge(p,e,o,t) for p,e in fs),1024)
        lo=max(lo,(sig*h0+E-(a if s=='A' else c)-f)/q)
    if lo>=hi:return
    v0=grid(lo*1024//5)
    v1=grid(-((-hi*1024)//5))+1
    assert 0<v0<=v1<1<<28 and 0<u0<u1<1<<30
    return u0,u1,v0,v1
# Every dc must be certified by the radius table, or the trivial d<h<150.
slices=[(200,212,'18.3136'),(195,200,'18.6963'),(190,195,'19.1421'),(180,190,'20.2452'),(150,180,'150'),(100,150,'150'),(50,100,'150'),(0,50,'150')]
with gzip.open(HERE/'remaining.csv.gz','rt') as f:
    r=csv.reader(f);next(r)
    pairs=sorted([(s,*map(int,k)) for s,*k in r],key=lambda a:(a[0],a[2],a[1]))
assert len(pairs)==3190
for s,x,y,m,n in pairs:
    for i,j,t in slices:
        if not int(sys.argv[2])<=i<int(sys.argv[3]):continue
        w=windows(s,x,y,149+F(i,1000),149+F(j,1000),F(t))
        if w:print(s,x,y,i,*w)
