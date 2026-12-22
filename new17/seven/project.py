"""Reproject the difference. Run from any directory with python -B project.py --emit."""
from bounds import *
from reduce import coherent,gaussian_extra
N=16384
P=1<<96
def up(a,b):return (a+b-1)//b
@cache
def lowerlog(n):
    k=n.bit_length()-1
    z=(n*P)>>k
    for _ in range(14):
        k*=2
        z=(z*z)//P
        if z>=2*P:z//=2;k+=1
    return k
def ulog(z):
    # z / P >=1. Ceiling division at each normalization and squaring.
    k=z.bit_length()-97
    assert k>=0
    z=up(z,1<<k)
    for _ in range(32):
        k*=2;z=up(z*z,P)
        if z>=2*P:z=up(z,2);k+=1
    return k+1
def sqrt(z):return 1+isqrt(z*P)
@cache
def power(k,upper=True):
    # 2^(k/N), in units of 1/P. Nested square roots of two in [1,2].
    m,r=divmod(k,N)
    z=P
    for _ in range(14):
        z=isqrt((z*P)<<(r&1))+upper;r>>=1
    if m>=0:return z<<m
    return up(z,1<<-m) if upper else z>>-m
def cube(z):
    n=z*P*P
    a=1<<((n.bit_length()+2)//3)
    while True:
        b=(2*a+n//(a*a))//3
        if b>=a:return a+1
        a=b
def g(a,b):
    # Largest root of X^3 - 3(a/P)X = 2 sqrt(b/P).
    c=2*sqrt(b)*P*P
    a*=P
    x=128*P
    while True:
        y=up(2*x*x*x+c,3*(x*x-a))
        if y>=x:
            assert x*x>a and x*x*x-3*a*x>=c
            return x
        x=y
@cache
def rev(j):
    x=power(j+1)
    y=power(j+1,False)
    assert y>P
    # For R=(sqrt(x)+sqrt(x-1))^2 use 1+R=2x+2sqrt(x(x-1)).
    hi=2*x+2*(1+isqrt(x*(x-P)))
    lo=2*y+2*isqrt(y*(y-P))
    z=g(P,hi)*g(P,P+up(P*P,lo-P))
    return up(6*S*ulog(up(z*10000,45366*P)),1<<32)
@cache
def real(j):
    t=power(-j)
    h=g(cube(t),P)
    q=2*ulog(P+2*sqrt(t)+sqrt(8*sqrt(t)))
    return up(6*S*ulog(h),1<<32), up(S*q,1<<32)
@cache
def costs(gc,res):
    old=coherent(gc,res)
    # Old and new costs can separately use conservative representatives.
    # Joint compatibility remains necessary within each list.
    cases=[]
    for p in (3,5,7,11,13,17,19):
        if p<17 and gc%p==0:continue
        for e in (5,6):
            if pow(p,e,4)==res:
                cases.append(tuple(D.penalty(p,e) for D in FF))
    # For multiple primes every prime gives at least the ordinary fifth rate.
    assert all(D.penalty(3,e)>=5*D.ex[0]*low(3)//1024 for e in (5,6) for D in FF)
    cases.append(tuple(5*D.ex[0]*low(15)//1024 for D in FF))
    return old,cases
def test(C,w,prev):
    i=lowerlog(C);v=lowerlog(w)
    E,D=extra(w)
    if C%3==0 and w%3:E+=ternary(7)
    r=max(232274*i//N+E-21125780,
          *(obj.rate*i//N+obj.extra(w)+(obj.ternary(7) if C%3==0 and w%3 else 0)-obj.M for obj in DS))
    q=max(54100*i//N+D-1679200,
          *(p.rate(7)*i//N+gaussian_extra(w,p)-p.M-4000000 for p in GG))
    # j=floor(Nu) satisfies (j+1)/N > q/S, hence j >= floor(qN/S).
    j=max(q*N//S,96550*N//1000-i-1)
    assert j>=3*N
    h=min(30*N,255*N//2-i)
    if j>=h:return 0
    if r>=rev(j):
        l=j;b=h
        while l+1<b:
            m=(l+b)//2
            if rev(m)>r:b=m
            else:l=m
        j=b
        if j>=h:return 0
    H,G=real(j)
    a=H+2126100-36509*(i+j)//N
    b=G+3199000-(177150*i+423590*v+7*85820*j)//(7*N)
    d=G+FOR.M-((7*FOR.rate(8)-FOR.lam)*i+FOR.lam*v+7*FOR.rate(8)*j)//(7*N)
    f=H+1982700-35296*(i+j)//N
    T=tuple(H+obj.M-obj.rate*(i+j)//N for obj in FF)
    if min(a,b,d,f,*T)<=0:return 0
    if prev==2 and 100*(i+j)<11715*N and 100*i<11025*N:
        old,cases=costs(gcd(C,15015),C%4)
        if any(a>p and b>q and d>z and f>l for p,q,z,l in old) and any(all(s>t for s,t in zip(T,K))for K in cases):
            return 2
    return int(C%4==1)
def summary(rows):
    for k in [2,3,4]:
        z=[r for r in rows if r[k]]
        print('flag',k,'total type1 type2 distinct_w 3|C w=1 C%4=1_and_w=1',
              len(z),sum(r[k]==1 for r in z),sum(r[k]==2 for r in z),
              len(set(r[1]for r in z)),sum(r[0]%3==0 for r in z),sum(r[1]==1 for r in z),
              sum(r[1]==1 and r[0]%4==1 for r in z))
    print('union distinct_w intersection',len(rows),len({r[1]for r in rows}),sum(bool(r[2] and r[3])for r in rows))
def main():
    raw=(ROOT/'data/Campana_247_R16.csv').read_bytes()
    print('input',hashlib.sha256(raw).hexdigest())
    assert hashlib.sha256(raw).hexdigest()=='9b29e7f6a86b4417e7eaed1a3b16609f35d30aa1c25d92a7be0c32150cb14d5a'
    rows=[tuple(map(int,r))for r in csv.reader(raw.decode().splitlines()[1:])]
    summary(rows)
    out=[];removed=[];limited=[]
    for C,w,prev,a,s in rows:
        assert s==0
        flag=test(C,w,prev) if prev else 0
        assert 0<=flag<=prev
        if prev and not flag:removed.append((C,w))
        elif flag<prev:limited.append((C,w))
        if flag or a:out.append((C,w,flag,a,s))
    print('removed narrowed',len(removed),len(limited))
    print('removed with 3|C',sum(c%3==0 for c,w in removed))
    summary(out)
    table='C,w,difference,sum,sum_with_S\n'+''.join(','.join(map(str,r))+'\n'for r in out)
    print('output',hashlib.sha256(table.encode()).hexdigest())
    if '--emit' in sys.argv:(HERE/'projected.csv.gz').write_bytes(gzip.compress(table.encode(),mtime=0))
if __name__=='__main__':main()
