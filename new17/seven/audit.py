"""Cross-check changed flags at 60 decimal digits independently of the grid arithmetic.
The proof uses directed integer bounds in project.py, not this floating-point replay.
"""
from project import *
from decimal import Decimal as Z, getcontext
from collections import Counter
getcontext().prec=60
def log2(z):return Z(z).ln()/Z(2).ln()
def G(x):
    t=(x.sqrt()+(x-1).sqrt())**(Z(1)/3)
    return t+1/t
def L(u):
    x=Z(2)**u
    T=(x.sqrt()+(x-1).sqrt())**2
    return 6*log2(G(1+T)*G(1+1/T)/Z('4.5366'))
def check(C,w,prev,after):
    c=log2(C);v=log2(w)
    E,D=extra(w)
    if C%3==0 and w%3:E+=ternary(7)
    r=max(232274*c+E-21125780,
          *(obj.rate*c+obj.extra(w)+(obj.ternary(7) if C%3==0 and w%3 else 0)-obj.M for obj in DS))
    q=max(54100*c+D-1679200,
          *(p.rate(7)*c+gaussian_extra(w,p)-p.M-4000000 for p in GG))
    j=max(int(q*N/S),int((Z('96.55')-c)*N))
    # Using the actual c, not its lower projection. Evaluate at a fresh cut.
    h=30*N
    if S*L(Z(j)/N)<r:
        l=j
        while l+1<h:
            m=(l+h)//2
            if S*L(Z(m)/N)<r:l=m
            else:h=m
        j=l
    u=Z(j)/N
    assert max(q-S*u,r-S*L(u),S*(Z('96.55')-c-u))>=0
    y=Z(2)**(-u)
    H=6*S*log2((1+(1-y).sqrt())**(Z(1)/3)+(1-(1-y).sqrt())**(Z(1)/3))
    R=2*S*log2(1+2*y.sqrt()+(8*y.sqrt()).sqrt())
    a=H+2126100-36509*(c+u)
    b=R+3199000-(177150*c+423590*v+7*85820*u)/7
    d=R+FOR.M-((7*FOR.rate(8)-FOR.lam)*c+FOR.lam*v+7*FOR.rate(8)*u)/7
    f=H+1982700-35296*(c+u)
    T=tuple(H+obj.M-obj.rate*(c+u) for obj in FF)
    gap=(c+u-Z('127.5'))*S
    pure=max(gap,-min(a,b,d,f,*T))
    if not after and C%4==1:assert pure>Z('1e-8'),(C,pure)
    if prev==2:
        old,cases=costs(gcd(C,15015),C%4)
        p=max((c+u-Z('117.15'))*S,(c-Z('110.25'))*S,
              min(max(p-a,q-b,z-d,l-f)for p,q,z,l in old),
              min(max(t-s for s,t in zip(T,K))for K in cases))
        assert p>Z('1e-8'),(C,p)
def unpack(data):
    rows=[tuple(map(int,row))for row in csv.reader(data.decode().splitlines()[1:])]
    assert all(a[0]<b[0] for a,b in zip(rows,rows[1:]))
    return {C:(w,d,a,s)for C,w,d,a,s in rows}
def main():
    old=unpack((ROOT/'data/Campana_247_R16.csv').read_bytes())
    payload=gzip.decompress((HERE/'projected.csv.gz').read_bytes())
    assert hashlib.sha256(payload).hexdigest()=='3c98945b4d7c4593fcf4d2a2703a676750f456b9163a199ea0b2fd643478555c'
    new=unpack(payload)
    assert new.keys()<=old.keys()
    counts=Counter()
    for C,(w,d,a,s) in old.items():
        w2,d2,a2,s2=new.get(C,(w,0,0,0))
        assert (a,s,w)==(a2,s2,w2) and 0<=d2<=d
        if d2!=d:
            check(C,w,d,d2)
            counts[d,d2]+=1
    print('changed flag counts at independent decimal cut',sorted(counts.items()))
    assert sum(counts.values())==395
    rows=[(C,w,d)for C,(w,d,a,s) in new.items() if d]
    for t,part in [(118426,rows),(115427,[r for r in rows if r[0]%3==0]),
                   (114287,[r for r in rows if r[1]>1]),(110219,[r for r in rows if r[2]==2])]:
        C=max(r[0] for r in part)
        assert 2**(t-1)<=C**1000<2**t
        print('size max_C upper_c',len(part),C,Z(t)/1000)
    assert 54707*93+2465038-4*S==3552789
    # For 3|C the smallest gain on all encountered orders is attained at 7.
    D=DS[1]
    cut=4312*N//1000
    r=min(D.rate*93+D.extra(w)+(D.ternary(7) if w%3 else 0)-D.M for C,w,d in rows if C%3==0)
    print('cut index and upper bound vs lower requirement',cut,rev(cut),r)
    assert rev(cut)<r
if __name__=='__main__':main()
