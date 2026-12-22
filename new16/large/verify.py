"""Check the mod-25 sieve, forward score and six height comparisons."""
from pathlib import Path
import sys, hashlib, gzip, csv
from itertools import product
from functools import lru_cache
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]/"new15"/"large"))
from scalar import F, ln, gain, I

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")
def lg(x): return ln(x)/ln(2)
L,a,b=map(F,['2.999','1.13','2.83'])
R=1-1/L+1/a-1/b
lam=(1/a-1/b)/R
s=2*(gain(L,a,b,F('.52081'),I(0),F(5,2))+gain(L,a,b,F('.38770'),ln(2)/2,F(5,2)))
assert s.lo>F('.91878382')
assert (5*s-3*lam).lo>F('3.26287')
print('s_5/2 > .91878382, b_5 > 3.26287')
def rev(B,T,e,X):
    K=F(B)+24*(1-F('.638583277'))+F(T)+6*F('.416524524')*F('2.3219281')
    return ((K+lg(X))/F('.126446215')+lg(4*X+2)-2*e)/2
def fwd(B,D,e,X):
    return ((F(B)+24*(1-F('.644029093'))+F(D)-F('3.26287')*lg(5))/(2*F('.088577030'))
            +1-e+lg(F(4*X,4*X-1)))
for T,D,e,X,B,r,f in [
    ('-6.1122','10.407444',1,1024,'11.466316','124.418','128.934'),
    ('-9.1618','8.189037',1,256,'11.516336','109.925','116.695'),
    ('-4.69704','9.253554',0,256,'11.516336','122.640','123.704')]:
    rs=rev('13.472',T,e,256) if e else F('137.93')-2*F('.416524523')*F('2.32192')/F('.126446215')
    assert (rs.hi if e else rs)<F(r)
    if X>256: assert rev('11.835',T,e,X).hi<F(r)
    assert fwd(B,D,e,X).hi<F(f)
    print('T',T,'X',X,'reverse <',r,'forward <',f)
# f(3), f'(3)/5 and the residue condition
assert (-pow(3,-1,25))%25==8
assert (-32*8*pow(256*9,-1,5))%5==1
units=[u for u in range(25) if u%5]
fifths=sorted({pow(u,5,25) for u in units})
assert fifths==[1,7,18,24]
assert [x for x in units if (x+1)**2*pow(4*x,-1,25)%25==23]==[2,13]
@lru_cache(None)
def fibre(m,n,sign):
    before=set()
    for u,v in product(fifths,repeat=2):
        A=m*u%25
        C=n*v%25
        if (A+sign*C)%25 in [z*z%25 for z in range(25)]:
            before.add((A,C))
    def ratio(pair): return sign*pair[0]*pow(pair[1],-1,25)%25
    after={p for p in before if ratio(p) not in (1,2,13)}
    top={p for p in after if ratio(p)!=24}
    return len(before),len(after),len(top)
raw=gzip.decompress((here.parents[1]/'new15/large/coefficients.csv.gz').read_bytes())
assert hashlib.sha256(raw).hexdigest()=='6871b0123e76eb7b465ab045c6030c36616509eb6384a9f0167d3ca8b9e6f354'
print('S parity pairs_unit before after top')
for S,side in product((0,1),'CA'):
    rows=[(int(m),int(n)) for s,m,n,g in list(csv.reader(raw.decode().splitlines()))[1:]
          if s==side and int(g)>=S and int(m)*int(n)%5]
    totals=[]
    for sign in (1,-1):
        totals.append(tuple(map(sum,zip(*(fibre(m%25,n%25,sign) for m,n in rows)))))
    assert totals[0]==totals[1]
    print(S,side,len(rows),*totals[0])
