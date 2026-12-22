"""Check the R18 dihedral profile family by rational intervals.
Reproduce the list at each of the stated height floors, with both signs.
"""
import sys, gzip, csv, os
from functools import lru_cache
from pathlib import Path
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
OUTPUT=Path(os.environ.get("R18_FIVE_OUTPUT",HERE))
OLDER=HERE.parents[1]/'new17'/'large'
sys.path.insert(0,str(OLDER))
import joint
from scalar import F,I,ln,gain,cost
if not __debug__:raise RuntimeError('Run with assertions enabled')
M=10**6
ORD=[5,6,7,8,9,10,11,12,13,14,16,17,200000]
TERN=range(5,25)
def lg(x):return ln(x)/ln(2)
def lo(x):return (x.lo*M)//1
def hi(x):return -((-x.hi*M)//1)

def clip_integral(l,h,A,B,K):
    """Integrate min(K,max(0,A+B*u)) against du/u^2."""
    pts=[l,h]
    if B:pts.extend(u for u in [-A/B,(K-A)/B] if l<u<h)
    pts.sort()
    total=I(0)
    for i,j in zip(pts,pts[1:]):
        c=A+B*(i+j)/2
        if c<=0:continue
        if c>=K:total+=K*(1/i-1/j)
        else:total+=A*(1/i-1/j)+B*ln(j/i)
    return total

def profile(row):
    raw_a,raw_b,v,*weights=map(int,row)
    v=F(v,100000)
    L,a,b=F(5),F(raw_a,1000),F(raw_b,1000)
    R=1-1/L+1/a-1/b
    lam=(1/a-1/b)/R
    assert 1<L/4<a<L/3 and 1<b/2<2 and b/3<a
    Q2=((1-1/min(a,b/2))/2+max(0,1/a-2/b)+(1/max(a,b/2)-F(1,2))/2+(1-4/L)/4)/R
    Q3=(F(1,6)+1/(6*a)-1/L+max(0,F(1,6)-1/(2*b)))/R
    B3=6*lam-12*Q3
    B2=16*lam-12*Q2-2
    S=[ln(2)/2-ln(3)/4,ln(2)/2+ln(3)/4]
    weights=[F(t,100000) for t in weights]
    assert len(weights)==2*(len(ORD)+len(TERN))
    def score(H,z,i):
        assert 0<z<=F(3,5)
        D=H-(F(1,2) if 2*H%3==0 else 1)
        assert (H==1 and D==0) or 3*D>=H
        g=H*gain(L,a,b,z,S[i],H/(H-D))
        x=H*z
        r=max(F(1),b/3)
        extra=clip_integral(F(1),r,2*H-D,-3*x,H-D)
        extra+=clip_integral(r,a,H,-3*x,F(1))
        extra+=clip_integral(a,L/3,F(1),F(0),F(1)) if H==1 else clip_integral(a,L/3,-3*D,3*x,F(1))
        return g+extra/(3*R)
    ordinary={}
    for e in ORD:
        s=3*sum(gain(L,a,b,weights.pop(0),S[i],F(e,2)) for i in (0,1))
        if e==5:s5=s
        ordinary[e]=lo((s-s5)*(e if e<200000 else 1)) if e>5 else 0
    ternary={}
    for e in TERN:
        total=sum(6*score(F(e-3,2)+i,weights.pop(0),i) for i in (0,1))+3+B3-e*s5
        ternary[e]=lo(total)
    assert min(ordinary.values())>=0 and min(ternary.values())>=0
    joint.L,joint.a,joint.b,joint.R=L,a,b,R
    B2a=5*s5-6*(joint.run(v,S[0])+joint.run(F(0),S[1]))
    V=12*cost(L,a,b)/ln(2)+(3+B3)*lg(3)
    return lo(s5-1),-((-2*lam*M/5)//1),hi(V+B2),hi(V+B2a),ordinary,ternary

@lru_cache(None)
def ell(p):
    return (p**1024).bit_length()-1
@lru_cache(None)
def factors(X):
    ans=[]
    p=3
    while X>1:
        assert p**5<=X
        if X%p==0:
            e=0
            while X%p==0:
                e+=1
                X//=p
            assert e>=6 or (p==5 and e==5)
            ans.append((p,e))
        p+=2
    return ans
def reverse(p,e):
    return (72873 if e%p==0 else [0,22425,35878,44583,50539,54793][min(e,10)-5])*e*ell(p)
def charge(p,e,o,t):
    return (t[e] if p==3 else e*o[200000] if e%p==0 else o[e])*ell(p)

@lru_cache(None)
def upper(k,n):
    l,r=0,10**12
    target=10**(12*n)
    while l+1<r:
        mid=(l+r)//2
        if (mid**n<<k)>=target:r=mid
        else:l=mid
    return F(r,10**12)
@lru_cache(None)
def real(k):
    c=2+F(6,1)/F('.693')*(upper(k,100)/12+upper(k+200,300))
    return -((-M*c)//1)
def endpoint(h,D):
    d=F('16.217')+F('.2299')*(h-F('144.06'))+F('.885')*(D-F('.312415'))
    return h,h-d,real((d*100)//1)

def feasible(row,profs,bottom,top,three):
    side,X,Y,m,n=row
    if three and Y%3==0:return False
    fs=factors(X)
    fy=factors(Y)
    D=max(F('.312415'),F(sum(reverse(p,e) for p,e in fs+fy),1024*M))
    endpoints=(endpoint(bottom,D),endpoint(top,D))
    ly=sum(e*ell(p) for p,e in fy)
    if three and X%3:fs=fs+[(3,5)]
    left,right=F(0),F(1)
    for s,q,c,a,o,t in profs:
        E=sum(charge(p,e,o,t) for p,e in fs)
        V=(c if side=='C' else a)-F(E+q*ly,1024)
        l,r=(V+f+q*z-s*h for h,z,f in endpoints)
        if l<=0 and r<=0:return False
        if l<=0:left=max(left,l/(l-r))
        if r<=0:right=min(right,l/(l-r))
        if left>=right:return False
    return True
def stat(rows):
    proj={(m,n) for side,X,Y,m,n in rows}
    return (len(rows),len(proj),max(m*n for m,n in proj),
            len({x[1] for x in rows}),len({x[2] for x in rows}),
            sum(m==1 for m,n in proj),sum(n==1 for m,n in proj),
            sum(m*n>m and m*n>n for m,n in proj))
def data():
    with gzip.open(OLDER/'remaining.csv.gz','rt') as f:
        r=csv.reader(f);next(r)
        return [(side,*map(int,n)) for side,*n in r]
def profiles():
    with open(HERE/'weights.csv') as f:return list(map(profile,csv.reader(f)))
def main():
    profs=profiles()
    print('Profile sigma q V_C V_A O6 ordinary-divisible T5 T6 T7 T8 T9')
    for i,(s,q,c,a,o,t) in enumerate(profs,1):print(i,s,q,c,a,o[6],o[200000],*[t[e] for e in range(5,10)])
    rows=data()
    remain=[]
    print('Parity h>= 3|A_required pairs projections max_product X_count Y_count a_A=1 a_C=1 both>1')
    for side in 'CA':
        base=[r for r in rows if r[0]==side]
        assert len(base)==(3866 if side=='C' else 658)
        for floor in ['144.06','148.242','149.20']:
            for three in [False,True]:
                keep=[r for r in base if feasible(r,profs,F(floor),F('149.212'),three)]
                print(side,floor,three,*stat(keep),flush=True)
                if not three and floor=='144.06':
                    remain.extend(keep)
                    base=keep
    out='even_input,X,Y,a_A,a_C\n'+''.join(','.join(map(str,r))+'\n' for r in remain)
    (OUTPUT/'refined.csv.gz').write_bytes(gzip.compress(out.encode(),mtime=0))
if __name__=='__main__':main()
