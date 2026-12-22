"""Refine the R15 odd projection, preserving its three status flags."""
from profiles import *
import direct as dr
from reciprocal import PLAIN,SIGNED
import projection
# Use the original directed formulas on a common 1/512 grid.
N=projection.N=B
@cache
def root512(j):
    z=1<<(N*64+j)
    for _ in range(9):z=isqrt(z)
    return F(z+1,1<<64)
projection.rt=root512
@cache
def gaussian_extra(w,profile):
    r=0;p=3
    while w>1:
        if w%p==0:
            e=0
            while w%p==0:w//=p;e+=1
            k=10**6 if e%p==0 else e
            d=profile.rate(k)-profile.rate(7)
            assert d>0
            r+=e*d*low(p)
        p+=2
        assert p<150005
    return r//1024
@cache
def coherent(g,res):
    r=FOR.rate(8)
    # Multiple primes give at least five orders of each.
    ordinary=FOR.rate(10)-r
    t=[(1771800,205700*low(15)//1024,5*ordinary*low(15)//1024,0)]
    for p in (3,5,7,11,13):
        if g%p==0:continue
        for e in (5,6):
            if pow(p,e,4)!=res:continue
            P=(1400000 if e==5 else 2521000) if p==3 else (546540 if e==6 else 782800 if p==5 else 315650)*low(p)//1024
            q=e*(FOR.rate(2*e)-r)
            if (p,e)==(3,6) or (p,e)==(5,5):
                q=min(e*(FOR.rate(10**6)-r),(e+2)*(FOR.rate(2*e+4)-r))
            d=(dr.e3 if e==5 else 1358000) if p==3 else (6*dr.e6 if e==6 else 5*dr.efree if p==5 else 5*dr.e5)*low(p)//1024
            t.append((P,41140*e*low(p)//1024,q*low(p)//1024,d))
    p=17 if res==1 else 19
    t.append((315650*low(p)//1024,205700*low(p)//1024,5*ordinary*low(p)//1024,5*dr.e5*low(p)//1024))
    return list(set(t))
def tables(sign):
    V,R,G,T=makecuts(sign)
    P=(DIFF,SUM)[sign]
    A=[x+FOR.M-3199000+((85820-FOR.rate(8))*j+N-1)//N for j,x in enumerate(G)]
    H=[x+P.M-(480000 if sign else -2320800) for x in T]
    assert A==sorted(A,reverse=True) and H==sorted(H)
    return V,R,G,T,P,A,H
def main():
    raw=gzip.decompress((here.parents[1]/'new15/corner/final.csv.gz').read_bytes())
    print('input',hashlib.sha256(raw).hexdigest(),flush=True)
    assert hashlib.sha256(raw).hexdigest()=='3c1346e224d848d1f206f542fb47a28ba39c7eeba00636fa73204be93f6795cd'
    for p in (DIFF,SUM,FOR):p.show()
    cuts=[tables(s) for s in (0,1)]
    print("cuts verified",flush=True)
    out=[]
    for row in csv.reader(raw.decode().splitlines()[1:]):
        C,w,*old=map(int,row)
        c=bitfloor(C);v=bitfloor(w)
        E,D=extra(w)
        if C%3==0 and w%3:E+=ternary(7)
        status=[]
        for prev,(sign,M,h,top,z) in zip(old,[(0,21125780,128,11715,11025),(1,21125780,128,11728,11036),(1,15828410,119,10572,9646)]):
            if not prev:status.append(0);continue
            V,R,G,T,P,A,H=cuts[sign]
            j=max(85*B-c-1,bisect_right(R,max(232274*c//B+E-M,(SIGNED if h==119 else PLAIN).test(c,w,C))),bisect_right(T,54100*c//B+D),
                  bisect_right(H,P.rate(7)*c//B+gaussian_extra(w,P)))
            if j>=30*N or c+j>=h*B:status.append(0);continue
            a=V[j]-36509*c//B
            b=G[j]-(177150*c+423590*v)//(7*B)
            d=A[j]-((7*FOR.rate(8)-FOR.lam)*c+FOR.lam*v)//(7*B)
            f=V[j]+dr.V0-2126100+((36509-dr.D)*j+N-1)//N-dr.D*c//B
            res=(-C if sign else C)%4
            if prev==2 and 100*(c+j)<top*B and 100*c<z*B and any(a>p and b>q and d>r and f>l for p,q,r,l in coherent(gcd(C,15015),res)):status.append(2)
            elif res==1 and min(a,b,d,f)>0:status.append(1)
            else:status.append(0)
        assert status[2]<=status[1]
        if any(status):out.append((C,w,*status))
    for k in [2,3,4]:
        a=[r for r in out if r[k]]
        print(k,len(a),sum(r[k]==1 for r in a),sum(r[k]==2 for r in a),len(set(r[1] for r in a)),min(r[0] for r in a),max(r[0] for r in a),sum(r[0]%3==0 for r in a))
    print('union',len(out),len(set(r[1] for r in out)),sum(bool(r[2] and r[3]) for r in out))
    table='C,w,difference,sum,sum_with_S\n'+''.join(','.join(map(str,r))+'\n'for r in out)
    print('csv',hashlib.sha256(table.encode()).hexdigest())
    if '--emit' in sys.argv:(here/'projected.csv.gz').write_bytes(gzip.compress(table.encode(),mtime=0))
if __name__=='__main__':main()
