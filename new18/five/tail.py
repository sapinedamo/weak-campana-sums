"""R18 signed square sieve. Reuse the R17 C++ engine, with smaller windows."""
import sys, math, gzip, csv, bisect, tempfile, subprocess, hashlib
sys.dont_write_bytecode=True
from refine import HERE, F, M, reverse, factors, profiles, charge, ell, endpoint
from tail_jobs import floorroot2
if not __debug__:raise RuntimeError('Enable assertions')

def rows(side,lo,hi,den=1):
    with gzip.open(HERE/'refined.csv.gz','rt') as f:
        r=csv.reader(f)
        next(r)
        for s,X,Y,m,n in r:
            if s==side and int(Y)==den and 2**lo<=int(X)*den<2**hi:
                assert den==1 or side=="C" or (side=="A" and den==729 and den%8==1)
                X,m=int(X),int(m)
                t=1
                for p,e in factors(X): t*=p**(e//5)
                assert m*t**5==X
                yield X,m,t

def bands(X,ea,profs,roots,den):
    fs=factors(X)
    D=max(F('.312415'),F(sum(reverse(p,e) for p,e in fs+factors(den)),1024*M))
    data=[]
    for s,q,c,a,o,t in profs:
        E=sum(charge(p,e,o,t) for p,e in fs)
        data.append((s,q,(a if ea else c)-F(E,1024),F(t[5]*ell(3),1024)))
    # Bounding endpoints of every eighth-bit-wide band.
    ends=[endpoint(F(i,8),D) for i in range(144*8,149*8+3)]
    windows=[]
    for (h,_,f),(_,z,_) in zip(ends,ends[1:]):
        i1=-(((F(ell(den),1024)-z)*256/5)//1)
        upper=roots[i1]+1
        pair=[]
        for three in [False,True]:
            L=max((s*h-V-f+(bonus if three else 0))/q for s,q,V,bonus in data)
            i0=(L*256/5)//1
            pair.append((roots[i0],upper) if i0<i1 else None)
        windows.append(pair)
    return windows

def jobs(side,lo,hi,profs,den):
    ea=side=='A'
    end=2**(20 if den==1 else 22)
    allowed=bytearray(b'\1')*end
    for step in [5]+[p*p for p in range(2,math.isqrt(end-1)+1)]:
        allowed[::step]=bytes(len(range(0,end,step)))
    thresholds=[floorroot2(j,8)+int(j%8!=0) for j in range(144*8,149*8+3)]
    assert thresholds[-1]**8>=2**1194
    roots={j:floorroot2(j,256) for j in range(256*16,256*29)}
    for X,m,t in rows(side,lo,hi,den):
        assert X*end**5>thresholds[-1]
        windows=bands(X,ea,profs,roots,den)
        for u in range(2 if ea else X%8,end,4 if ea else 8):
            A=X*u**5
            if A>=thresholds[-1]:break
            if A<thresholds[0] or not allowed[u] or math.gcd(u,X*den)>1: continue
            window=windows[bisect.bisect_right(thresholds,A)-1][int(u%3==0)]
            if window:
                v0,v1=window
                assert 0<min(m,t*u,v0,v1)<=max(m,t*u,v0,v1)<2**30
                yield f'{m} {t*u} {v0} {v1}\n'.encode()
def run(side,lo,hi,exe,den=1,profs=None):
    print(side,lo,hi,'factors',len(list(rows(side,lo,hi,den))),flush=True)
    h=hashlib.sha256()
    with tempfile.TemporaryFile() as f:
        for s in jobs(side,lo,hi,profiles() if profs is None else profs,den):h.update(s);f.write(s)
        print('windows SHA256',h.hexdigest(),flush=True)
        f.seek(0)
        subprocess.run([exe],stdin=f,check=True)
if __name__=='__main__': run(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),sys.argv[4],int(sys.argv[5]) if len(sys.argv)>5 else 1)
