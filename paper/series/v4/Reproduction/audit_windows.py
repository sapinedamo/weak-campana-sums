"""Validate outer windows by checking integer powers, with independent prime decomposition.
Usage: python3 -B audit_windows.py path/to/new18/five output upper local
The arguments are the R18 input directory and three staging directories.
"""
import sys,csv,gzip,math
from pathlib import Path
from functools import cache
from fractions import Fraction as F
assert __debug__
sys.dont_write_bytecode=True
root,output,upper=map(Path,sys.argv[1:4])
sys.path.insert(0,str(root))
from refine import profiles
pfs=profiles()
def lg(n):
    return (n**1024).bit_length()-1
@cache
def decompose(x):
    p=3
    a=[]
    while x>1:
        assert p**5<=x
        k=0
        while x%p==0:
            x//=p
            k+=1
        if k:a.append((p,k,lg(p)))
        p+=2
    return a
@cache
def real(j):
    def pow_up(k,r):
        # A floating proposal is validated for the directed powers by integer comparisons.
        m=10**12
        t=math.ceil(m*2**(-k/r))
        while (t**r<<k)<m**r:t+=1
        while ((t-1)**r<<k)>=m**r:t-=1
        return F(t,m)
    return math.ceil((2+F(6000,693)*(pow_up(j,100)/12+pow_up(j+200,300)))*10**6)
def load_files(files):
    data={}
    for f in files:
        for r in f.read_text().splitlines():
            s,k,l,t,*z=r.split()
            key=s,int(k),int(l),int(t)
            assert key not in data and len(z)==4
            data[key]=tuple(map(int,z))
    return data
def valid(x,t,u):
    return (x*(u-1)**5)**t.denominator<1<<t.numerator<=(x*u**5)**t.denominator
def validate(label,source,selected,cuts,mult):
    n=len(source)
    omitted=0
    for s,x,y in selected:
        a,b=decompose(x),decompose(y)
        rev=sum((72873 if k%p==0 else [0,22425,35878,44583,50539,54793][min(k-5,5)])*k*lp for p,k,lp in a+b)
        bonus=F(885,1000)*max(0,F(rev,1024*10**6)-F(312415,10**6))
        def d(h):return F(16217,1000)+F(2299,10000)*(h-F(14406,100))+bonus
        E=[]
        for sig,q,Vc,Va,o,t in pfs:
            ch=sum((t[k] if p==3 else o[k] if k%p else k*o[200000])*lp for p,k,lp in a)
            E.append((sig,q,F(ch,1024)-(Vc if s=='C' else Va)))
        ly=F(lg(y),1024)
        for i,h0,h1,D in cuts:
            f=real(math.floor(100*d(h0)))
            lo=max((sig*h0+e-f)/q for sig,q,e in E)
            if D is not None:lo=max(lo,h0-D-ly-F(1,1024))
            hi=h1-d(h1)-ly
            k0=math.floor(lo*mult/5);k1=math.ceil(hi*mult/5)
            v=source.pop((s,x,y,i),None)
            if v is None:
                omitted+=1
                if lo>=hi:continue
                u=math.ceil((2**float(h0)/x)**.2)
                assert any(valid(x,h0,t) and valid(x,h1,t) for t in (u-1,u,u+1))
                continue
            u0,u1,v0,v1=v
            assert valid(x,h0,u0) and valid(x,h1,u1)
            assert v0**mult<=1<<k0<(v0+1)**mult
            assert (v1-1)**mult<=1<<k1<v1**mult
    assert not source
    print(label,'pairs',len(selected),'slices',len(cuts),'matched',n,'omitted',omitted,flush=True)
with gzip.open(root/'remaining.csv.gz','rt') as f:
    r=csv.reader(f);next(r)
    rows=[(s,int(x),int(y)) for s,x,y,*_ in r]
assert len(rows)==len(set(rows))==3190
p3=[r for r in rows if r[1]*r[2]%3]
p5=[r for r in rows if r[1]%3 and (r[1]*r[2])%5 and pow(r[1]*pow(r[2],-1,25),4,25)==1]
g=[(i,144+F(i,8),144+F(i+1,8),None) for i in range(42)]
validate('three',load_files([output/'windows3.txt']),p3,g,256)
validate('five',load_files([output/'windows.txt']),p5,g[:34],256)
z=[0,50,100,150,180,190,195,200,212]
cs=[150]*4+[F(k,10000) for k in (202452,191421,186963,183136)]
cuts=[(k,149+F(k,1000),149+F(l,1000),c) for k,l,c in zip(z,z[1:],cs)]
validate('upper',load_files([upper/(b+'.txt') for b in ('base','lower','middle','top')]),rows,cuts,1024)
with open(Path(sys.argv[4])/'newremaining.csv') as f:
    z=csv.reader(f);next(z)
    pairs=[(s,int(x),int(y)) for s,x,y,*_ in z]
assert len(pairs)==len(set(pairs))==2566
V=[936962,744287,636586,659967,864228,634831,565890,869835,702451]
pfs=[(s,q,v,a,o,t) for v,(s,q,c,a,o,t) in zip(V,pfs)]
nine=[r for r in pairs if r[1]%729==0 and r[2]!=1]
order=[r for r in pairs if r[1]%19683==0 and r[2]==1]
assert len(nine)==9 and len(order)==13
assert (len([r for r in order if r[0]=='C']),len([r for r in nine if r[0]=='C']))==(11,9)
assert all((x%3**9==0 and y==1)==((s,x,y) in order) for s,x,y in pairs)
assert all(x%3**9 for s,x,y in nine)
validate('nine',load_files([upper/'nine.txt']),nine,g,256)
validate('order',load_files([upper/'order.txt']),order,g,256)
