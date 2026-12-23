"""Independent endpoint audit. Argument: new18/five. Run in this directory."""
import sys,csv,gzip,math
from pathlib import Path
from functools import cache
from fractions import Fraction as F
assert __debug__
sys.dont_write_bytecode=True
root=Path(sys.argv[1])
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
with open(Path(".")/'newremaining.csv') as f:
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
def run(name,sub,a,b):
    validate(name,load_files([Path(name+'.txt')]),sub,[(i,F(i,8),F(i+1,8),149) for i in range(a,b)],1024)
rest=[r for r in pairs if r not in nine+order]
tail=[(s,x,y) for s,x,y in rest if y>=500000]
mixed=[(s,x,y) for s,x,y in rest if 1<y<500000 and x>1 and x*y%3 and any(k!=6 for p,k,r in decompose(x))]
assert len(mixed)==21 and not set(mixed).intersection(tail)
run("tail",tail,1152,1190)
run("mixed",mixed,1152,1190)
left=[(s,x,y) for s,x,y in rest if y<500000 and x%729 and (s,x,y) not in mixed]
print("retained",len(left),sorted(set(y for s,x,y in left)))
print("mixed prime to three",len([1 for s,x,y in left if x>1 and y>1 and x*y%3]))
more=[(s,x,y) for s,x,y in left if x>1 and y>1]
mult=[(s,x,y) for s,x,y in more if len(decompose(x))>1]
high=[(s,x,y) for s,x,y in more if len(decompose(x))==1 and decompose(x)[0][1]!=6]
assert not set(mult).intersection(high)
run("multiple",mult,1152,1190)
run("higher",high,1152,1190)
for z in (left,[r for r in left if r not in mult],[r for r in left if r not in mult+high]):
    a=[r for r in z if r[1]>1 and r[2]>1]
    assert all(len(decompose(y))==1 for s,x,y in a)
    print("kept",len(z),"both",len(a),"A even",sum(r[0]=='A' for r in a),"max X",max(x for s,x,y in a))
    print("joint shapes",sorted(set(tuple(k for p,k,t in decompose(x)) for s,x,y in a)))
    print("joint Y",sorted(set(y for s,x,y in a)))
    print("joint away from 3",sum(y%3!=0 for s,x,y in a))
    print("joint max prime",max(p for s,x,y in a for p,k,r in decompose(x)))
