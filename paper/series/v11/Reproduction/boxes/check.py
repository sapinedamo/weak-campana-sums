"""Independent checks of GPU receipts and outward rounding. No CUDA required."""
from pathlib import Path
from hashlib import sha256
import sys
from decimal import Decimal as D, localcontext
import domains, four
if not __debug__:raise RuntimeError('enable assertions')
base=Path(__file__).resolve().parent
def read(name):return (base/name).read_text().splitlines()
def digest(name):return sha256((base/name).read_bytes()).hexdigest()
def check(name,keys):
    text=read(name+'.log')
    assert any(x.startswith('cuda ') and 'fallback=false '+digest('sweep.py') in x for x in text)
    assert any(x.startswith('domain code '+digest('domains.py' if name=='boxes' else 'four.py')) for x in text)
    assert any(x.startswith('primes 564163 ') and "'fallback': False" in x for x in text)
    assert 'rough 725731 6357353' in text
    jobs={};cnt={}
    for x in text:
        a=x.split()
        if a[0]=='domain' and a[1] in keys:
            key=a[1]
            assert key not in jobs
            i,j,k,n=map(int,a[2:6]);assert 0<n<=i*j and k>0 and len(a[6])==64
            jobs[key]=n
        if a[0]=='complete' and a[1] in keys:
            key=a[1]
            assert key not in cnt and len(a[7])==64
            n,m,h,w,f=map(int,a[2:7])
            assert n==jobs[key] and n*2>=m>=h>=w>=f==0
            cnt[key]=[n,m,h,w,f]
    assert set(cnt)==set(keys)
    ctrl=[x.split() for x in text if x.startswith('complete ctrl')]
    assert [int(x[5]) for x in ctrl]==[5370,3406,1281,683]+[1]*6
    print(name,len(cnt),'positions, sign tests, returned, powerful, primitive',*map(sum,zip(*cnt.values())))
    return cnt
results=check('boxes',['lower77']+[x[0] for x in domains.cases()])
results.update(check('four',['eight-low','eight-high','seven-00','seven-07','seven-50']))
assert len(results)==22
def low(s):return next(x.split()[:-1] for x in read(s) if x.startswith('complete lower77 '))
assert low('boxes.log')==low('lower-repeat.log')
print('all 22',*map(sum,zip(*results.values())))
# Independent numerical regression at 65 significant digits. The proof uses
# integer root enclosures in the domain generators, not a floating point sign.
with localcontext() as ctx:
    ctx.prec=65
    two=D(2);one=D(1);K=D(100000)/two.ln()
    def upper(g,lo,hi):
        assert lo-D('1e-45')<=hi<=lo+D('1.001'),(g,lo,hi)
    for g in range(776):
        p,w=four.cell(g)
        r=two**(-D(max(g-1,0))/8);x=two**(D(g+1)/8)
        upper(g,2*K*(1+2*r.sqrt()+2*((r*r+r).sqrt()+r.sqrt()).sqrt()).ln(),p)
        upper(g,2*K*(2*(x.sqrt()+(x+1).sqrt())).ln(),w)
    for g in sorted(set(range(162))|set(range(0,1552,2))):
        a,b,c,d=domains.real(g)
        z=two**(-D(g)/16);u=(1+z).sqrt()
        def term(x,y,l,e):return l*K*((x+y)**(D(e)/l*2 if l==6 else D(e)/l)+(x-y)**(D(e)/l*2 if l==6 else D(e)/l)).ln()
        upper(g,term(u,one,6,1),a)
        if g<=161:
            upper(g,term(u,z.sqrt(),6,1),b)
            upper(g,term(u,one,5,2),c)
            upper(g,term(one,(1-z).sqrt(),5,2),d)
    plan=four.plan()
    assert (len(plan),max(i for i,j in plan))==(3820,656)
    print('PASS integer enclosures against independent decimal evaluation')
