"""Rebuild the odd seven-full projection (Python 3.10+, NumPy).
Run python replay.py [repository-root] with assertions enabled.
The prior CUDA outputs are checked as transcripts only.
"""
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run
import csv, gzip, hashlib, shutil, sys
from math import isqrt
if not __debug__: raise RuntimeError("Enable assertions")
root=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(__file__).resolve().parents[5]
sys.path.insert(0,str(root/'new14/seven'))
from core import F,I,ln,lg,fmt,row,gain
from forward import forward

def coefficients():
    L,a,b,w,v=map(F,'2.999 1.183 2.813 .545 .458'.split())
    assert 1<a<b/2<L/2<F(3,2)
    R=1-1/L+1/a-1/b
    lam=(1/a-1/b)/R
    Q=(F(1,2)+1/(2*a)-1/b-1/L)/R
    # Reciprocal-band scalar integral, only ratio two contributes.
    B=[(1/L,1/b,1),(1/b,1/a,2),(1/a,F(1),1)]
    def f(x): return x*ln(x) if x else I(0)
    val=I(0)
    for l,h,i in B:
        val+=F(i*i,2)*(f(h)-f(l)-f(h-l)-(h-l)*F('2.41509'))
        for r,t,j in B:
            if h<=r: val-=F(i*j,2)*(f(t-l)-f(r-l)-f(t-h)+f(r-h))
            val+=F(i*j,4)*(f(h+t)-f(h+r)-f(l+t)+f(l+r))
            val+=i*j*ln(2)*max(0,min(h,t/2)-max(l,r/2))
    D=4+8*val/(2*R*ln(2))+14*lam-8*Q
    def s(k):return 2*(gain(L,a,b,w,I(0),k)+gain(L,a,b,v,ln(2)/2,k))
    s4,s5=s(F(4)),s(F(5))
    print('Gaussian s4, s5-s4, lambda, D',fmt(s4),fmt(s5-s4),float(lam),fmt(D))
    assert s4.lo>F('1.08582') and (s5-s4).lo>F('.04114')
    assert lam<F('.42359') and D.hi<F('3.199')
    # Exclude y=1 on the two sides of A/C=4.
    assert F('2.237')**2>5 and F('2.059')**2>F('4.237')
    assert F('.08582')*85>F('3.199')+2*lg(F('4.059')).hi
    assert 7*lg(7).hi<20
    assert F('.05410')*83+F('.03469')*63>F('.480')+lg(4*F('4.237')**2).hi
    print('Analytic exclusion of y=1 verified at ratio 4.')
    sf,V=forward('1.134 .372 .2825 .138')
    assert sf>=F('.036509') and V<F('2.12610')
    s,K,U,M,J=row(7,'4.7 1.334 3.99 .414 .306 .374 .252')
    assert s.lo>F('1.232274') and M.hi<F('21.12578') and (M-U).hi<F('15.82841')

def factors(bits,expected):
    lo,hi=0,1<<((bits+4)//5)
    while lo+1<hi:
        m=(lo+hi)//2
        if m**5<1<<bits: lo=m
        else: hi=m
    sieve=bytearray([1])*(lo+1)
    for p in range(2,128):
        if all(p%t for t in range(2,isqrt(p)+1)):
            sieve[::p]=bytes(1+lo//p)
    assert sum(sieve)==expected
    print('Bits, possible smaller factors, maximum',bits,expected,sieve.rfind(b'\1'))

def replay(d):
    for folder in ['new14/seven','new14/sevenplus','new14/corner','new15/bottom']:
        shutil.copytree(root/folder,d/folder)
    (d/'new15/corner').mkdir()
    shutil.copy(root/'new15/corner/core.py',d/'new15/corner')
    def show(folder,*args):
        print(folder,*args,flush=True)
        c=run([sys.executable,*args],cwd=d/folder,check=True,stdout=-1,text=True)
        print(c.stdout,end='',flush=True)
        return c.stdout
    t=show('new14/seven','retune.py')
    for s in ['0 618443 129.29 119.85','1 618791 129.32 119.88','1 812231 121.32 108.93']:
        assert s in t
    for s,output in [('project','projection'),('refine','refined'),('coherent','coherent')]:
        p=Path('new14/sevenplus')/(output+'.csv.gz')
        (d/p).unlink()
        show('new14/sevenplus',s+'.py','--emit')
        assert gzip.decompress((d/p).read_bytes())==gzip.decompress((root/p).read_bytes())
    show('new14/corner','bounds.py')
    rec=show('new14/corner','recount.py')
    (d/'new14/corner/recount.log').write_text(rec)
    final=d/'new14/corner/final.csv.gz'
    final.unlink()
    show('new14/corner','final.py','--emit')
    show('new14/corner','check.py')
    raw=gzip.decompress(final.read_bytes())
    assert raw==gzip.decompress((root/'new15/seven/input.csv.gz').read_bytes())
    rows=[tuple(map(int,r))for r in list(csv.reader(raw.decode().splitlines()))[1:]]
    assert len({r[1] for r in rows})==850 and sum(bool(r[2] and r[3])for r in rows)==48603
    print('Next input matched, decompressed SHA-256',hashlib.sha256(raw).hexdigest())
    show('new15/bottom','build.py')
    show('new15/bottom','check.py')
    print('CPU projections and host domains replayed. No CUDA search rerun.')

if __name__=='__main__':
    coefficients()
    factors(98,90557)
    factors(128,5789596)
    with TemporaryDirectory() as td:
        replay(Path(td))
