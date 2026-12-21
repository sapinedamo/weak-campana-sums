"""Verify the CUDA receipt, counters, control and all reported powerful outputs."""
from pathlib import Path
import ast, hashlib, json, math, sys
from math import gcd, isqrt
assert __debug__
def trial(n):
    j=2;ans=[]
    while j*j<=n:
        e=0
        while n%j==0:n//=j;e+=1
        if e:ans.append((j,e))
        j+=1
    if n>1:ans.append((n,1))
    return ans
def cubert(n):
    a,b=0,1<<((n.bit_length()+2)//3)
    while a+1<b:
        m=(a+b)//2
        if m**3<=n:a=m
        else:b=m
    return a
def decomposition(n):
    """For a reported positive, certify n = u^2 v^3 independently of the character tables."""
    assert 0<n<1<<104 and n%2
    for f in range(1,1<<21,2):
        if n%f:continue
        m=n//f
        if m%f:continue
        m//=f
        v=cubert(m)
        if v**3==m:return f,v
        if m%f:continue
        u=isqrt(m//f)
        if u*u*f==m:return u,f
    raise ArithmeticError('No powerful decomposition')
def ctrl():
    tot=ok=0
    for x in range(1,14,2):
        for q in [1,3,5]:
            a=32*q*x**4
            for c in range(1,501,2):
                if all(e>=2 for p,e in trial(a+c)):
                    tot+=1
                    ok+=a<c and gcd(a,c)==1
    assert (tot,ok)==(46,19)
def windows():
    rows=[line.split() for line in Path('domain.log').read_text().splitlines()[:-1]]
    independent=[line.split() for line in Path('independent.log').read_text().splitlines()[1:-1]]
    assert len(rows)==len(independent)==35
    for r,s in zip(rows,independent):
        assert r[1:6]==s
    return rows
def validate():
    data=Path('scan.log').read_text().splitlines()
    assert data[0].startswith('cuda ') and 'fallback=false' in data[0]
    assert hashlib.sha256(Path('scan.py').read_bytes()).hexdigest()==data[0].split()[-2]
    rec=json.loads(data[1].split(' ',2)[2].rsplit(' ',1)[0])
    assert rec['lo']==1 and rec['hi']==750000 and rec['backend']=='cuda' and rec['fallback']==False and rec['version']=='2.0.0'
    assert data[3].startswith('rough ') and data[4]=="b''"
    assert data[5].startswith('control 5250 ') and data[5].split()[3:5]==['46','19']
    print('control',data[5])
    w=windows()
    assert data[-1].startswith('COMPLETE 785 ') and len(data)==77
    tally={i:[0,0,0]for i in [785,792,800,808,816]}
    oriented=0
    for j,ref in enumerate(w):
        assert data[6+2*j].split()[:-1]==ref
        l=data[7+2*j]
        n,cn,num,pn,digest,z=l.split(' ',5)
        assert n=='records' and int(pn)==0 and int(cn)>=int(num) and len(digest)==64
        hits=ast.literal_eval(z.rsplit(' ',1)[0])
        assert len(hits)==int(num)
        i=int(ref[1])
        for x,q,c in hits:
            a=32*q*x**4
            assert ((c**8).bit_length()-1)==i
            assert gcd(a,c)>1
            oriented+=a<c
            g=gcd(x,c)
            u,v=decomposition(a+c)
            assert u*u*v**3==a+c
            print('output',i,x,q,c,a<c,g,u,v)
        bucket=max(k for k in tally if k<=i)
        for t,v in enumerate([ref[5],cn,num]):tally[bucket][t]+=int(v)
    print('i positions records powerful')
    for i,v in tally.items():print(i,*v)
    tot=list(map(sum,zip(*tally.values())))
    assert tot==list(map(int,data[-1].split()[2:5]))
    assert oriented==251 and tot==[69035641644,50618,256]
    print('total',*tot,'primitive',0,'oriented powerful',oriented)
if __name__=='__main__':
    ctrl()
    print('Control by trial division passed.')
    if '--cpu' in sys.argv:print('CPU windows',len(windows()))
    else:validate()
