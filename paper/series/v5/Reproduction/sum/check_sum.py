"""Check sums.py logs after regenerating grid.txt, count.txt and digest.txt."""
from pathlib import Path
from collections import Counter
from hashlib import sha256
from math import gcd,prod,isqrt
import sys
assert __debug__
def rough(n):
    t=bytearray([1])*n
    t[0]=t[1]=0
    for p in range(2,isqrt(n)+1):
        if t[p]: t[p*p::p]=b'\0'*len(range(p*p,n,p))
    count=t.count(1)
    ps=[p for p in range(2,128) if t[p]]
    t[:]=b'\1'*n
    for p in ps:t[::p]=b'\0'*len(range(0,n,p))
    b=n-1
    while b**5>=1<<126:b-=1
    return count,t.count(1,0,b+1),t.rfind(b'\1',0,b+1)
def trial(n):
    p=2
    while p*p<=n:
        e=0
        while n%p==0:
            n//=p
            e+=1
        if e==1:return False
        p+=1
    return n==1
control=sum(trial(x**4+11**7*z**6) for x in range(21,61,2) for z in (0,1,3,5))
n,rough_count,last=rough(38600001)
print('primes',n,'rough',rough_count,last,'control',control)
folder=Path(__file__).resolve().parent
home=folder if (folder/'grid.txt').is_file() else folder.parent/'sum'
rows=[list(map(int,l.split())) for l in (home/'grid.txt').read_text().splitlines()]
counts=[list(map(int,l.split())) for l in (home/'count.txt').read_text().splitlines()]
digests=[line.split() for line in (home/'digest.txt').read_text().splitlines()]
assert len(rows)==len(counts)==len(digests)==232
log=Path(sys.argv[1]) if len(sys.argv)>1 else (folder/'sums.log' if (folder/'sums.log').exists() else home.parent/'gpu'/'sums.log')
lines=[s.split() for s in log.read_text().splitlines() if s.strip()]
src=log.with_name('sums.py')
assert 'fallback=false' in lines[0]
normalized=src.read_bytes().replace(b'\r\n',b'\n')
assert lines[0][-2] in {sha256(v).hexdigest() for v in (normalized,normalized.replace(b'\n',b'\r\n'))}
assert lines[2][:4]==['primes',str(n),'cuda','2.0.0']
assert lines[3]==['rough',str(rough_count),str(last)]
assert lines[-1][:2]==['FINISHED','232']
boxes=[t for t in lines if t[0] in ('box','empty')]
assert len(boxes)==233 and boxes[0][1:6]==['11','0','20','4','80'] and int(boxes[0][7])==control
records=Counter()
seen=set()
for s in lines:
    if s[0]!='record':continue
    from sympy import factorint
    p,h,x,z=map(int,s[1:])
    assert gcd(x,z)>1 and (p,h,x,z) not in seen
    seen.add((p,h,x,z))
    assert any(P==p and H==h and xl<=x<X and zl<=z<Z for P,H,_,_,xl,X,zl,Z in rows)
    value=x**4+p**7*z**6
    f=factorint(value)
    assert min(f.values())>=2 and prod(q**e for q,e in f.items())==value
    records[p,h]+=1
summary=Counter()
for (p,h,i,j,x,X,z,Z),cnt,d,b in zip(rows,counts,digests,boxes[1:]):
    assert [p,h]==cnt[:2]==list(map(int,d[:2]))==list(map(int,b[1:3]))
    assert (X-1)**4+p**7*(Z-1)**6<1<<128
    assert (Z-1)**3<1<<64 and X<=1<<32
    if not cnt[4]:
        assert d[2]==b[0]=='empty'
        continue
    assert b[0]=='box' and cnt==list(map(int,b[1:6]))
    assert d[2]==b[8] and len(bytes.fromhex(b[9]))==32
    assert int(b[7])==records[p,h] and int(b[7])<=int(b[6])<=int(b[5])
    for i,val in enumerate(map(int,b[5:8])):summary[p,i]+=val
print('ordered bases and reported records verified')
for p in (11,19,23,31):print(p,*(summary[p,i] for i in range(3)))
print('total',*(sum(summary[p,i] for p in (11,19,23,31)) for i in range(3)))
