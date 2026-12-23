"""Independent checks of strict endpoints, factor enumeration and log counts."""
import hashlib,math,re
from pathlib import Path
from array import array
if not __debug__:raise RuntimeError('run with assertions')
base=Path(__file__).resolve().parent
lines=(base/'factors.log').read_text().splitlines()
assert hashlib.sha256((base/'factors.py').read_bytes()).hexdigest()==lines[0].split()[-2]
assert 'fallback=false' in lines[0] and 'controls-passed' in lines[6]
R=[l.split() for l in lines if l.startswith('row ')]
def slow(n):
    for p in range(3,math.isqrt(n)+1,2):
        if n%p==0:
            if n%(p*p):return False
            while n%p==0:n//=p
    return n==1
def digest(v):return hashlib.sha256(repr(sorted(v)).encode()).hexdigest()
for j in (0,1):
    a=[(x,y) for x in range(2,801,4) for y in range(1,120,2)
       if (x**4<y**6)==j and slow(x*x+y**3) and slow(abs(x*x-y**3))]
    assert R[j][1:9]==['4','800','119',str(j),'200','60','12000',str(len(a))]
    assert R[j][10]==digest(a)
seen=set()
counts={};L=0
for row in R[2:]:
    m,X,Y,f,A,B,P,H,J=map(int,row[1:10])
    assert m%4==0 and (f,m) not in seen and not J
    seen.add((f,m))
    u,v=(8600,8800) if f else ({4:9844,8:9306,12:9113}[m],)*2
    assert X**400 < 2**u <= (X+1)**400 and Y**600 < 2**v <= (Y+1)**600
    d=2**(m//4)
    assert A==X//d-X//(2*d) and B==Y-Y//2 and A*B==P and 0<=H<=P
    assert re.fullmatch('[a-f0-9]{64}',row[10])
    if H==0:assert row[10]==digest([])
    L=max(L,X*X+Y**3)
    k='reverse' if f else str(m)
    a,b=counts.get(k,(0,0));counts[k]=(a+P,b+H)
assert seen=={(1,m) for m in range(4,85,4)}|{(0,m) for m in [4,8,12]}
assert L==int(lines[2].split()[1])<2**51
d=hashlib.sha256()
n=0;b=1
while b**3<=L:
    k=math.isqrt(L//b**3)
    for i in range(1,k+1,200000):
        seq=array('Q',(a*a*b*b*b for a in range(i,min(i+200000,k+1),2)))
        n+=len(seq);d.update(seq)
    b+=2
assert n==int(lines[2].split()[2])<2**27
assert lines[3].split()[:3]==['insert-and-lookup',str(n),d.hexdigest()]
s,t=[sum(a) for a in zip(*counts.values())]
assert lines[-1].split()[:4]==['COMPLETE',str(s),str(t),'0']
print('Endpoints, factor stream and controls match.',L,n)
for k,(a,b) in counts.items():print(k,a,b)
print('Positions, joint memberships, primitive as reported',s,t,0)
def powerful(n):
    p=3
    while p**3<=n:
        e=0
        while n%p==0:n//=p;e+=1
        if e==1:return False
        p+=2
    return math.isqrt(n)**2==n
pairs={k:[] for k in seen}
for line in lines:
    if line.startswith("pair "):
        m,f,x,y=map(int,line.split()[1:])
        assert x>0 and y>0 and (x&-x)==1<<(m//4) and y%2==1
        assert (x*x<y**3)==bool(f)
        assert powerful(x*x+y**3) and powerful(abs(x*x-y**3))
        assert math.gcd(x,y)>1
        pairs[f,m].append((x,y))
for row in R[2:]:
    m,X,Y,f,A,B,P,H,J=map(int,row[1:10])
    ps=pairs[f,m]
    assert len(ps)==len(set(ps))==H and row[10]==digest(ps)
    assert all(x<=X and y<=Y for x,y in ps)
print('Both factors and nontrivial gcd independently verified for',sum(map(len,pairs.values())),'pairs')
