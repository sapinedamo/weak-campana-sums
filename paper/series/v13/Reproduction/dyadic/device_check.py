"""Compare input streams, validate tile counts and summarize the new runs."""
from pathlib import Path
from hashlib import sha256
import re
d=Path(__file__).resolve().parent
if not __debug__:raise RuntimeError("assertions required")
def sha(s):return sha256((d/(s+'.py')).read_bytes()).hexdigest()
def read(s):
    lines=(d/(s+'.log')).read_text().splitlines()
    assert 'fallback=false' in lines[0] and lines[0].split()[-2]==sha('early')
    assert any('primes 564163' in l and "'backend': 'cuda'" in l and "'fallback': False" in l for l in lines)
    a=[l.split() for l in lines if l.startswith('complete ')]
    assert [r[1] for r in a[:3]]==['ctrl0','ctrl1','ctrl2']
    assert [int(r[5]) for r in a[:3]]==[8650,7757,5554]
    assert [r[1] for r in a[3:9]]==['big']*6 and all(r[6]=='1' for r in a[3:9])
    if s=='short':
        assert any(l.startswith('source '+sha('short')) for l in lines)
        h={l.split()[0]:l.split() for l in (d.parent/'history/e1_inputs.log').read_text().splitlines()[1:-1]}
        tags=[]
        for l in lines:
            if l.startswith('stream '):
                k,t,x,y,z,v,_=l.split()
                assert [x,y,z,v]==h[t][1:4]+[h[t][-1]]
                tags.append(t)
        assert tags==['12-1','12-4']
    b=[l.split() for l in lines if l.startswith('domain ')][9:]
    assert len(a)==len(b)+9
    res={}
    for p,q in zip(b,a[9:]):
        tag=p[1]
        assert p[1]==q[1] and tag not in res
        sign,n,m,area=map(int,p[2:6])
        assert sign==(0 if tag=='early-nine' else 2)
        assert area==n*m==int(q[2])
        assert 0<=int(q[5])<=int(q[4])<=int(q[3])<=(2 if sign==0 else 1)*area and q[6]=='0'
        assert all(re.fullmatch('[0-9a-f]{64}',v) for v in [*p[6:8],*q[7:9]])
        res[tag]=n,m,area,int(q[5])
        print(tag,*res[tag],'primitive 0')
    assert lines[-1].split()[:2]==['FINISHED',str(sum(r[2] for r in res.values()))]
    return res
e=read('early')
assert e['early-nine'][:2]==(2654187,10122)
assert list(e)[1:]==['even-4','even-5','even-6','even-8','even-12']
assert sum(r[0] for k,r in e.items() if k!='early-nine' and r[1]==2683)==19821179
a=read('short')
assert list(a)==['12-1','12-4']
assert a['12-1'][:2]==(487826,555287) and a['12-4'][:2]==(352478,720081)
print('All input counts and transcript checks passed.')
from math import isqrt,gcd
from array import array
z=(d/'fifth.log').read_text().splitlines()
assert z[0].split()[-2]==sha('early') and 'fallback=false' in z[0]
assert [r.split()[1] for r in z if r.startswith('source ')]==[sha('fifth')]
L=794672
assert L**5<2**98<=(L+1)**5
D=set()
b=1
while b**3<L:
    for u in range(1,isqrt((L-1)//b**3)+1):
        n=b**3*u*u
        while n<L:
            D.add(n)
            n*=5
    b+=1
t=sum(L-r for r in D)
p=next(r.split() for r in z if r.startswith('parameters '))
assert list(map(int,p[1:4]))==[L,len(D),t] and p[4]==sha256(array('I',sorted(D))).hexdigest()
# Count bases not sharing a prime through 131 by inclusion-exclusion.
small=[p for p in range(2,132) if all(p%a for a in range(2,isqrt(p)+1))]
assert len(small)==32
def cop(n):
    f=[1]
    for p in small:
        if n%p==0:f+=[-p*i for i in f]
    return sum((1 if i>0 else -1)*((L-n)//abs(i)) for i in f)
count=sum(cop(n) for n in D)
hits=[tuple(map(int,r.split()[1:])) for r in z if r.startswith('pair ')]
assert z[-1].startswith('COMPLETE ')
total,admitted,replies,H,bad=map(int,z[-1].split()[1:6])
assert t==total and admitted==count and bad==0 and H==len(set(hits))==len(hits)<=replies<=count
for x,y in hits:
    assert 1<=y<x<=L and x-y in D and gcd(x,y)>1
print('Fifth powers',len(D),t,count,replies,H,bad)
identities={(133563,89042):(44521,211**11),(146248,113487):(181,181**6*1169341**2),(580326,96721):(96721,5**2*311**11)}
assert {p:(gcd(*p),p[0]**5-p[1]**5) for p in hits}==identities
print("All three identities checked by integer powers.")
