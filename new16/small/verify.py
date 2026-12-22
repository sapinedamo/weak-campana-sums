"""Exact bounds, representation ranges and exhaustive log checks for r=1,2,3."""
from pathlib import Path
from math import isqrt,prod
import re,sys
here=Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError('Assertions required')
# Table from R15, Corollary sf15:ratio, in millionths.
for B,b in zip([13450262,13272630,13172212,13061902,12801580,12457223,12229550],
        [2724727,2706964,2696922,2685891,2659859,2625424,2602656]):
    assert (13797008+B+9)//10==b
for k,v in zip([127236,22422,35874,44577,50532,54786,57930,72863],
               [12723,2242,3587,4457,5053,5478,5793,7286]):
    assert k//10==v
assert 6*7286>7*3587
print('R15 score, prices and ratio rounding passed')
groups=[1155,4199,667,1147,1763,2491,3599,4757,5767,7387,9797,11021,12317,127]
primes=[n for n in range(3,128,2) if all(n%j for j in range(2,isqrt(n)+1))]
assert prod(groups)==prod(primes)
assert 2**54-1+(2**50-1)*max(groups)<2**64
assert 2**21*3**12 < 2**48
assert 531441<=66431*8
assert (2**22)**5>2**106
assert 106+22<=128 and 104+2<128
assert 64*106*12723+7286*106*64<2**31
assert (2**51)**2<2**128
assert (2**22)**5<2**128
assert (2**22)**3<2**128
N=2**21
sieve=bytearray([1])*N
for p in primes:
    sieve[::p]=bytes(len(sieve[::p]))
for bits,expected in [(104,208760),(103,181692),(101,137597),(97,78724)]:
    count=sum(sieve[x] for x in range(1,N,2) if x**5<2**bits)
    assert count==expected
    print('odd small factors',bits,count)
assert N**5>=2**104
if '--bounds-only' in sys.argv: sys.exit()
pattern=re.compile(r'r 3 h (\d+) upper (\d+) A (\d) size (\d+) C (\d) size (\d+) stride 1 score (\d+) joined (\d+) tested (\d+) powerful (\d+) primitive (\d+)')
total=[]
for file,H,K in [('lower',90,94),('middle',94,99),('top',99,103)]:
    lines=(here/(file+'.log')).read_text().splitlines()
    assert len(lines)==5
    assert lines[0]==('Small factors 137597' if H==99 else 'Small factors 78724')
    rows=[]
    for n,line in enumerate(lines[1:]):
        row=tuple(map(int,pattern.fullmatch(line).groups()))
        h,k,i,x,j,y,s,a,t,p,q=row
        assert h==H and k==K and i==n and i+j==3
        assert s>=a>=t>=p>=q==0
        rows.append(row)
    assert [r[3] for r in rows]==[r[5] for r in reversed(rows)]
    total+=rows
    print(file,'tests by n',*[r[8] for r in rows], 'total',sum(r[8] for r in rows),'powerful',sum(r[9] for r in rows))
print('overall score joins tests powerful primitive',*[sum(r[i] for r in total) for i in range(6,11)])
from math import gcd
hits=[0]*12
seen=set()
def full(z,k):
    p=2
    while p**k<=z:
        if z%p==0:
            if z%p**k: return False
            while z%p==0: z//=p
        p+=1+(p>2)
        if k==2 and p%1024==1 and isqrt(z)**2==z: return True
    return z==1
def orders(z):
    p=2
    result=0
    while p**5<=z:
        if z%p==0:
            assert z%p**5==0
            result+=int(z%p**6==0)
            while z%p==0: z//=p
        p+=1+(p>2)
    assert z==1
    return result
for line in (here/'recover.log').read_text().splitlines():
    if not line.startswith('pair '): continue
    n,A,C,J,g,q=map(int,line.split()[1:])
    assert 2**90<=A<2**103 and C<A<6*C
    assert J==A-C and g==gcd(A,C) and g%q==0 and q>131
    assert (A,C) not in seen
    seen.add((A,C))
    assert orders(A)==n and orders(C)==3-n
    assert full(J,2)
    t=0 if A<2**94 else 1 if A<2**99 else 2
    hits[4*t+n]+=1
assert hits==[row[9] for row in total]
print('Recovered nonprimitive hits verified',len(seen))
for name,r,H,K,nf in [('two',2,103,105,181692),('one',1,105,106,208760)]:
    lines=(here/(name+'.log')).read_text().splitlines()
    assert len(lines)==r+2 and lines[0]==f'Small factors {nf}'
    rows=[]
    test=re.compile(pattern.pattern.replace('r 3 h',f'r {r} h'))
    for n,line in enumerate(lines[1:]):
        row=tuple(map(int,test.fullmatch(line).groups()))
        h,k,i,x,j,y,s,a,t,p,q=row
        assert (h,k,i,j)==(H,K,n,r-n)
        assert s>=a>=t>=p==q==0
        rows.append(row)
    assert [a[3] for a in rows]==[a[5] for a in reversed(rows)]
    print(name,'tests by n',*[a[8] for a in rows],'total',sum(a[8] for a in rows),'powerful',sum(a[9] for a in rows))
    total.extend(rows)
print('Grand totals for power tests, powerful differences and primitive hits',*[sum(a[i] for a in total) for i in [8,9,10]])
