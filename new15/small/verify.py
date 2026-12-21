"""Exact arithmetic for the R15 small-difference bounds and log checks."""
from math import gcd,isqrt,prod
from pathlib import Path
from price import F, lg, charge, extraK, s, row, real
from scalar import check_gamma
if not __debug__: raise RuntimeError('Run with assertions enabled')
check_gamma()

R=1-1/F('2.9999')+1/F('1.193')-1/F('2.760')
for e,lower in zip((6,7,8,9,10,100000),(2254,3600,4468,5060,5483,7274)):
    t=1-F(24,25)/(1-F(1,e*e))
    delta=2*F('1.018')/R*sum(t**j/j for j in range(1,7))
    assert delta>F(lower,100000)
    print('fixed profile',e,lower)
for t,w,B,top in [('6',F(25,24),'13.466','27.11437'),('5.82',1,'13.42926','27.07763'),('2.5',F(1,4),'12.751','26.39937'),('1.1',F(1,256),'12.072','25.72037')]:
    assert (F(t)-1)**2/(4*F(t))<=w
    assert F(B)+F('27.114362')-F('13.466')<F(top)
assert F('27.114362')-4*F('.416524523')*lg(5).lo<F('23.246')
assert F('.126446215')*(2*94-lg(6).hi)>F('23.246')
assert F('23.246')+F('.30')<F('24.437')
primes=[p for p in range(3,140,2)if all(p%j for j in range(3,isqrt(p)+1,2))]
mods=[1155,4199,667,1147,1763,2491,3599,4757,5767,7387,9797,11021,12317,127]
assert prod(mods)==prod(p for p in primes if p<=127)
assert len([p for p in primes if p<=127 and p%3==1])>=12
assert 2**50+2**48*max(mods)<2**64
N=2**20
seq=bytearray(b'\x01')*N
for p in [2]+primes:
    if p>127:break
    seq[::p]=bytes((N+p-1)//p)
i=0
while (i+1)**5<2**98:i+=1
assert sum(seq[1:i+1])==90557
print('pack and factor checks pass')
for line in Path('prices.log').read_text().splitlines()[1:]:
    import ast
    t,u,D,B,ceilings=line.split(' ',4)
    t,u,D,B=F(t),int(u),int(D),int(B)
    assert F(u,65536)>=(t-1)**2/(4*t)
    assert F(D,512*64*8192)-28+F(12000,693*16383)<F(B,10**6)
    assert row(t,B)==ast.literal_eval(ceilings)
assert (t,u,D,B)==(6,68267,11126436115,13450262)
order=sorted((charge(p,e),p,e) for p in primes for e in range(6,12))
assert [(p,e)for _,p,e in order[:3]]==[(5,6),(7,6),(3,7)]
assert charge(3,11)>charge(3,7)
assert lg(3).hi<F('1.585')
for h,upper,lower,sevens,eights in [('105',79,3,[3,5],[3,5]),('105.5',41,3,[3,5],[3]),('105.585',37,3,[3,5],[3]),('105.75',29,5,[3,5],[3]),('105.9',23,5,[3,5],[3]),('105.99',19,5,[3,5],[3])]:
    threshold=extraK+F(B,10**6)-s*(2*F(h)-lg(6).hi)
    assert charge(139,6)>threshold and charge(3,11)>threshold
    pairs=[(e,p)for e in range(6,10)for p in primes if charge(p,e)<threshold]
    assert pairs==[(6,p) for p in primes if lower<=p<=upper]+[(7,p) for p in sevens]+[(8,p) for p in eights]
    print('threshold',h, 'num',len(pairs))
units={i for i in range(25) if gcd(i,25)==1}
ban={1,6,11,12,16,21,23,24}
fifths={pow(i,5,25) for i in units}
assert fifths=={1,7,18,24}
assert {pow(i,-1,25) for i in ban}==ban
assert {len({(p*z)%25 for z in fifths}-ban) for p in units}=={2,3}
print('all inequalities checked')

def check_factor(x):
    y=x
    j=2
    fac=[]
    while j*j<=x:
        if isqrt(x)**2==x:
            fac.extend((q,2*e) for q,e in check_factor(isqrt(x)))
            x=1
            break
        if x%j==0:
            e=0
            while not x%j:
                e+=1
                x//=j
            fac.append((j,e))
        j+=1 if j==2 else 2
    if x>1:fac.append((x,1))
    assert prod(p**e for p,e in fac)==y
    return fac

def log_check():
    rows=Path('four.log').read_text().splitlines()
    assert rows[0]=='Small factors 90557' and len(rows)==6
    runs=[]
    for i,line in enumerate(rows[1:]):
        words=line.split()
        assert words[:8]==['r','4','h','90','upper','100','A',str(i)]
        assert words[10:12]==['C',str(4-i)] and words[14:16]==['stride','1']
        assert words[-2:]==['primitive','0']
        runs.append([int(words[k])for k in (9,13,17,19,21,23)])
    assert [x[0] for x in runs]==[x[1] for x in runs[::-1]]
    seen=[set() for i in runs]
    sizes=[]
    for line in Path('recover.log').read_text().splitlines():
        typ,*values=line.split()
        n,*t=map(int,values)
        if typ=='replay':
            assert n==len(sizes)
            sizes.append(t[0])
            assert len(seen[n])==t[2]==runs[n][-1]
        else:
            assert typ=='pair'
            a,c,d,g,p=t
            assert (a,c) not in seen[n]
            seen[n].add((a,c))
            assert a>c and d==a-c and g==gcd(a,c)>1 and g%p==0 and p>131
            A=check_factor(a)
            C=check_factor(c)
            D=check_factor(d)
            assert min(e for q,e in A+C)>=5
            assert (sum(e>5 for q,e in A),sum(e>5 for q,e in C))==(n,4-n)
            assert min(e for q,e in D)>=2
            print('hit',n,A,C,D)
    assert len(sizes)==5
    print('primary totals',list(map(sum,zip(*runs))))
    print('all logs verified')
if __name__=='__main__':
    import sys
    if '--bounds-only' not in sys.argv:log_check()
