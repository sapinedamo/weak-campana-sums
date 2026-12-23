"""Independent domain counts for the continued-fraction and CPU tail runs."""
from math import gcd, isqrt
from pathlib import Path
from collections import Counter
import sys
assert __debug__
assert sys.argv[1:] in ([],["--uniform"])
uniform=bool(sys.argv[1:])
def lines(path):
    return Path(path).read_text().splitlines()
def row(rec):
    x=rec.split()
    assert len(x)%2==0
    return dict(zip(x[::2],map(int,x[1::2])))
def floorcube(z):
    l,h=0,1<<32
    while l+1<h:
        m=(l+h)//2
        if m**3<=z:l=m
        else:h=m
    return l
top=131072
mu=[1]*(top+1)
pr=[True]*(top+1)
for p in range(2,top+1):
    if not pr[p]:continue
    for j in range(p,top+1,p):
        pr[j]=False;mu[j]*=-1
    for j in range(p*p,top+1,p*p):
        mu[j]=0

def pairs(d,g,k):
    v=d//g
    delta=(1 if g==4 or v%4==0 else 2)*v
    ps=[p for p in [3,5,7,11,13,17,19,23] if v%p==0]
    labels=[None]*(k+1)
    for i in range(1,k+1):
        if mu[i] and gcd(i,v)==1 and (g==4 or i%2):
            labels[i]=(0 if g==4 else i%8,tuple(pow(i,(p-1)//2,p) for p in ps))
    total=0
    for j in range(1,k+1):
        if not labels[j]:continue
        counts=Counter(filter(None,labels[j::j]))
        for (a,u),size in counts.items():
            if g!=4 and v%2 and (a+v)%4:continue
            target=0 if g==4 else (a+delta)%8
            total+=mu[j]*size*counts[target,u]
    return total
def tail(d,g,H,K,f):
    # Sum over y first. The ranges in b are nested and their endpoints
    # only decrease. Count each residue modulo 36 by disjoint slices.
    v=d//g
    second=1 if g==4 or v%4==0 else 2
    cap=1<<H;last=cap+v-1
    t=floorcube(last//f)
    floor=K//f+1
    sf=bytearray([1])*(t+1)
    for j in range(2,isqrt(t)+1):
        q=j*j
        sf[q::q]=bytes(t//q)
    for p in range(2,d+1):
        if d%p==0:sf[p::p]=bytes(t//p)
    nums=[0,0]
    btot=sf.count(1,floor)
    ytot=0
    for index,pos in enumerate([0,second]):
        cache=[0]*36
        end=floor-1
        for y in range(isqrt(last//(f*floor**3)),0,-1):
            if gcd(v,y)!=1:continue
            bound=floorcube((cap+(pos-1)*v-1)//(f*y*y))
            if bound<floor:continue
            for c in range(36):
                cache[c]+=sf[end+1+(c-end-1)%36:bound+1:36].count(1)
                u=(f*c**3*y*y+(1-pos)*v)%36
                if g!=4:
                    if v%2 and u%4:continue
                    if v%2==0 and u%2==0:continue
                if g!=9 and v%3 and u%9 not in (0,v%9,-v%9):continue
                nums[index]+=cache[c]
            end=bound
            if index==1:
                lim=floorcube(last//(f*y*y))
                ytot+=sum(cache)+sf.count(1,bound+1,lim+1)
    # In these data no b at the lower threshold can put the term near zero.
    assert f*floor**3>2*v
    return btot,ytot,*nums
data={}
totals=[]
for group,path in ([('uniform','uniform_tail.log')] if uniform else [('initial','initial_tail.log'),('even','tail.log'),('odd',None)]):
    params=[tuple(map(int,r.split())) for r in lines(group+'.txt')]
    logs=[row(r) for r in lines(group+'.log')]
    tails=iter([row(r) for r in lines(path)] if path else [])
    C=E=R=T=0
    for (d,g,H,K),rec in zip(params,logs,strict=True):
        assert (d,g) not in data
        data[d,g]=H
        key={'d':d,'g':g,'H':H,'K':K}
        assert key.items()<=rec.items() and not rec['hits']
        n=pairs(d,g,K)
        assert n==rec['pairs']
        C+=n;E+=rec['cases'];R+=rec['convergents']
        nt=0
        if path:
            for f in ([1] if g==1 else [1,isqrt(g)]):
                t=next(tails)
                assert key.items()<=t.items() and t['f']==f and not t['hits']
                checks=tail(d,g,H,K,f)
                assert tuple(t[k] for k in ('b','y','first','other'))==checks
                nt+=sum(checks[2:])
        T+=nt
        print('row',d,g,n,rec['cases'],nt if path else '-')
    assert next(tails,None) is None
    totals.append((C,E,R,T))
    print(group,C,E,R,T)
caps={(int(r.split()[1]),int(r.split()[3])):int(r.split()[5]) for r in lines('bounds.log') if r.startswith('d ')}
assert ({q:64 for q,h in caps.items() if h<64} if uniform else caps)==data
assert set(caps)=={(d,g) for d in range(1,24) for g in [1,4,9] if not d%g}
assert lines('control.log')[0]=='HIT 24 1 1 1 5 1'
print('all',*(sum(x) for x in zip(*totals)))
print('Verified all coefficient-pair domains and both position counts of each CPU tail.')

if uniform:
    # The bounded pairs have already been tested at H>=64 in odd.log.
    small=[tuple(map(int,l.split())) for l in lines('odd64.txt')]
    big=[tuple(map(int,l.split())) for l in lines('odd.txt')]
    total=0
    for r,v,t in zip(small,big,map(row,lines('odd64.log')),strict=True):
        d,g,H,k=r
        assert r==(v[0],v[1],64,v[3]) and v[2]>=64
        assert {'d':d,'g':g,'H':H,'K':k,'f':1}.items()<=t.items() and not t['hits']
        assert tail(d,g,H,k,1)==tuple(t[j] for j in ('b','y','first','other'))
        total+=t['first']+t['other']
    print('odd steps at H=64, both tail counts verified',total)
