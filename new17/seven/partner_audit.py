"""Independent generation of the 66 lower-search packets.

This imports the scalar inequalities from R15, not domain.py.  It builds W by
adding prime powers to a dictionary, inverts each decreasing bound separately
and hashes a direct enumeration of the admissible congruence classes.
"""
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from functools import lru_cache
from hashlib import sha256
from math import gcd, isqrt
from pathlib import Path
from struct import pack
import csv
import gzip
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT/'new15/seven'))
from projection import makecuts, extra, ternary

N = 128
CAP = 3500000
if not __debug__:
    raise RuntimeError("Assertions must be enabled")


def price(p, e):
    if p == 3:
        return {5:1400000,6:2521000,7:2378000,8:2701000,9:3383000,
                10:3294000,11:3588000}.get(e,4000000)
    rates = {5:63130,6:91090,7:107140,8:117510,9:124660}
    unit = rates.get(e,129850) if e % p else 156560
    return e * unit * ((p ** 1024).bit_length()-1) // 1024


def products():
    # At and beyond 4096 each ordinary fifth-order price exceeds the budget.
    assert 315650 * 12 > CAP
    factors = {1:(0, ())}
    for p in range(3,4096,2):
        if any(p % k == 0 for k in range(3,isqrt(p)+1,2)):
            continue
        new = {}
        e = 5
        while (q := p**e) < 2**118:
            c = price(p,e)
            if c < CAP:
                for w,(cost, record) in factors.items():
                    if w*q < 2**118 and c+cost < CAP:
                        assert w*q not in new
                        new[w*q] = (cost+c,record+((p,e),))
            e += 1
        factors.update(new)
    for w, (c,rec) in factors.items():
        assert c == sum(price(p,e) for p,e in rec)
    return [(c,w,41140*((w**1024).bit_length()-1)//1024)
            for w,(c,_) in sorted(factors.items(),key=lambda r:r[1])]


@lru_cache(None)
def bound(n):
    t = (1 << n)-1
    for _ in range(7):
        t = isqrt(t)
    assert t**128 < 1<<n <= (t+1)**128
    return t


def first(n,w):
    # Verify the minimal integer by inequalities, after an approximate seed.
    t = bound(n)
    x = int((t/w)**0.25)
    while w*x**4 <= t:
        x += 1
    while w*(x-1)**4 > t:
        x -= 1
    assert w*(x-1)**4 <= t < w*x**4
    return x


@lru_cache(None)
def cutoff(i, flag):
    # J[k] includes the moved slope, so restore it for profile I.
    def margin(k):
        return J[k] - (363439*(i+k)//1280) - 189000*flag
    a,b = -1,len(J)
    while b > a+1:
        m = (a+b)//2
        if margin(m) > 0:
            a = m
        else:
            b = m
    assert a<0 or margin(a)>0
    assert b==len(J) or margin(b)<=0
    return b


@lru_cache(None)
def residues(c,w,M):
    # For p=3 and optionally 5, no first order of J, squarefull
    # factor in the base, or common prime with C*W is permitted.
    r = []
    for x in range(M):
        if x%2 == 0:
            continue
        for p in ((3,5) if M==450 else (3,)):
            if x%(p*p)==0 or gcd(gcd(x,c*w),p)>1:
                break
            if gcd(w*x**4-c,p*p)==p:
                break
        else:
            r.append(x)
    return r


def main():
    global J
    pfile = HERE.parent/'lower'/'packets.log'
    target = {int(k):(int(m),int(n),int(r),digest) for k,m,n,r,digest in
              (line.split() for line in pfile.read_text().splitlines())}
    assert len(target)==66
    raw = gzip.decompress((ROOT/'new15/corner/final.csv.gz').read_bytes())
    assert sha256(raw).hexdigest()=='3c1346e224d848d1f206f542fb47a28ba39c7eeba00636fa73204be93f6795cd'
    Wlist = products()
    assert Wlist[0]==(0,1,0)
    V,R,G,T = makecuts(0)
    IV = [-v for v in V]
    IG = [-g for g in G]
    assert IV==sorted(IV) and IG==sorted(IG)
    J = [v-21841+(36509*k+127)//128 for k,v in enumerate(V)]
    assert max(b-a for a,b in zip(J,J[1:])) < 363439//1280
    hA = 255*N//2
    hW = (11715*N+99)//100
    cap = {False:446765158185150055548452779926009013,
           True:148197044781522153427263780050647796}
    for key,k in [(False,118427),(True,116835)]:
        assert (cap[key]-1)**1000 < 1<<k <= cap[key]**1000
    histories = defaultdict(sha256)
    positions = Counter()
    nrows = Counter()
    bases = defaultdict(set)
    tags = Counter()
    budget_max = runs = eligible = largest_count = 0
    for row in list(csv.reader(raw.decode().splitlines()))[1:]:
        C,w,old,*_ = map(int,row)
        if not old or C < 1<<93 or C >= cap[C%3==0]:
            continue
        eligible += 1
        i = (C**N).bit_length()-1
        v = (w**N).bit_length()-1
        E,D = extra(w)
        if C%3==0 and w%3:
            E += ternary(7)
        j = max(bisect_right(R,232274*i//N+E-21125780),
                bisect_right(T,54100*i//N+D), (54953*i-1560274*N)//1000000)
        if j >= len(V):
            continue
        P = 36509*i//N
        Q = (177150*i+423590*v)//(7*N)
        budget = V[j]-P
        budget_max = max(budget_max,budget)
        assert budget < CAP
        for cost,W,g in Wlist:
            if cost >= budget:
                break
            if W>1 and (old==1 or 100*i>=11025*N):
                continue
            if (W-C)%4 or gcd(C,W)!=1:
                continue
            k = min(bisect_left(IV,-P-cost),bisect_left(IG,-Q-g),
                    (hW if W>1 else hA)-i)
            k3 = k
            if W==1:
                k3 = min(k,cutoff(i,1))
                k = min(k,cutoff(i,0))
            if j>=k:
                continue
            b = (C.bit_length()-1) + (200 if W>1 else 100 if w>1 else 0)
            M = 18 if W>1 else 450
            L = first(i+j,W)
            H = first(min(i+k+1,hA),W)
            H3 = first(min(i+k3+1,hA),W) if k3>j else 0
            if L>=H:
                continue
            assert W*L**4>C and W*(H-1)**4<1<<128 and H+M*256<1<<32
            runs += 1
            prefix = C.to_bytes(16,'little')+W.to_bytes(16,'little')
            for r in residues(C%M,W%M,M):
                end = H if r%3 else H3
                x = r + M*((L-r+M-1)//M)
                if x >= end:
                    continue
                assert L<=x<L+M and x%2==1
                count = 1 + (end-1-x)//M
                assert x+M*(count-1)<end<=x+M*count
                largest_count = max(largest_count,count)
                histories[b].update(prefix+pack('<II',x,end))
                positions[b] += count
                nrows[b] += 1
                bases[b].add(C)
                tags[2 if W>1 else 1 if w>1 else 0] += count
    assert target.keys()==histories.keys()
    print('R15 input rows passing size and sign',eligible)
    print('W list',len(Wlist),'maximum budget',budget_max,'intervals',runs)
    print('largest progression',largest_count)
    for b in sorted(target):
        payload = (18 if b>=293 else 450,nrows[b],positions[b],histories[b].hexdigest())
        print(b,*payload,'distinct inputs',len(bases[b]))
        assert payload == target[b], (b,payload,target[b])
        if b<193:
            assert 28*len(bases[b]) <= 65535
            assert 138796*len(bases[b]) < 1<<32
    print('all packets match',len(target),'progressions',sum(nrows.values()),'positions',sum(positions.values()))
    print('pure, higher C, higher A',tags[0],tags[1],tags[2])
    print('largest pure table',max(len(bases[k])for k in bases if k<193))


if __name__=='__main__':
    main()
