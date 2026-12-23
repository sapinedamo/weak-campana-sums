#!/usr/bin/env python3
"""Invariants for the archived (2,4,7) difference search. Python 3.9+.

No imports from the search software. No generation of partner intervals,
no testing of search positions and no device calls. Run from repository root.
"""
from ast import literal_eval
from csv import DictReader
from functools import lru_cache
from hashlib import sha256
from math import gcd, isqrt
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("run with Python assertions enabled")
ROOT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path.cwd()
U32, U64, U128 = (2**k for k in (32, 64, 128))
PRIMES = [p for p in range(2, 128) if all(p % d for d in range(2, isqrt(p)+1))]
LARGE = [p for p in PRIMES if p >= 7]


def transcript():
    lower = ROOT / 'new17/lower'
    ids = {}
    packets = {}
    for row in (lower/'packets.log').read_text().splitlines():
        tag, step, n, count, h = row.split()
        tag = int(tag)
        assert tag not in packets
        packets[tag] = (int(step), int(n), int(count), h)
    independent = (ROOT/'new17/seven/partner_audit.log').read_text().splitlines()
    assert 'largest progression 2231679' in independent
    for s in independent:
        fields = s.split()
        if fields[5:7] == ['distinct', 'inputs']:
            tag = int(fields[0])
            assert tag not in ids
            assert packets[tag] == (*map(int,fields[1:4]), fields[4])
            ids[tag] = int(fields[7])
    pure, largerC, largerA = (set(range(93,119)), set(range(193,215)), set(range(293,311)))
    assert set(ids) == set(packets) == pure | largerC | largerA
    assert max(ids.values()) == max(ids[tag] for tag in pure) == 1524
    assert sum(t[2] for t in packets.values()) < 2**42
    assert max(t[1] for t in packets.values()) < 2**32
    table = {}
    with (ROOT/'data/search_247_R17.csv').open() as fp:
        for row in DictReader(fp):
            tag = int(row['floor_log2_C']) + {'pure':0,'higher_C':100,'higher_A':200}[row['family']]
            assert tag not in table
            assert packets[tag] == (int(row['stride']),int(row['progressions']),
                                    int(row['positions']),row['domain_sha256'])
            table[tag] = row
    assert set(table) == set(packets)
    expected_sources = {'fast':'f6c5b04713e70e9770da05663eac6875dbb6297445c4de2e4acb3082c2a4bc1f',
                        'scan':'ae9b32fdae2ec58cade5c5ea875a7264d0373a129cc4a951383d16e3b799395f',
                        'domain':'2bc02e2aa72b76638dd903e8441689612726f52d44f26f18deba8c704c593c30'}
    for name, digest in expected_sources.items():
        assert sha256((lower/(name+'.py')).read_bytes()).hexdigest() == digest
    orders = {2: PRIMES[::-1][:24], 3: [p for p in PRIMES[::-1] if p%3 == 1][:14]}
    for name, prog, wanted in [('pure', 'fast', pure), ('special','scan',largerA|largerC)]:
        lines = (lower/(name+'.log')).read_text().splitlines()
        assert expected_sources[prog] in lines[0] and 'fallback=false' in lines[0]
        assert expected_sources['domain'] in lines[5]
        assert literal_eval(lines[1].split(' ',1)[1]) == orders
        assert lines[2] == 'rough 5789596 50859007'
        assert lines[-1].startswith('FINISHED ')
        dom, queues, results = set(), set(), set()
        for s in lines:
            fields = s.split()
            if fields[0] not in ('domain','sieve','COMPLETE'):
                continue
            tag = int(fields[1])
            if tag == 0:
                continue
            assert tag in wanted
            step,n,count,h = packets[tag]
            assert step == (18 if tag in largerA else 450)
            row = table[tag]
            if fields[0] == 'domain':
                assert tag not in dom and fields[2:6] == list(map(str,(step,n,count,h)))
                dom.add(tag)
            elif fields[0] == 'sieve':
                assert tag not in queues and fields[2:4] == [row['queue_plain'],row['queue_strip']]
                assert 0 < sum(map(int,fields[2:4])) <= count
                queues.add(tag)
            else:
                assert tag not in results and fields[2:4] == list(map(str,(step,count)))
                assert fields[4:8] == [row[k] for k in ('returned','powerful','primitive','returned_sha256')]
                assert 0 == int(row['primitive']) <= int(row['powerful']) <= int(row['returned']) < 2000000
                results.add(tag)
        assert dom == results == wanted
        assert queues == (pure if prog == 'fast' else set())
    totals = tuple(sum(int(r[k]) for r in table.values()) for k in
                   ['progressions','positions','queue_plain','queue_strip','returned','powerful','primitive'])
    assert totals == (4903870,3297710960676,1205843706681,66542591076,1004728,82,0)
    print("archives:",len(table),"packet groups, totals",totals)
    return orders


def geometry():
    # With H <= F(16320,W), W >= 1, even the last padded lane is 32-bit.
    assert (U32-1-256*450)**512 >= 2**16320
    assert (127**2-1)**2 < U32
    assert len(LARGE) == 28 and sum(p*p for p in LARGE) == 138796
    assert 1524*28 < 2**16 and 1524*138796 < U32
    for n in (2**27, 2**28):
        # N is the number of padded slots. All slot IDs are zero-based.
        N = n + 255*200000
        assert N < U32 and N//256 < 2**28 and N+255 < U32
        assert 2231679+255 < U32 and 2231679 < n
    # Every word in the last padded block. Truncation depends only on the
    # number of true lanes there, not on owner or any modular arithmetic.
    for left in range(1,257):
        lanes = []
        for word in range(8):
            i = 32*word
            if i >= left:
                continue
            k = left-i
            mask = U32-1 if k >= 32 else (1<<k)-1
            lanes.extend(i+j for j in range(32) if (mask>>j)&1)
        assert lanes == list(range(left))
    # The device maps (block,word,bit) to slot=(8*block+word)*32+bit.
    # For any owner the subtraction of 256*base commutes with this coding.
    for block in (0,1,(2**27+255*200000)//256-1):
        for base in (0,block):
            for t in range(256):
                w,j = divmod(t,32)
                slot = (8*block+w)*32+j
                assert slot < U32 and slot//256 == block
                assert slot-256*base == 256*(block-base)+t
    # For every pair of disjoint lengths fitting a 32-bit word the
    # opposite-end reservations do not intersect. Larger batches follow by
    # prefix addition, because the two masks at each word are disjoint.
    for front in range(33):
        for back in range(33-front):
            slots = [i if i<front else 31-(i-front) for i in range(front+back)]
            assert len(set(slots)) == front+back
            assert set(slots) == set(range(front)) | set(range(32-back,32))
    print("geometry: 256 tail lengths, 561 queue splits, padded limits",
          2**27+255*200000,2**28+255*200000)


def mask_classes():
    # The 32 offsets are translations of all residues modulo p^2.
    # For a fixed t the only distinctions on c are equality with v,
    # congruence with v modulo p, and divisibility by p.
    residues = tests = 0
    for p in LARGE:
        m = p*p
        assert gcd(450,m) == 1
        for t in range(m):
            residues += 1
            u = t*t % m
            v = u*u % m
            assert v == pow(t,4,m)
            representatives = {v, (v+p)%m, 0, p, 1, 2}
            signatures = set()
            for c in representatives:
                same = v == c
                signatures.add((same,v%p == c%p,c%p == 0))
                live = bool(t and (c%p or t%p) and (same or v%p != c%p))
                delta = t**4-c
                expected = t % m != 0 and gcd(t,c,p) == 1 and gcd(delta,m) != p
                assert live == expected and same == (delta % m == 0)
                if live:
                    assert same == (delta % p == 0)
                tests += 1
            assert len(signatures) == (3 if t%p == 0 else 4)
    print("masks:",residues,"residues,",tests,"representatives covering all local classes")


def words():
    # Inverse division in Z/2^128. Compare the two-limb multiplication
    # at the exact quotient threshold, at carries and across the sign bit.
    checked = 0
    for p in PRIMES[1:]:
        inv = pow(p,-1,U128)
        assert p*inv % U128 == 1
        limit = (U128-1)//p
        assert limit*p < U128 <= (limit+1)*p
        ih,il = divmod(inv,U64)
        for x in (1,p-1,p,p+1,p*p,U64-1,U64,U64+1,U128//2,U128-1,
                  (limit-1)*p,limit*p,(limit+1)*p-U128):
            hi,lo = divmod(x,U64)
            a,b = divmod(lo*il,U64)
            q = ((a+lo*ih+il*hi)%U64)*U64+b
            assert q == x*inv%U128
            assert (q<=limit) == (x%p==0)
            if q<=limit:
                assert p*q == x
            checked += 1
    assert (U32-1)**2 < U64 and (2**26-1)**2 < 2**63
    assert (U32-1)*(1+3*(2**26-1)) < 2**60
    assert (2**26-1)**2 < U64
    print("word arithmetic:",checked,"inverse-division boundary checks, limb-sum bound < 2^60")


def rough_count():
    # Legendre's recurrence counts the rough list without constructing it.
    @lru_cache(None)
    def phi(x,k):
        if not k or x<2:
            return x
        return phi(x,k-1) - phi(x//PRIMES[k-1],k-1)
    lo,hi = 0,2**26
    while hi-lo>1:
        t = (hi+lo)//2
        if t**5 < U128:
            lo=t
        else:
            hi=t
    assert lo**5 < U128 <= (lo+1)**5
    last = 50859007
    k = len(PRIMES)
    assert phi(lo,k) == phi(last,k) == 5789596
    assert phi(last-1,k) == 5789595
    print("rough support: count",phi(lo,k),"maximum",last,"integer endpoint",lo)


def characters(orders):
    pairs=0
    for k,ps in orders.items():
        assert k**len(ps) < U32
        for p in ps:
            chars = [pow(x,(p-1)//k,p) for x in range(1,p)]
            alphabet = sorted(set(chars))
            assert len(alphabet)==k
            digits = [0]+[alphabet.index(y) for y in chars]
            planes = [sum(((d>>j)&1)<<i for i,d in enumerate(digits)) for j in range(k-1)]
            for r in range(1,p):
                unpack = sum((((b//U64 if r>=64 else b%U64)>>(r&63))&1)<<j
                             for j,b in enumerate(planes))
                assert unpack == digits[r]
            for b in range(1,p):
                key = digits[b if k==2 else b*b%p]
                for z in range(1,p):
                    assert key == digits[(b**(5-k)*z**k)%p]
                    pairs+=1
    print("characters:",pairs,"unit pairs across both lists, packed digits verified")


if __name__ == '__main__':
    orders = transcript()
    geometry()
    mask_classes()
    words()
    rough_count()
    characters(orders)
    print("All invariant checks passed. No device search or candidate replay.")
