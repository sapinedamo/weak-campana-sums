"""Alternate check of the 144.06 lists and the strict inequalities in the text.

Uses only original profiles from new18/five. The factorization, endpoint
inequalities, affine feasibility test and bound checks are recomputed here.
"""
import csv
from fractions import Fraction as F
from functools import lru_cache
import gzip
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
sys.dont_write_bytecode = True
sys.path.insert(0, sys.argv[1])
from refine import profiles


def read(f):
    lines = csv.reader(f)
    assert next(lines) == ['even_input', 'X', 'Y', 'a_A', 'a_C']
    return [(side, *map(int, rest)) for side, *rest in lines]


@lru_cache(None)
def factor(n):
    terms = []
    d = 3
    while n > 1:
        assert d**5 <= n
        if n % d:
            d += 2
            continue
        k = 0
        while n % d == 0:
            n //= d
            k += 1
        terms.append((d, k, (d**1024).bit_length() - 1))
    return terms


@lru_cache(None)
def real_bound(k):
    def power(j, n):
        a = 10**12
        # Newton iteration for floor(10^12 * 2^(-j/n)).
        P = (a**n) >> j
        if P == 0:
            return F(1, 10**12)
        a = 1 << ((P.bit_length() + n - 1) // n)
        while True:
            b = ((n - 1) * a + P // a**(n - 1)) // n
            if b >= a:
                break
            a = b
        a += int((a**n << j) < 10**(12*n))
        return F(a, 10**12)
    value = 2 + F(6000, 693) * (power(k, 100) / 12 + power(k + 200, 300))
    return -(int((-value * 10**6) // 1))


def test(row, profiles, require_three, limits):
    side, X, Y, ma, mc = row
    if require_three and Y % 3 == 0:
        return False
    fx, fy = factor(X), factor(Y)
    D = 0
    for p, e, v in fx + fy:
        unit = (72873 if e % p == 0 else
                [0, 22425, 35878, 44583, 50539, 54793][min(e-5, 5)])
        D += e * v * unit
    extra = max(0, F(D, 1024) - 312415)
    ly = sum(e * v for p, e, v in fy)
    h0, h1 = 144060000, 149212000
    d0 = 16217000 + F(885, 1000) * extra
    d1 = d0 + F(2299, 10000) * (h1 - h0)
    f0, f1 = real_bound(d0 // 10000), real_bound(d1 // 10000)
    e0, e1 = F(h0), F(h1)
    td, tc, tuv = limits
    x, y = (X**1024).bit_length(), (Y**1024).bit_length() - 1
    checks = [False] * 3
    for s, q, C, A, ordinary, ternary in profiles:
        V = A if side == 'A' else C
        cost = 0
        for p, e, v in fx:
            if p == 3:
                cost += v * ternary[e]
            elif e % p:
                cost += v * ordinary[e]
            else:
                cost += v * e * ordinary[200000]
        if require_three and X % 3:
            cost += ternary[5] * ((3**1024).bit_length() - 1)
        k = F(cost, 1024)
        assert q > s
        # Show at least one profile implies each claimed strict bound.
        checks[0] |= ((q-s) * F(h1, 10**6) + V + real_bound((td//1000)*100)
                      - k <= q * (F(td, 1000) + F(y, 1024)))
        numerator = s * F(h0, 10**6) + k - V - f0
        checks[1] |= numerator >= q * F(tc, 1000)
        checks[2] |= numerator >= q * (F(tuv, 200) - F(h0, 10**6) + F(x,1024))
        c = 10**6 * (V - k - F(q * ly, 1024))
        b0 = c + (q-s) * h0 - q * d0 + 10**6 * f0
        b1 = c + (q-s) * h1 - q * d1 + 10**6 * f1
        if max(b0, b1) <= 0:
            return False
        if min(b0, b1) <= 0:
            crossing = (b0 * h1 - b1 * h0) / (b0 - b1)
            if b0 > b1:
                e1 = min(e1, crossing)
            else:
                e0 = max(e0, crossing)
            if e0 >= e1:
                return False
    assert all(checks), (row, checks)
    return True


with gzip.open(Path(sys.argv[1]) / 'remaining.csv.gz', 'rt') as f:
    rows = read(f)
with open('newremaining.csv') as f:
    expected = read(f)
C_values = (936962, 744287, 636586, 659967, 864228, 634831, 565890, 869835, 702451)
profiles_new = [(s, q, C, A, o, t)
                for (s, q, old, A, o, t), C in zip(profiles(), C_values)]
for side, three, limits, counts in [
        ('C', False, (44307, 94587, 39770), (2126, 1801, 60025)),
        ('C', True,  (37918, 100875, 41060), (795, 752, 6875)),
        ('A', False, (37135, 101789, 42410), (440, 393, 14641)),
        ('A', True,  (30884, 108077, 43676), (171, 169, 1331))]:
    keep = [r for r in rows
            if r[0] == side and test(r, profiles_new, three, limits)]
    if not three:
        assert keep == [r for r in expected if r[0] == side]
    assert counts == (len(keep), len({r[-2:] for r in keep}),
                      max(r[-2] * r[-1] for r in keep))
    print(side, three, *counts, *limits, 'verified', flush=True)
