#!/usr/bin/env python3
"""Exact independent checks for both unit neighbours of fourth-full integers
and for the cubes in the relative classification interval. Python 3.9+.
"""
from math import gcd, isqrt, prod


def require(cond, message):
    if not cond:
        raise ArithmeticError(message)


def primes(bound):
    keep = bytearray(b'\1') * (bound + 1)
    for p in range(2, bound + 1):
        if keep[p]:
            yield p
            for i in range(p*p, bound + 1, p):
                keep[i] = 0


def floor_root(n, k):
    lo, hi = 0, 1 << ((n.bit_length() + k - 1) // k)
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid**k <= n:
            lo = mid
        else:
            hi = mid
    return lo


def squarefree(n):
    keep = bytearray(b'\1') * (n + 1)
    for p in primes(isqrt(n)):
        for j in range(p*p, n + 1, p*p):
            keep[j] = 0
    return [j for j in range(1, n + 1) if keep[j]]


TOP = 2**68
P = list(primes(2**14))
BLOCKS = [prod(p for p in P if l < p <= r)
          for l, r in [(1, 47), (47, 307), (307, 2053), (2053, 2**14)]]


def powerful(n):
    require(1 <= n <= TOP, "powerful input out of range")
    for block in BLOCKS:
        d = gcd(n, block)
        if d == 1:
            continue
        if n % (d*d):
            return False
        n //= d*d
        while True:
            d = gcd(n, d)
            if d == 1:
                break
            n //= d
    # At most four prime factors with multiplicity remain. The powerful
    # possibilities are 1, p^2, p^3, p^4, p^2 q^2.
    return isqrt(n)**2 == n or floor_root(n, 3)**3 == n


def fourth_full():
    # Separate each positive exponent by its residue mod 4, using 0,5,6,7.
    top = TOP - 1
    bs = squarefree(floor_root(top, 5))
    cs = squarefree(floor_root(top, 6))
    ds = squarefree(floor_root(top, 7))
    for d in ds:
        d7 = d**7
        for c in cs:
            cd = d7*c**6
            if cd > top:
                break
            if gcd(c, d) != 1:
                continue
            for b in bs:
                e = cd*b**5
                if e > top:
                    break
                if gcd(b, c*d) != 1:
                    continue
                for a in range(2 if e == 1 else 1, isqrt(isqrt(top//e))+1):
                    yield e*a**4


def check_fourth_full():
    hits = []
    count = 0
    for A in fourth_full():
        count += 1
        for s in (-1, 1):
            if powerful(A+s):
                hits.append((A, s))
    print("fourth-full: 1 < A < 2^68, inputs", count,
          "signed tests", 2*count, "hits (A,sign)", hits, flush=True)
    require(not hits, "unexpected fourth-full neighbour")


def check_cubes():
    # z^3+s=tq, gcd(t,q)=gcd(t,3), and 3|t implies v_3(q)=1.
    upper = 2**27
    for s in (-1, 1):
        hits = []
        count = 0
        for f in (1, 3):
            for v in squarefree(floor_root(upper//f, 3)):
                w = f*v**3
                for u in range(1, isqrt(upper//w)+1):
                    if f == 3 and (u*v) % 3 == 0:
                        continue
                    t = w*u*u
                    z = t-s
                    if not 2 <= z < upper:
                        continue
                    count += 1
                    q = z*z-s*z+1
                    if powerful(q//gcd(t, 3)):
                        hits.append(z)
        print("cubes: 2 <= z < 2^27, sign", s, "candidates", count,
              "hits (z)", hits, flush=True)
        require(hits == ([] if s == -1 else [2, 23]), "unexpected cube hits")


if __name__ == "__main__":
    check_cubes()
    check_fourth_full()
