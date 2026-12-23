#!/usr/bin/env python3
"""Alternative fourth-full coverage and small rational-order tests.
No height estimate is assumed or tested here. Python 3.9+.
"""
from math import gcd, prod, isqrt
from verify import TOP, fourth_full, require, primes


def trial(n):
    p = 2
    while p*p <= n:
        count = 0
        while n % p == 0:
            n //= p
            count += 1
        if count:
            yield p, count
        p += 1 if p == 2 else 2
    if n > 1:
        yield n, 1


def check_coverage():
    # Independent factorization traversal, in order of increasing prime.
    ps = list(primes(2**17))
    remaining = set(fourth_full())
    count = len(remaining)

    def visit(a, start):
        for i in range(start, len(ps)):
            p = ps[i]
            z = a*p**4
            if z >= TOP:
                break
            while z < TOP:
                remaining.remove(z)
                if z*16 < TOP:
                    visit(z, i + 1)
                z *= p

    visit(1, 0)
    require(not remaining and count == 1078601, "coverage mismatch")
    print("fourth-full: exact set comparison against ordered prime powers:", count)


def rational(n, a, b, cyclotomics, factor):
    M = a**n-b**n
    divisors = [d for d in range(1, n) if n % d == 0]
    F, r = divmod(M, prod(cyclotomics[d] for d in divisors))
    require(not r and F >= 1, "cyclotomic division failed")
    cyclotomics[n] = F
    if n < 2:
        return
    totient = sum(gcd(d,n) == 1 for d in range(1, n))
    err = 2**(len(list(trial(n))) - 1)
    require(err <= isqrt(n), "uniform error failed")
    require(a**(totient-err) <= F <= a**(totient+err), "cyclotomic test failed")
    if not factor:
        return
    S, P = 1, 1
    for p, e in trial(M):
        if e > 1:
            continue
        S *= p
        least = next(d for d in divisors+[n] if (a**d-b**d) % p == 0)
        if least < n:
            require((M//F) % p == 0, "imprimitive support failed")
        else:
            require(p > 2 and F % p == 0 and (p-1) % n == 0, "primitive support failed")
            require(pow(a,p-1,p*p) != pow(b,p-1,p*p), "lifting failed")
            P *= p
    require(S*F <= P*M, "simple-product comparison failed")


if __name__ == '__main__':
    check_coverage()
    cases = exact = 0
    pairs = [(a,b) for a in range(2,19) for b in range(1,a) if gcd(a,b)==1]
    pairs += [(10**12, 10**12-1)]
    for a,b in pairs:
        phi = {}
        for n in range(1,201):
            factor = a<=8 and n<=11
            rational(n,a,b,phi,factor)
            cases += (n>1)
            exact += (n>1 and factor)
    print("rational orders: cyclotomic checks", cases, "direct factorizations", exact)
