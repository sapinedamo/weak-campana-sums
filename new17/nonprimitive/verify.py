"""Rebuild pure packets, check mask counts and verify all nonprimitive hit records."""
import argparse
from collections import Counter, defaultdict
import csv
import io
import math
from pathlib import Path
import struct
from sympy import factorint, isprime, primerange
from domains import here, packets, candidates, encode

if not __debug__:
    raise RuntimeError('Run with Python assertions enabled.')

TAGS = list(range(93, 119))
PRIMES = list(primerange(3, 128))
FIELDS = ('tag', 'packet_row', 'offset', 'queue', 'y', 'p', 'z', 'x', 'A', 'C',
          'J', 'K', 'gcd_x_y', 'gcd_A_C', 'a', 'b', 'T', 'factorization_J', 'stripped_J',
          'gpu_character', 'gpu_factor', 'gpu_key')


def read_scan():
    lines = (here / 'hits.log').read_text().splitlines()
    assert lines[:2] == ['rough 119684', 'controls 8000 8000']
    ledger, hits = {}, defaultdict(list)
    for kind, key, *data in map(str.split, lines[2:]):
        b = int(key)
        assert b in TAGS and b not in ledger
        items = tuple(map(int, data))
        if kind == 'hit':
            assert len(items) == 7
            hits[b].append(items)
        else:
            assert kind == 'complete' and len(items) == 4
            rows, odd, passed, found = items
            assert rows > 0 and odd >= passed >= found == len(hits[b])
            ledger[b] = items
    assert sorted(ledger) == TAGS
    masks = {}
    for kind, key, *data in map(str.split, (here / 'masks.log').read_text().splitlines()):
        b = int(key)
        assert kind == 'mask' and b not in masks
        masks[b] = tuple(map(int, data))
    assert masks == {b: row[:3] for b, row in ledger.items()}
    return ledger, hits


def gpu_witness(f):
    """Exhibit a small rough factor that passes the GPU character and divisibility tests."""
    rough = {q: e for q, e in f.items() if q > 127}
    R = math.prod(q ** e for q, e in rough.items())
    u = math.prod(q ** ((e - 3 * (e % 2)) // 2) for q, e in rough.items())
    v = math.prod(q for q, e in rough.items() if e % 2)
    assert R == u * u * v ** 3
    k, witness = (2, v) if v <= u else (3, u)
    assert witness ** 5 <= R < 2 ** 128 and witness <= 50859007 and R % witness == 0
    assert witness % 2 and all(witness % q for q in PRIMES)
    primes = [q for q in reversed(PRIMES) if (q - 1) % k == 0][:(24 if k == 2 else 14)]
    key = 0
    for q in primes:
        exponent = (q - 1) // k
        values = sorted({pow(i, exponent, q) for i in range(1, q)})
        residue = pow(R, exponent, q)
        assert len(values) == k and residue == pow(witness ** (k - 1), exponent, q)
        key = key * k + values.index(residue)
    return R, k, witness, key


def check_hit(b, raw, packed):
    y, p, z, x, K, J, g = raw
    A, C = x ** 4, y ** 7
    assert C.bit_length() - 1 == b and 0 < C < A < 2 ** 128
    assert x == p * z and x % 2 == 1 and y % 4 == 1 and math.gcd(y, 14) == 1
    assert all(e == 1 for e in factorint(y).values())
    a = math.gcd(x, y)
    assert a > 1 and min(factorint(a)) == p > 127
    assert J == A - C == p ** 4 * K and g == math.gcd(A, C) > 1
    assert K == z ** 4 - p ** 3 * (y // p) ** 7 and 0 < K < 2 ** 100
    assert K % 4 == 0 and all(x % (q*q) and a % q and (J % q or J % (q*q) == 0)
                              for q in PRIMES)
    f = dict(factorint(K))
    assert f.get(p, 0) == (3 if z % p == 0 else 0)
    f[p] = f.get(p, 0) + 4
    assert all(1 < q < 2 ** 50 and isprime(q) and e >= 2 for q, e in f.items())
    assert math.prod(q ** e for q, e in f.items()) == J
    factors = ' * '.join(f'{q}^{f[q]}' for q in sorted(f))
    # Locate the original GPU packet by C and x, using all 128 bits of C.
    ids = []
    for i, row in enumerate(packed):
        if int(row[0]) != C % 2 ** 32:
            continue
        lo, hi, w0, w1, first, stop = struct.unpack('<QQQQII', row)
        if lo + (hi << 64) == C and first <= x < stop and (x - first) % 450 == 0:
            assert w0 == 1 and w1 == 0
            ids.append((i, (x - first) // 450))
    assert len(ids) == 1
    i, offset = ids[0]
    queue = 'strip' if any(J % q == 0 for q in PRIMES if q >= 7) else 'plain'
    # Result check only. The search does not assume p^2 divides x.
    alpha, beta = x // (p * p), y // p
    T = p * alpha ** 4 - beta ** 7
    assert a == p and g == p ** 7 and x == alpha * p * p and y == beta * p
    assert alpha % p and J == p ** 7 * T and min(factorint(T).values()) >= 2
    return (b, i, offset, queue, y, p, z, x, A, C, J, K, a, g, alpha, beta, T, factors,
            *gpu_witness(f))


def check_gpu(path, ledger, info):
    domains, totals = {}, {}
    for row in map(str.split, path.read_text().splitlines()):
        if not row or row[0] not in {'domain', 'COMPLETE'}:
            continue
        b = int(row[1])
        if b not in TAGS:
            continue
        assert int(row[2]) == 450
        if row[0] == 'domain':
            assert b not in domains
            domains[b] = (int(row[3]), int(row[4]), row[5])
        else:
            assert b not in totals
            n, raw, good, primitive = map(int, row[3:7])
            assert n == info[b][1] and n >= raw >= good >= primitive >= 0
            totals[b] = good - primitive
    assert domains == info and totals == {b: ledger[b][3] for b in TAGS}
    print('GPU comparison passed for all 26 domains and nonprimitive powerful counts.')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--emit', action='store_true', help='write nonprimitive.csv after validation')
    p.add_argument('--gpu-log', type=Path, help='also check counts in a complete pure GPU log')
    options = p.parse_args()
    ledger, hits = read_scan()
    domain_rows, records, info = [], [], {}
    bases = 0
    for b, group, packed, n, digest in packets():
        info[b] = (len(packed), n, digest)
        assert len({C for C, *_ in group}) == len(group)
        bases += len(group)
        rows = list(candidates(b, group))
        odd = sum(len(range(lo | 1, hi, 2)) for *_, lo, hi, h3 in rows)
        assert (len(rows), odd) == ledger[b][:2]
        domain_rows.extend(rows)
        for raw in hits[b]:
            records.append(check_hit(b, raw, packed))
    data = encode(domain_rows)
    if (here / 'domains.csv').exists():
        assert (here / 'domains.csv').read_bytes() == data
    assert len(set((r[4], r[7]) for r in records)) == len(records)
    assert sum(v[3] for v in ledger.values()) == len(records)
    assert Counter(r[0] for r in records) == {93: 1, 94: 1, 96: 3, 97: 4, 98: 3, 99: 2,
                                               100: 4, 101: 1, 110: 1}
    assert Counter(r[14:16] for r in records) == {(1, 1): 17, (7, 5): 1, (7, 3): 1, (65, 17): 1}
    csv_file = io.StringIO()
    writer = csv.writer(csv_file, lineterminator='\n')
    writer.writerow(FIELDS)
    writer.writerows(sorted(records))
    expected = csv_file.getvalue().encode()
    if options.gpu_log:
        check_gpu(options.gpu_log, ledger, info)
    path = here / 'nonprimitive.csv'
    if options.emit:
        path.write_bytes(expected)
    assert path.read_bytes() == expected
    print(f'Verified {bases:,} bases, {sum(r[0] for r in info.values()):,} progressions '
          f'and {sum(r[1] for r in info.values()):,} original positions.')
    rows, odd, passed, found = map(sum, zip(*ledger.values()))
    print(f'{rows:,} nonprimitive rows, {odd:,} odd z before exclusions, '
          f'{passed:,} after masks and deduplication, {found:,} powerful hits.')
    print('Tags with hits', sorted(b for b in TAGS if hits[b]))


if __name__ == '__main__':
    main()
