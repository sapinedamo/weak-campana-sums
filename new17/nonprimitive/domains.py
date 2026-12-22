"""Derive all candidate nonprimitive progressions in the pure difference domain."""
from collections import defaultdict
import hashlib
import math
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError('Run with Python assertions enabled.')
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / 'lower'))
import domain

HEADER = 'tag,y,p,exclude,x_start,x_stop,x_stop3,z_start,z_stop,z_stop3'
EXPECTED = 'c94054ed4eb47f9bafff7c96744324b6a74e44b9afcacb12750d15938858d467'


def factors(n):
    """Return the prime factors of an odd squarefree base, checking both hypotheses."""
    assert n % 2
    v = []
    for p in range(3, math.isqrt(n) + 1, 2):
        if n % p == 0:
            n //= p
            assert n % p
            v.append(p)
    if n > 1:
        v.append(n)
    return v


def packets():
    # For W=1, only the distinction d=0 or d>0 matters. Substituting 1
    # for a positive flag suppresses the other W in the generator.
    src = [(C, w, 1, s, q) for C, w, d, s, q in domain.source()
           if d and w == 1 and C % 4 == 1]
    ledger = (here.parent / 'lower' / 'packets.log').read_text().splitlines()
    known = {int(b): (int(m), int(n), int(k), digest)
             for b, m, n, k, digest in map(str.split, ledger) if 93 <= int(b) <= 118}
    groups = defaultdict(list)
    for b, C, w, W, l, h, h3 in domain.ranges(src):
        assert w == W == 1
        groups[b].append((C, W, l, h, h3))
    assert sorted(groups) == sorted(known) == list(range(93, 119))
    for b in sorted(groups):
        M, packed = domain.pack(b, groups[b])
        assert M == 450
        n = int(((packed[:, 9] - packed[:, 8] + 449) // 450).sum())
        digest = hashlib.sha256(packed).hexdigest()
        assert (M, len(packed), n, digest) == known[b]
        yield b, groups[b], packed, n, digest


def candidates(tag, group):
    for C, W, l, h, h3 in group:
        y = round(C ** (1 / 7))
        assert y ** 7 == C and y % 4 == 1 and math.gcd(y, 14) == 1
        f = factors(y)
        assert math.prod(f) == y
        pp = [p for p in f if p > 127]
        assert len(pp) <= 2
        for p in pp:
            other = pp[0] if p != pp[0] else 1
            low, top, top3 = ((v + p - 1) // p for v in (l, h, h3))
            assert low > 0 and low <= top and top3 <= top
            if low == top:
                continue
            base = p ** 3 * (y // p) ** 7
            assert 0 < low ** 4 - base < 2 ** 100 and (top - 1) ** 4 - base < 2 ** 100
            yield tag, y, p, other, l, h, h3, low, top, top3


def encode(rows):
    data = (HEADER + '\n' + ''.join(','.join(map(str, row)) + '\n' for row in rows)).encode()
    assert hashlib.sha256(data).hexdigest() == EXPECTED
    return data


def main():
    allrows = []
    odds = 0
    for b, group, packed, n, digest in packets():
        rows = list(candidates(b, group))
        odd = sum((r[8] - (r[7] | 1) + 1) // 2 for r in rows)
        print(b, len(group), len(packed), n, odd, digest, flush=True)
        allrows.extend(rows)
        odds += odd
    print('total rows', len(allrows), 'odd', odds)
    (here / 'domains.csv').write_bytes(encode(allrows))
    print('domains.csv', EXPECTED)


if __name__ == '__main__':
    main()
