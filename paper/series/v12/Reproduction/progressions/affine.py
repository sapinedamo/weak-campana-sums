#!/usr/bin/env python3
"""Exact sweep of coefficient depth for both dyadic profiles.

Rows give c, D and three claimed savings in units of 1/128. The variable
e runs through [0,D]. Every comparison shortens the current interval
at its first crossing. No external dependencies or floating-point tests.
"""
from fractions import Fraction as Q
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Use Python without -O.")

STEP = """3/4 0 80 72 56
1 0 80 80 64
1/4 1 76 60 80
1/8 1 62 46 80
1/2 1 88 80 80
3/8 1 88 72 80"""
GAP = """3/8 3/2 88 102 80
3/8 1 88 102 80
7/16 3/2 88 103 80
1/2 1 88 104 80
5/8 1/2 90 96 78
3/4 0 80 76 56
7/8 0 80 78 60
1 0 80 80 64
5/16 2 81 101 80
1/4 2 76 100 80
3/16 2 69 97 80
1/8 2 62 94 80
1/16 2 54 87 80
0 3/2 63 96 80
0 7/6 49 96 80"""


def branch(seq, c, D, left):
    # Each pair stores value at the left endpoint and right slope.
    width = D-left
    zero = Q(0), Q(0)
    e = left, Q(1)

    def plus(u, v):
        return u[0]+v[0], u[1]+v[1]

    def shift(u, a):
        return u[0]+a, u[1]

    def scale(u, a):
        return u[0]*a, u[1]*a

    def compare(u, v, want_min):
        nonlocal width
        lo, hi = sorted((u, v))
        if lo[1] > hi[1]:
            crossing = (hi[0]-lo[0])/(lo[1]-hi[1])
            assert crossing > 0
            width = min(width, crossing)
        return lo if want_min else hi

    def lower(u, v):
        return compare(u, v, True)

    def upper(u, v):
        return compare(u, v, False)

    @lru_cache(None)
    def propagate(j, values, remaining):
        best = values[j]
        # A choice with zero value adds only zero. Include it to keep
        # all paths of distinct auxiliary slots present at every e.
        for h in remaining:
            r = Q(2)**(j-h)
            new = [zero]*len(slots)
            rest = tuple(k for k in remaining if k != h)
            for k in rest:
                a = Q(2)**(k-h)
                b = min(1, a)*Q(1, 2)
                new[k] = upper(zero, shift(lower(values[k], scale(values[h], a)), -b))
            next_value = shift(propagate(j, tuple(new), rest), min(1, r)*Q(1, 2))
            best = upper(best, lower(scale(values[h], r), next_value))
        return best

    def through(j, v):
        return propagate(j, tuple(v), tuple(k for k in slots if k != j))

    slots = range(max(seq)+1)
    total = zero
    for pos, i in enumerate(seq):
        seen = [seq[:pos].count(k) for k in slots]
        y = [e if s == 2 else zero for s in seen]
        x = [shift(y[k], c) if seen[k] else zero for k in slots]
        for _ in range(3):
            a = [through(k, x) for k in slots]
            b = [through(k, y) for k in slots]
            x = [upper(a[k], shift(b[k], c)) if seen[k] else a[k] for k in slots]
            y = [upper(b[k], shift(a[k], -c)) if seen[k] else b[k] for k in slots]
        if seen[i]:
            assert seen[i] == 1
            z = [zero]*len(slots)
            for h in slots:
                if h != i and seen[h]:
                    z[h] = upper(zero, shift(y[h], min(1, Q(2)**(h-i))*(c-Q(1, 2))))
            gain = shift(lower(through(i, z), plus(y[i], scale(e, -1))), D)
        else:
            gain = lower(x[i], shift(y[i], c))
        total = plus(total, scale(gain, Q(1, 2**i)))
    propagate.cache_clear()
    return width, total


def sweep(word, order, c, bound):
    assert ''.join(str(order.count(str(i))) for i in range(len(word))) == word
    left, best, last, cells = Q(0), None, None, 0
    while True:
        width, (value, slope) = branch(tuple(map(int, order)), c, bound, left)
        assert last is None or last == value
        last = value+slope*width
        assert width > 0 or bound == 0
        cells += 1
        best = min(value, last, best if best is not None else value)
        left += width
        if left == bound:
            return 128*best, cells


total, cells = 0, 0
print("profile c D word order claimed minimum cells")
for name, data, middle in (("step", STEP, "1121"), ("gap", GAP, "1221")):
    for row in data.splitlines():
        c, D, *targets = map(Q, row.split())
        orders = ("322103", "32210" if name == "step" else "322110", "22110")
        if not c:
            orders = ("223301", "112203", "11220")
        for word, seq, target in zip(("1122", middle, "122"), orders, targets):
            value, n = sweep(word, seq, c, D)
            print(name, c, D, word, seq, target, value, n)
            assert value >= target
            total += 1
            cells += n
assert total == 63
print("verified", total, "savings over", cells, "closed cells including degenerate cases")
