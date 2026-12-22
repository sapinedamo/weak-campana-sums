"""Mesh upper bounds. Run with the new17/large directory as argument."""
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, sys.argv[1])
import mesh
from scalar import F, ln


def ceil(x, units):
    return -((-x * units) // 1)


def bound(r):
    Z = F(2**24, r)
    d = (ln(4 * Z + 2) / ln(2)).hi
    rows = []
    for left, right in [(-r, 0), (0, r)]:
        rows.append(mesh.run(*mesh.maps(5), left, right, 24, 7))
    b = max(t for c, t in rows)
    D_minus, D_plus = (c for c, t in rows)
    assert b == F(max(D_minus, D_plus), 512 * 128 * 32768) - 36 + F(12000, 693 * 65535)
    h = (b + F('14.999704164')) / (2 * F('.088515079'))
    h += (ln(4 * Z / (4 * Z - 1)) / ln(2)).hi
    print(r, D_minus, D_plus, ceil(b, 10**9), ceil(h, 10**6), ceil(d, 10**4),
          flush=True)


if __name__ == '__main__':
    for r in (2, 9, 19, 34, 54, 82, 116, 158, 206, 263, 332):
        bound(r)
