"""Verify the nine ternary order-six charges and the necessary factor list.

Run with one argument, the path to the weak-campana-sums repository.
All scalar enclosures are rational. No searches over u or v are needed.
"""
import csv
import gzip
import sys
from pathlib import Path

sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("Run with assertions enabled")
root = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(root / "new18" / "five"))
from refine import (F, HERE, M, ORD, clip_integral, feasible, gain, ln, profile)


def improve(row):
    # Use the older profile and its signed mass convention.
    ai, bi, _, *weights = map(int, row)
    a, b = F(ai, 1000), F(bi, 1000)
    R = F(4, 5) + 1/a - 1/b
    sigma, q, c, w, ordinary, ternary = profile(row)
    eta = F(12, 8)*(1 - 1/min(F(5, 4), b/2))/R
    c -= (eta*M)//1
    H, D = F(3, 2), F(1)
    S = ln(2)/2 - ln(3)/4
    z_old = F(weights[2*len(ORD) + 2], 100000)  # short, ternary e=6
    z_new = F(weights[2*len(ORD) - 2], 100000)  # short, ordinary k=200000
    x = H*z_old
    r = max(F(1), b/3)
    assert 1 <= r <= a < F(5, 3)
    # Total old credit, including its full joint contribution.
    bonus = clip_integral(F(1), r, 2*H-D, -3*x, H-D)
    bonus += clip_integral(r, a, H, -3*x, F(1))
    bonus += clip_integral(a, F(5, 3), -3*D, 3*x, F(1))
    before = H*gain(F(5), a, b, z_old, S, F(3)) + bonus/(3*R)
    # At e=6, the logarithmic derivative on short rows is integral.
    # Use the isolated estimate and the conservative fraction 1-1/200000.
    after = H*gain(F(5), a, b, z_new, S, F(200000))
    delta = (6*M*(after.lo - before.hi))//1
    assert delta > 0
    ternary[6] += delta
    print(ai, bi, int(z_new*100000), delta, ternary[6])
    return sigma, q, c, w, ordinary, ternary


def main():
    print("1000a 1000b 100000z increase T6")
    with open(HERE / "weights.csv") as f:
        profiles = [improve(row) for row in csv.reader(f)]
    assert len(profiles) == 9
    with gzip.open(HERE / "remaining.csv.gz", "rt") as f:
        reader = csv.reader(f)
        next(reader)
        rows = [(s, *map(int, v)) for s, *v in reader]
    assert len(rows) == len(set(rows)) == 3190
    for side in "CA":
        initial = [r for r in rows if r[0] == side and r[1]%729 == 0
                   and r[1]%2187 != 0]
        retained = [r for r in initial if feasible(r, profiles, F("144.06"),
                                                   F("149.212"), False)]
        expected = [1] if side == "A" else [
            1, 5**6, 5**7, 7**6, 11**6, 13**6, 17**6, 19**6]
        assert sorted((x, y) for s, x, y, m, n in retained) == [
            (729*k, 1) for k in expected]
        print(side, "input", len(initial), "retained", len(retained))
        for s, x, y, m, n in sorted(retained):
            print(s, x, y, m, n)


if __name__ == "__main__":
    main()
