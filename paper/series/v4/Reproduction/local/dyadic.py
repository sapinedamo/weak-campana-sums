"""Extra mass at dyadic poles. Run with the new18/five directory as argument."""
import csv
import gzip
import sys
from pathlib import Path

sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("Run with assertions enabled")
sys.path.insert(0, sys.argv[1])
from refine import (F, HERE, M, charge, ell, endpoint, factors, feasible,
                    profile, real, reverse, stat)


def lifted():
    corrected = []
    with open(HERE / 'weights.csv') as f:
        for i, row in enumerate(csv.reader(f), 1):
            alpha, beta = [F(int(v), 1000) for v in row[:2]]
            assert 5 < 4 * alpha and 1 < beta / 2 < 2
            R = F(4, 5) + 1 / alpha - 1 / beta
            eta = F(12, 8) * (1 - 1 / min(F(5, 4), beta / 2)) / R
            s, q, c, a, o, t = profile(row)
            assert q > s > 0
            drop = (eta * M) // 1
            print(i, eta, drop, c - drop)
            corrected.append((s, q, c - drop, a, o, t))
    assert len(corrected) == 9
    return corrected


def thousandths(x):
    return (x * 1000) // 1


def bounds(rows, profiles, bottom, top, three):
    """Common d, log(C_5) and log(uv) estimates in bits."""
    lows, both, highs = [], [], []
    for side, X, Y, _, _ in rows:
        fs, fy = factors(X), factors(Y)
        D = max(F('.312415'),
                F(sum(reverse(p, e) for p, e in fs + fy), 1024 * M))
        f = endpoint(bottom, D)[2]
        if three and X % 3:
            fs = fs + [(3, 5)]
        lo, hi = F(0), top
        for s, q, c, a, o, t in profiles:
            E = F(sum(charge(p, e, o, t) for p, e in fs), 1024)
            V = c if side == 'C' else a
            lo = max(lo, (s * bottom + E - V - f) / q)
            # Split at a nearby integral threshold.
            cut = (37 if three else 44) if side == "C" else (30 if three else 37)
            hi = min(hi, max(cut, ((q - s) * top + V + real(cut * 100) - E) / q
                                 - F(ell(Y), 1024)))
        lows.append(lo)
        both.append((lo + bottom - F(ell(X) + 1, 1024)) / 5)
        highs.append(hi)
    return (-thousandths(-max(highs)), thousandths(min(lows)),
            thousandths(min(both)))


def main():
    print('profile eta drop corrected_V_C')
    profiles = lifted()
    with gzip.open(HERE / 'remaining.csv.gz', 'rt') as f:
        reader = csv.reader(f)
        header = next(reader)
        rows = [(side, *map(int, ns)) for side, *ns in reader]
    assert len(rows) == len(set(rows)) == 3190
    upper = F('149.212')
    selected = []
    print('side h_floor require_3|A pairs projections max_product distinct_X '
          'distinct_Y a_A=1 a_C=1 both>1 max_XY '
          'd_upper_milli log2(C5)_lower_milli log2(uv)_lower_milli')
    for side in ('C', 'A'):
        group = [r for r in rows if r[0] == side]
        assert len(group) == (2750 if side == 'C' else 440)
        for floor in ('144.06', '149.16'):
            bottom = F(floor)
            for three in (False, True):
                keep = [r for r in group
                        if feasible(r, profiles, bottom, upper, three)]
                if not three and floor == '144.06':
                    selected.extend(keep)
                    assert len(keep) == (2126 if side == 'C' else 440)
                print(side, floor, three, *stat(keep),
                      max(X * Y for _, X, Y, _, _ in keep),
                      *bounds(keep, profiles, bottom, upper, three),
                      flush=True)
    with open('newremaining.csv', 'w') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(header)
        w.writerows(selected)


if __name__ == '__main__':
    main()
