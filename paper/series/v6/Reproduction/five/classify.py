"""Structure of the V5 lists away from the exceptional powers at three.
Run with path to repo as sole argument.
"""
import csv
import sys
from collections import defaultdict
from pathlib import Path

if not __debug__:
    raise RuntimeError("Use Python without -O")
root = Path(sys.argv[1]).resolve()
source = root / "paper" / "series" / "v5" / "Reproduction" / "search"


def factor(n):
    f = []
    p = 3
    while n > 1:
        assert p**5 <= n
        exponent = 0
        while n % p == 0:
            n //= p
            exponent += 1
        if exponent:
            assert exponent >= 6 or (p == 5 and exponent == 5)
            f.append((p,exponent))
        p += 2
    return f


def main():
    with open(source / "newremaining.csv") as f:
        data = csv.reader(f)
        next(data)
        rows = [(s,int(x),int(y)) for s,x,y,m,n in data]
    assert len(rows) == len(set(rows)) == 2566
    cases = defaultdict(list)
    tail = 0
    for s,x,y in rows:
        if x == 1 or y == 1 or (x*y) % 3 == 0:
            continue
        fx, fy = factor(x), factor(y)
        assert len(fy) == 1
        pattern = tuple(e for p,e in fx)
        b = 1
        for p,e in fx:
            b *= p
        cases[(s,pattern)].append((b,y))
        if pattern not in [(6,), (6,6)]:
            if y >= 3**12:
                tail += 1
            print("exception",s,x,y)
    out = {key:(len(v),max(b for b,y in v),max(y for b,y in v))
           for key,v in cases.items()}
    assert out == {
        ("A",(6,)):(40,73,7**7),
        ("C",(5,)):(1,5,7**6),
        ("C",(6,)):(268,373,23**6),
        ("C",(6,6)):(49,377,11**6),
        ("C",(7,)):(20,29,7**8),
        ("C",(8,)):(4,11,7**6)}
    assert tail == 4
    print("parity, exponents, pairs, largest radical of X, largest Y")
    for key,vals in sorted(out.items()):
        print(*key,*vals)
    print("exceptions with Y >= 3^12",tail)


if __name__ == "__main__":
    main()
