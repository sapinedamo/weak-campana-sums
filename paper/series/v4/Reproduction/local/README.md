# Dyadic poles and height-dependent bounds for (2,5,5)

Run from this directory using Python 3 with assertions enabled. Set `ROOT` to the checkout containing `new17` and `new18`.

```sh
python3 -B dyadic.py "$ROOT/new18/five" > dyadic.replay
cmp dyadic.log dyadic.replay
python3 -B caps.py "$ROOT/new17/large" > caps.replay
cmp caps.log caps.replay
python3 -B audit.py "$ROOT/new18/five" > audit.replay
cmp audit.log audit.replay
sha256sum -c checksums.sha256
```

The first script imports the rational interval and feasibility functions of `new18/five/refine.py`. It reads the nine original profiles and the ordered pairs after the signed tests. It writes `newremaining.csv` with the same columns as the decompressed input and preserves the order within each parity. In its log the final three columns are integer thousandths of a bit. The second script reports the radius parameter, the two mesh integers, then the upper cost in billionths, the height threshold in millionths and the ratio threshold in ten-thousandths. Four of the eleven rows suffice for the height windows in the paper.

The last script starts from the same signed list and original profile values. It uses the nine displayed dyadic charges and separately recomputes the prime-power factors, the convex endpoint test in height, the common feasible interval and all four sets of inequalities. It also compares every ordered pair with the regenerated CSV.

All results about the original Diophantine problem retain the comparison, local hypotheses, signed input and earlier finite reductions of Section 171. The local congruence in the dyadic argument is purely algebraic.
