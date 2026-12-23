# End intervals for the orientation lemma

Run from this directory in a checkout of the repository. The commands assume
a little-endian 64-bit target, GNU C++17 with unsigned 128-bit integers,
OpenMP, the GMP development headers and Python 3. Keep assertions enabled.

```bash
set -eu
root="$(cd ../../../../.. && pwd)"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
python3 -B verify.py "$root" > "$tmp/verify.log"
diff -u verify.log "$tmp/verify.log"
g++ -std=c++17 -O3 -fopenmp edge.cpp -lgmp -o "$tmp/edge"
OMP_THREAD_LIMIT=2 "$tmp/edge" > "$tmp/edge.log"
diff -u edge.log "$tmp/edge.log"
g++ -std=c++17 -O3 -fopenmp -I "$root/new16/six" m15.cpp -lgmp -o "$tmp/m15"
OMP_NUM_THREADS=2 "$tmp/m15" > "$tmp/m15.log"
diff -u m15.log "$tmp/m15.log"
```

## Which statements the programs check

* `verify.py` verifies the ratio cuts using the rational interval routines
  in `new14/biga/core.py`. It checks the inverse order-five charges, the
  order-fifteen ratios and the seven-full orientation at height 83.
  It counts the order-five pairs by inclusion and exclusion. For order
  fifteen it independently writes the odd parts as a full power times
  an integer whose positive prime orders lie between one more than the
  required order and twice that order minus one. Binary searches then
  count the positions in each strict ratio interval.
* `edge.cpp` checks the inverse order-five rectangle with odd bases
  between 7692001 and 8935999 for the fourth power and between 90985
  and 94673 for the sixth power. The sixth-power base is prime to three.
  Both the ratio and the small common-prime test precede the reported
  count of 420209213. The full computation reproduced the original log.
* `m15.cpp` checks the difference for every fourth-full input of
  dyadic order fifteen in the 83-to-86 bit band, with the three
  lower ratio cuts proved in the manuscript. Its enumeration uses
  successive positive prime powers. It processes 194100154 pairs,
  including all 30447086 in the smaller calculation with a fourth
  power prime to three on the odd part. It uses the exact root test
  and the controls of `new16/six/run.cpp`. The argument to the optimized
  test is four times the positive odd difference. The factor four
  leaves powerfulness unchanged. All 309 powerful differences fail
  the gcd test.

The neighboring directory `../history` contains the earlier two-pass
jobs. A digest comparison confirms that the input lists agree. A fresh
test of their outputs also requires the sieves themselves. The programs
here do not assume the final orientation or projection of the six-full
or seven-full inputs.
