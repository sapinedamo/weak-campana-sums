# The larger fourth-full input at (2,4,6)

Let A > C be coprime positive integers, with A fourth-full, C six-full and A ± C powerful. Write m = v₂(A), n = v₂(C), a = log₂ A and c = log₂ C. The statements here use the comparison assumptions, local rules and earlier finite exclusions specified in the paper.

## Change from R15

| Case | R15 possible m | R16 possible m | Additional condition |
| --- | --- | --- | --- |
| A − C | 0, 4–9 | 0, 5 | None |
| A + C | 0, 4–9 | 0, 4, 5 | None |
| A + C with S | 0, 5 | 0, 5 | The analytic bound falls from 96.78 to 95.91. The [finite check](../five/section.tex) then gives a < 93.79. |

In every row n belongs to {0, 7}, and mn = 0. The signature remains open. The new finite exclusions require no mixed reflection. At m = 4 the unreflected sum satisfies a < 99.53 and c < 96.88. The additional argument in `five.py` has the following strict bounds.

| m = 5 | a below | c below |
| --- | ---: | ---: |
| A − C | 115.21 | 111.88 |
| A + C | 115.98 | 112.55 |
| A + C with S | 95.91 | 90.54 |

In the last row a ≥ 93.79 requires A = 32x⁴ and C = y⁶ with x, y squarefree, both coprime to six, and x ≡ ±2 modulo nine.

## Finite calculations

The order-four and order-seven passes use one forward profile for exceptional prime powers and a second profile for the pure fourth powers. Sorted C values are indexed by bit sets of residues modulo p and p² through 23. These reject shared factors or a prime of exact first order in J. The next test removes primes through 127, uses square and cube classes to select possible smaller factors, and calls exact integer divisibility and GMP root tests. The character lists contain 90,557 or 119,684 integers according to the size bound. For the odd J tested here, the kernel is called on 4J and strips the added power of two immediately.

| m | J | Positions | After bit sets | Powerful | Primitive |
| ---: | --- | ---: | ---: | ---: | ---: |
| 4 | A-C | 13,552,514,546 | 3,362,108,381 | 0 | 0 |
| 6 | A-C | 3,852,815,980 | 890,249,208 | 0 | 0 |
| 6 | A+C | 5,603,111,987 | 2,691,042,470 | 0 | 0 |
| 7 | A-C | 7,192,135,473 | 3,860,421,687 | 0 | 0 |
| 7 | A+C | 9,752,717,475 | 3,383,520,144 | 2 | 0 |
| 8 | A-C | 1,007,579,177 | 212,392,792 | 1 | 0 |
| 8 | A+C | 1,623,692,366 | 781,930,639 | 0 | 0 |
| 9 | A-C | 2,035,115,987 | 1,112,749,341 | 0 | 0 |
| 9 | A+C | 2,996,258,002 | 1,035,944,996 | 1 | 0 |
| Total | Both | 47,615,940,993 | 17,330,359,658 | 4 | 0 |

The independent Python enumeration represents C as d times a sixth power. Every positive prime exponent in d is between seven and eleven. The C++ enumeration instead appends prime powers in order. They agree on both input counts and the oriented count in all 9,567 rows. This second enumeration checks the domain. It does not repeat the entire powerfulness test. Separate controls for each of the two list bounds compare all 50,000 odd integers below 100,000 against trial division, recovering 236 powerful integers, and test 20,000 known positives and 20,000 known negatives.

## Reproduction

Run in this directory with Python 3.10 or newer, GNU C++17 with 128-bit integers, OpenMP and GMP. Keep assertions enabled. All arithmetic comparisons in the proofs use rational enclosures. Printed decimal approximations are for inspection. The searches in this directory use CPU threads.

```bash
set -eu
sha256sum -c SHA256SUMS
python3 -B direct.py
python3 -B five.py
python3 -B grids.py
python3 -B verify.py
```

The first commands check the saved files and constants, regenerate every input grid byte for byte and compare both submitted enumeration ledgers. To repeat both searches and all controls from scratch, continue with the following commands.

```bash
set -eu
tmp=$(mktemp -d)
export OMP_NUM_THREADS=2
for bound in small large
do
  flags=""
  if [ "$bound" = large ]; then flags="-DLARGE_BOUND"; fi
  g++ -O3 -std=c++17 -march=native -fopenmp $flags run.cpp -lgmp -o "$tmp/run-$bound"
  g++ -O3 -std=c++17 -march=native -fopenmp $flags -DCONTROL run.cpp -lgmp -o "$tmp/control"
  "$tmp/control" >> "$tmp/control.log"
done
cmp control.log "$tmp/control.log"
for tag in 4 6 7 ""
do
  bound=small
  if [ "$tag" = 4 ] || [ "$tag" = 7 ]; then bound=large; fi
  python3 -B audit.py $tag > "$tmp/audit$tag.log"
  cmp "audit$tag.log" "$tmp/audit$tag.log"
  "$tmp/run-$bound" < "ranges$tag.txt" > "$tmp/scan$tag.log"
  cmp "scan$tag.log" "$tmp/scan$tag.log"
done
```

The suffixes 4, 6 and 7 indicate a single order. The files without a suffix combine 8 and 9. In the order-four ledger the sum counter is initialized to zero. No order-four sums were searched.

| Grid row | Columns after the tag |
| --- | --- |
| P | sign, eighth-bit indices for A and C, strict upper cost in thousandths |
| C | eighth-bit index, inclusive integer lower endpoint in high and low 64-bit words |
| A | m, sign, eighth-bit index, q, condition at three, strict lower ratio in thousandths, inclusive x limits |
| L | odd prime p, floor of 128 log₂ p |

The sign is 0 for a difference and 1 for a sum. The condition at three is 0 for no factor in x, 1 for divisibility, and 2 for either. Each scan row lists m, sign, index, q, condition at three, number of x, number of C, oriented positions, positions surviving the bit sets, powerful outputs and primitive powerful outputs. The first eight fields agree with the independent audit.
