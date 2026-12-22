# R18 odd sum at six and projection for A > C

This directory uses the R17 comparison enclosures in
[`new17/six`](../../new17/six). Run the commands here with assertions
enabled. The dependencies are Python 3.10 or later, GCC with C++17,
OpenMP, the GNU MP headers and library, and a 64-bit host with
unsigned 128-bit arithmetic.

## Upper odd sum check

The rows of `grid.txt` are `i q0 q1 xlo xhi zlo zhi`. The ratio cuts
are `q0/65536` and `q1/65536`. Both integer ranges are half open. The
generator uses floating point only to propose cuts and endpoints.
All coverage decisions are certified by rational intervals and
integer powers. The upper claim presumes the R17 comparisons
and averaged reflection S.

```sh
python3 -B grid.py > /tmp/odd-grid.txt
cmp grid.txt /tmp/odd-grid.txt
g++ -O3 -std=c++17 -fopenmp test.cpp -lgmp -o /tmp/odd-search
g++ -O3 -std=c++17 -fopenmp checks.cpp -lgmp -o /tmp/odd-checks
/tmp/odd-checks > /tmp/odd-checks.log
cmp checks.log /tmp/odd-checks.log
OMP_NUM_THREADS=2 /tmp/odd-search < grid.txt > /tmp/odd-search.log
python3 -B audit.py /tmp/odd-search.log > /tmp/odd-audit.log
cmp search.log /tmp/odd-audit.log
```

A search can be split using two arguments giving the inclusive and
exclusive band indices. Pass all output files to `audit.py` in any order.
It counts each band independently via residue classes for x modulo 594
and checks the header, every band and the total of each supplied file.
After the header the columns give the band index, number of z values,
number of x values, number of jointly admissible positions and returns.
A return would require further examination. No squarefreeness check on x
or cross-gcd check is needed for the exclusion.

The lookup tables cover 1,432,732 small factors. Quadratic characters
are bits. Cubic classes are trits, with zero denoting the cubes and
one the class of the least noncube. The 32 test primes from 5 through
139 are paired from opposite ends. Sums of the 16 packed contributions
fit into 24 binary digits, 15 ternary digits in the next 24 bits and
16 independent flags. Class digits never overlap between contributions.
A flag records divisibility by at least one prime of that pair. The
scalar path removes small prime powers individually. For odd p, multiply
by its inverse modulo 2^128 and compare with floor((2^128−1)/p) to test
divisibility and obtain a quotient. The remainder helper for a 64-bit
word subtracts p times the high half of the product with floor(2^64/p).
The result lies in [0,2p). Combining the two words with 2^64 modulo p
and repeating gives the exact residue after one conditional subtraction.

The controls exercise small positive inputs, random packed classes and
planted values with large powers. An optional `-DCROSS` build compares
the packed route with individual division on every position, allowing
for early rejections of forbidden primes. Use small bands for this
slower diagnostic.

## Four comparisons

```sh
python3 -B mesh.py > mesh.txt
python3 -B validate.py > /tmp/odd-validate.log
cmp validate.log /tmp/odd-validate.log
g++ -O3 -std=c++17 projection.cpp -lgmp -o /tmp/odd-projection
/tmp/odd-projection < ../../new17/six/cases.txt > /tmp/odd-projection.log
cmp projection.log /tmp/odd-projection.log
g++ -O3 -std=c++17 recount.cpp -lgmp -o /tmp/odd-recount
/tmp/odd-recount < ../../new17/six/cases.txt > /tmp/odd-recount.log
grep -v '^four profiles' /tmp/odd-projection.log | diff /tmp/odd-recount.log -
```

The independent validator inverts all 148,488 mesh bounds with binary
exponential enclosures. It also checks seven charge inequalities by
integer powers.

The second enumeration writes the odd part as a product of an
exceptional part and a squarefree sixth power. It tests the reverse
inequalities first, choosing the smallest admissible ratio, while the
initial enumeration starts with the direct tests. Both read the
same mesh and R17 thresholds.

The first five lines of the projection log reproduce the R17 joint projection. The next four
lines test the new simultaneous comparison on the R17 height ranges.
Their first four counts are retained, exceptional fourth-full input
permitted, square C, and square C forcing a fourth power after removing
the dyadic part of A. The last two counts additionally impose c < 117.50
in the sum. The final four lines use the updated height bounds. After
the row number they give the strict limits on a and c in thousandths of
a bit, then the four counts described above. Rows 0 through 3 are the
odd difference, odd sum, difference with m = 5, and difference with
n = 7. An optional eight integer arguments replace the four pairs of
height bounds, in table order and thousandths, for sensitivity tests.
These are upper counts for C. They do not establish existence of a
partner or the exclusion of the remaining ranges.
