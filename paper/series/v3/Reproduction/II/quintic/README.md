# Simultaneous restrictions at three and five

This test belongs to the conditional high-height result for two five-full
inputs. Its inputs are the explicit inequalities in §171 of the cumulative
manuscript, the finite reductions used there and the archived list at
new18/five/remaining.csv.gz in revision 6d09ecc6be2cd8f7e31a5519e29ad70a4b81c2dc.
It does not verify the global hypotheses or the earlier searches.

## Reproduction

Use Linux x86-64, Python 3.11+ with NumPy, GCC with OpenMP and libgmp-dev.
Keep assertions enabled. Set ROOT to a checkout containing new17 and new18.
Run in a temporary copy of this directory. The full filter uses CPU threads.
There is no GPU or floating-point requirement for the search.

~~~sh
export ROOT=/path/to/weak-campana-sums
python3 -B signed_windows.py "$ROOT/new18/five" > fresh.windows
cmp fresh.windows windows.txt
python3 -B count_windows.py
g++ -O3 -std=c++17 -march=native -fopenmp signed_filter.cpp -o filter -lgmpxx -lgmp
OMP_NUM_THREADS=6 ./filter < windows.txt > fresh.results
cmp fresh.results results.txt
g++ -O2 -std=c++17 -fopenmp -fsanitize=undefined -fno-sanitize-recover=all positive_controls.cpp -o positive -lgmpxx -lgmp
./positive > fresh.controls 2>&1
cmp fresh.controls controls.log
~~~

## Files and checks

Each row in windows.txt consists of the even side, X, Y, band index i,
u minimum, u excluded upper endpoint, and two inclusive endpoints for |w|.
The height band is [144+i/8,144+(i+1)/8). The generator imports the existing
interval routines in new18/five and new17/large. It reads the ordered factor
pairs, retaining the cases where three divides A and five divides the
powerful output. It uses the outward-rounded bounds of §171 for both signs.
Only side C has a split within the file, with the 43 rows of exceptional
factors divisible by three followed by the 92 others.

Each results.txt row contains the even side, X, Y, number of retained
bands, number of u rows, number of signed positions, survivors at 83,
survivors presented for exact GMP testing after 211, and actual squares.
The signed variable w equals v for a sum and -v for a difference.
One CRT class for w includes both signs. Coprimality of u with 5XY and
squarefreeness of u are tested up front. It is safe to omit squarefreeness
of v and most gcd tests because the surviving set is then a superset.
A modular rejection requires either nonresiduosity or a shared prime.
The progressions are signed, so the code uses floor division for negative
endpoints. Mask construction includes zero as a possible square.
The two groups of moduli are all primes from 7 through 83 and all primes
from 89 through 211. Masks are cached between consecutive identical steps
and coefficients. The original batches used the same masks rebuilt for
each factor pair. Only the cache and the explicit return from main differ
in the portable replay source.

The second count uses u = t z, with t the forced product of two and three
if present in u. For fixed u mod 5 the allowed z is a unit residue modulo
10 or 40. An independent inclusion-exclusion over primes in 3XY and
Moebius inversion for squarefreeness count those z. Multiplication by
the signed progression counts gives the test total for each band.
No modular square masks are used by this counter. Fourteen artificial
positive controls exercise both signs for every combination of step
and Y, including the exact GMP square predicate. They need not be
five-full. The numerical routine in the controls uses a floating
approximation only to choose a starting value for constructing a square.

The result concerns only the intersection 3 | A and 5 | J. In particular,
the remaining cases for 5 | J with 3 not dividing A are not covered.
