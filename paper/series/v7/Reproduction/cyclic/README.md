# Reproducing the finite tests on powerful sums

Use GNU C++17 on 64-bit Linux with OpenMP and unsigned 128-bit integers. Keep assertions enabled. Set the thread count to suit available memory and cores. The code uses only integer arithmetic for decisions.

```sh
g++ -O3 -std=c++17 -march=native -fopenmp boundary.cpp -o boundary
export OMP_NUM_THREADS=6
for args in '0 0 72' '4 4 56' '4 6 62' '5 10 88' '5 5 68' \
            '5 6 72' '5 9 87' '6 6 72' '6 6 80' '6 7 84'
do
    ./boundary $args
done >fresh.log
cmp fresh.log boundary.log
```

Each command takes the two fullness thresholds and the strict bit bound on the two inputs. The pair of zeros denotes the enlarged class in which a positive prime order is admissible if at least six or divisible by its prime. The table in the paper and these ten cases specify the tested inputs.

The first pass tests outputs after stripping prime factors through five, using necessary square and cube residue conditions. The second indexes signed congruences by prime squares and strips through the indexing prime. Both passes remove pairs sharing one of the first 64 primes before stripping, then apply a full gcd test to each successful output. Equal inputs are skipped because the only primitive possibility is the pair of units. Its sum is two and its difference is zero.

The log gives the input cardinalities, the number of indexing primes starting at seven, the number tested in the first pass, the number of signed matches before the common-prime filter and how many survived it in the second pass, and hit counts for each pass. Final records list the first input, the sign and the second input in that order. Repeated detections count once in the final set. The computations concern only the specified finite boxes and do not establish the analytic comparisons.

## Rational height bounds

Run `python3 dihedral.py | diff -u dihedral.log -` with assertions enabled. The script uses rational intervals to verify the six rows of the dihedral comparison and the additional height bound of 70.49.

## Small squarefree parts

Build with `g++ -O3 -std=c++17 -march=native -fopenmp smallq.cpp -o smallq` and run `./smallq 27 | diff -u smallq.log -`. This enumerates the necessary progressions for the squarefree part below 211. The resulting exclusion is finite. A separate height bound is needed to put a putative solution in the search range.
