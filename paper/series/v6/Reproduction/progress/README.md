# Paper IV. Relative bounds and searches by pairs of coefficients

The progression profile and its arithmetic are in `bounds.py`. The file extends the rational interval and Witt propagation routines of `unit-gap/degree48.py`. It uses the order profile (52/5, 13/5, 9) and simple-centre weight .1734 per unit of contact at the good primes. The analytic conclusion assumes the relative independent-orders comparison for this profile. The script verifies the numerical consequences and does not prove that comparison.

The C++ computations are finite integer searches. Run from this directory on a 64-bit host with GNU C++17, OpenMP and Python 3.11 or later. Keep assertions enabled. To reproduce every reference log in this directory use

~~~sh
OMP_NUM_THREADS=3 bash run.sh
~~~

The four columns in the input files are d, a=gcd(x,d), the strict binary exponent H for x/a, and the cutoff K on the two squarefree coefficients. The search uses groups of rows.

- `initial.txt` covers d from 1 through 12 and d=16.
- `even.txt` covers d=14,18,20,22.
- `odd.txt` covers d=13,15,17,19,21,23.
- `uniform.txt` repeats the rows with H below 64 at the larger value H=64, with K=16384 throughout. This overlaps earlier ranges.
- `odd64.txt` repeats the six large odd tails at H=64 with K=131072. Combined with the bounded pair results at larger H, it gives independent coverage through the common cutoff.
- `control.txt` supplies the positive example with d=24.

The bounded part is in `pairs.cpp`. It enumerates ordered pairs of squarefree coefficients, tests the continued-fraction convergents or the full bounded set of signed combinations for the small discriminants, then uses exact prime removal and integer roots. The logs give the pair count, count of nonsquare products below the threshold, number of convergents, number of visits to the three-term test and number of hits. Only the control has a hit.

The complementary large coefficients for the initial, even and uniform rows are tested in `tail.cpp`, using the character filter adapted from `paper/series/v2/Reproduction/Progressions/extra/eleven.cpp`. Counts include the number of squarefree bases b and multipliers y, visits to each of the two positions after the preliminary tests, first surviving neighbours and hits. Repeated visits are possible. The even-row output is named `tail.log`.

The independent program `audit.py` checks the pair counts by Möbius inversion, then checks the complementary counts by fixing y instead of b. Its optional `--uniform` mode covers the additional 64-bit checks. The program `odd_count.py` independently reconstructs the six domains with b>131072 for the odd rows. Its optional argument is the path to the completed end-coefficient log with columns d,H,K,B,coeff,raw,admitted, followed by the search results and timing.

The six actual large odd end-coefficient tests are separate from this directory. Their results are needed in addition to the counts in `odd_count.log`. No conclusion about those integers follows from a count alone.

## The equality case

The script extend.py also checks the height inputs for d=24. The source eq.cpp allows the two gcd cases to have different hit counts. The program equality.py verifies that these are the only two source changes, recomputes the domain sizes, checks the unique retained coefficient pair and verifies that its three terms are squares. The search at gcd 4 is deliberately enlarged to 64 bits. At gcd 8 divide each entry by two and use step 12.
