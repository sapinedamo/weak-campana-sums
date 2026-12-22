# R17 · Two exceptional factors at (2,5,5)

The paper assumes the signed reflection rule S and the indicated rational and local comparisons. Both signs of the powerful output are included. All logarithms in this note are binary.

| Quantity | R16 with S | R17 with S |
|---|---:|---:|
| Strict upper bound for h | 149.223 | 149.218 |
| Strict upper bound for h when 5 divides J | 148.389 | 148.263 |
| Strict lower bound for d at h ≥ 144.06 | 15.795 | 15.991 |
| Strict upper bound for d, C even | 51.312 | 46.114 |
| Strict upper bound for d, A even | 46.008 | 37.143 |
| Coefficient pairs before the signed search, C even | 20,230 | 16,920 |
| Coefficient pairs before the signed search, A even | 5,447 | 1,722 |

For the last four rows the threshold is h ≥ 144.06. Here h = log₂ A, d = log₂(A/C) and A > C. The lists record necessary conditions. This section leaves the general signature open.

## Factor lists

Write A = X u⁵ and C = Y v⁵. Each factor X or Y includes the entire contribution of the prime 5 and every other prime of order at least six on that side. Thus u and v are squarefree and coprime to 5XY. This representation distinguishes different actual exponents giving the same fifth-power-free coefficient.

The compressed CSV `factors.csv.gz` has fields `even_input,X,Y,a_A,a_C`. In the last two columns each exponent is reduced modulo five. Both signs use the same list. It contains 18,474 ordered pairs with C even and 1,846 with A even before the final search. In particular, `a_A = 1` allows X to be a nontrivial fifth power.

## Reproduction

Run these commands from this directory with Python 3.10 or newer and assertions enabled.

```sh
python3 verify.py
python3 verify.py --real
```

The first command verifies the scalar inequalities, the bounds obtained from the supplied real integers, the dyadic and ternary scores, two enumerations of the factor pairs, both signs of the congruence tests and the decompressed CSV. The second also regenerates all six real mesh integers. Use `--lists` to write the compressed list before comparing the bytes. The full output is in `verify.log`.

- `scalar.py` implements the R15 rational logarithm enclosures and allows the endpoint L = 5.
- `mesh.py` uses the R15 integer method with real ranges and powers chosen in R17.
- `profiles.py` specifies every weight, including the extra first reading at three.
- `joint.py` partitions the dyadic integral at every encountered affine crossing, with a zero long weight and an upper quotient on the applicable pairs.
- `section.tex` gives the derivation and all conventions for the ceiling and factor tests.

## Signed search above the product cutoff

For the large exceptional factors, the search keeps the complete ordered pair (X,Y), then varies u and the signed multiplier w = ±v. The square condition modulo 8 leaves a single progression in w for each parity. Integer powers bound the windows. Each candidate in a window must pass all square and coprimality tests. The first 19 periodic masks process 8,192 progression indices at a time. Every remaining position is checked through the prime 193, followed if necessary by an exact GMP square test.

| Even input | Pairs tested | Signed positions | After the masks | Reaching GMP | Squares |
|---|---:|---:|---:|---:|---:|
| C | 14,608 | 147,169,341,733,684 | 180,557,906 | 12 | 0 |
| A | 1,188 | 57,222,532,003,267 | 70,164,694 | 5 | 0 |
| Both | 15,796 | 204,391,873,736,951 | 250,722,600 | 17 | 0 |

The counters include both signs and cover 37,168,014 integer windows. The original highest band applied the periodic filters sequentially. The replay program fuses their intersections and skips impossible residue rows.

Each ordered factor pair occurs in a single band in `signed.csv`. Its bounds are lower inclusive, upper exclusive on log₂(XY). Each job digest covers the exact integer input file. The file is empty when the bounds leave no valid window in that band.

In a record with X = m t⁵ and m = a_A, the first two fields are m and tu. In the top band XY ≥ 2^84, t = m and the second field stores u instead. The last two fields are inclusive lower and upper limits for the magnitude of w. Each checksum sums m times the signed multiplier plus the fifth-power base in the job file over the positions surviving the first 19 masks, modulo 2⁶⁴.

| Even input | Remaining product bound | Remaining full pairs | Remaining coefficient pairs | R16 coefficient pairs |
|---|---:|---:|---:|---:|
| C | XY < 2^64 | 3,866 | 2,844 | 20,230 |
| A | XY < 2^54 | 658 | 551 | 5,447 |

Counting each parity separately, the list of necessary coefficient pairs shrank from 25,677 to 3,395, a reduction of 86.78%.

The final list `remaining.csv.gz` uses the same fields as `factors.csv.gz`. Deletion precedes projection to the coefficients. The search excludes products at or above the two cutoffs for h ≥ 144.06. The unresolved part includes the remaining squarefree multipliers and lower heights.

### Replay options

```sh
python3 replay.py
python3 replay.py --windows
python3 replay.py --controls
OMP_NUM_THREADS=2 python3 replay.py --full
```

The default checks the digest of `signed.csv`, reads the recorded counters, verifies that the intervals cover the indicated exceptional products exactly once and compares the remaining list. It does not rerun the sieve. Its output is in `replay.log`.

The `--windows` option regenerates every job digest and window count. The run in `windows.log` matched all 76 integer input files and their progression counts. The rows in the manifest include 67 for even C and nine for even A.

The `--controls` option builds the C++ programs and compares their masks with direct arithmetic, using synthetic inputs that include squares of both signs. In the pure sixth-power band these examples deliberately have common factors larger than 193. They exercise the final square test outside the primitive problem. All twelve variants reproduced `controls.log` with and without the undefined behavior sanitizer.

The `--full` option combines these checks and reruns every search, comparing the complete console record to `signed.csv`. Use `--lists` to regenerate the remaining list.

The compiled checks require C++17, GMP including its C++ interface, and OpenMP with the default build options. The compiler and flags can be set with `CXX` and `CXXFLAGS`. The program uses ordinary integer operations and compiler vectorization. The run used Linux CPU workers. A complete replay can take tens of minutes on a few recent cores. The checks certify the finite computations conditional on the mathematical bounds developed in the paper. They do not formalize those bounds.

## The upper height range and divisibility by three

Each row uses its lower height as the left endpoint of the convexity test. The final two columns also require 3 to divide A. This excludes 3 dividing Y. When 3 does not divide X the condition forces order five at 3, so the search can charge the corresponding extra term on A.

| Even input | h at least | Full pairs | Coefficient pairs | Full pairs if 3 divides A | Coefficient pairs if 3 divides A |
|---|---:|---:|---:|---:|---:|
| C | 144.06 | 3,866 | 2,844 | 1,922 | 1,468 |
| C | 148.263 | 3,673 | 2,744 | 1,808 | 1,408 |
| C | 149.20 | 3,631 | 2,718 | 1,783 | 1,392 |
| A | 144.06 | 658 | 551 | 336 | 299 |
| A | 148.263 | 605 | 508 | 316 | 286 |
| A | 149.20 | 594 | 500 | 313 | 284 |

Run `python3 focus.py` after the basic checks to reproduce these counts.

### Residues after removing the large products

Here we first restrict to 5 not dividing XY and then project to the coefficients. An entire fifth power of 5 in X or Y would be invisible in the coefficients. The three numbered columns count ordered coefficient pairs together with ordered input residues modulo 25 for either fixed sign. Column I imposes a square residue for J. Column II also excludes the three ratios from R16. Column III also excludes 5 dividing J, as required at h ≥ 148.263.

| Even input | h at least | Unit coefficients after filtering XY | I | II | III |
|---|---:|---:|---:|---:|---:|
| C | 144.06 | 1,850 | 12,524 | 10,308 | 8,884 |
| C | 148.263 | 1,789 | 12,090 | 9,952 | 8,596 |
| C | 149.20 | 1,777 | 12,014 | 9,892 | 8,540 |
| A | 144.06 | 388 | 2,620 | 2,162 | 1,870 |
| A | 148.263 | 362 | 2,444 | 2,014 | 1,742 |
| A | 149.20 | 357 | 2,414 | 1,988 | 1,716 |
