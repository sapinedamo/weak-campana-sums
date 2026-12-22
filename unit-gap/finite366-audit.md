# Independent CPU checks for Erdős problem 366

## Arithmetic search

The checker in `audit.cpp` enumerates all cube-full integers which are not cubes in the specified half-open intervals. It uses the unique decomposition $A=z^3u^4v^5$ with $u,v$ squarefree and coprime to each other. No restriction is placed on the prime divisors shared by $z$ and $uv$. The case $uv=1$ is precisely the cube case and is treated separately by the perfect-cube calculation. This differs from the original increasing-prime recursion in Lemmas 26.4 and 27.2. Here the outer loops run over $v$ and $u$ using a squarefree sieve. Each endpoint for $z$ is corrected by integer comparisons. If $L$ is a strict upper endpoint, $z$ runs through the positive integers up to the integer cube root of $(L-1)/(u^4v^5)$, with the same lower-endpoint subtraction.

For each $J=A\pm1$, an unsigned 128-bit reciprocal test removes exact order one at small primes. For odd $p$ the least nonnegative residue $r$ of $Jp^{-1}$ modulo $2^{128}$ satisfies $p\mid J$ exactly when $r\le\lfloor(2^{128}-1)/p\rfloor$. In that event $r=J/p$ and a second application tests divisibility by $p^2$. The prime two is handled directly. All enumerated products fit in 128 bits. For $h\le84$, the fifth power of every prime under consideration fits as well.

The remaining values pass through a GMP product and remainder tree in batches of 1,024. It computes $d=\gcd(J,\prod_{p^5\le2^h}p)$ exactly. Reject unless $d^2\mid J$ and remove every factor supported on $d$. A divisor of bit length over 43 already has square larger than the endpoint. Any remaining cofactor has at most four prime factors with multiplicity. Indeed, five factors each larger than $2^{h/5}$ would exceed $2^h$. A powerful cofactor must thus be a square or a cube, since the possible nonempty multiplicity partitions are $2,3,4,2+2$. These tests include 1. Floating-point estimates for roots are only starting guesses, with both inequalities corrected in exact integer arithmetic.

## Numerical checks

The independent checker in `cutoffs.py` uses rational intervals, the odd logarithm series through degree 83 with its geometric tail, exact clipping of integrals, and Machin's formula with a harmonic sum for the cost constant. It verifies the numerical consequences of the indicated local bounds, without assuming that the analytic inputs have been proved.

- Degree 24. The checker recovers the two ordinary gains, the upper cost, and every dyadic and ternary loss in §32. From the printed outward coefficients it recovers $\log_2 A<87.351$ in general and $\log_2 A<82.985$ for noncubes. No use of the optional three-twist improvement is needed to reduce noncubes to $2^{83}$.
- Degree 48. The checker recomputes all 360 dyadic bin scores and the 15 resulting loss values, all seven ternary loss values, and the unit-gap rows of the bad-prime inequalities. The resulting comparisons are $C_{81}<20.560$ and $81(s-1)\log2>20.569$. The proof uses the original threshold 81 to estimate the real contribution.
- The finite CPU computation and interval calculations alone do not prove the required spectral comparison, its applicability, or the local inequalities.

## Reproduction

Use a 64-bit Linux build with GCC, OpenMP, GMP, and Python 3. Keep assertions enabled.

```sh
g++ -std=c++17 -Wall -Wextra -O3 -march=native -fopenmp audit.cpp -lgmp -o audit
export OMP_NUM_THREADS=7
./audit 84 0 --count
./audit 60
./audit 83
./audit 84 83
python3 controls.py
python3 cutoffs.py
```

The direct control in `controls.py` marks prime-power divisibility for every integer through $2^{21}$. Its counts at heights 16, 19 and 21 agree with the search, including the small-prime filter and coprime remainder counts. It independently confirms 8 and 12167 as the only cube-full inputs with powerful successors in that range, and no powerful predecessors.

## Completed CPU replay

| Noncube interval | Inputs | Both signs | After 32 primes | Coprime to the primorial | Powerful neighbours |
| --- | ---: | ---: | ---: | ---: | ---: |
| $1<A<2^{83}$ | 769,444,476 | 1,538,888,952 | 487,101,172 | 158,265,436 | 0 |
| $2^{83}\le A<2^{84}$ | 200,708,436 | 401,416,872 | 127,102,398 | 40,805,621 | 0 |
| Total | 970,152,912 | 1,940,305,824 | 614,203,570 | 199,071,057 | 0 |

The primorial uses each row's upper endpoint. The coprime counts therefore need not match a single run using the larger primorial throughout. The noncube total plus the $2^{28}-2$ exact cubes strictly between 1 and $2^{84}$ is 1,238,588,366, matching Lemma 27.2. The two CPU passes ran for 183.516 and 51.663 seconds on seven OpenMP threads. The separate perfect-cube test from Proposition 26.6 is needed to join the two parts of the verification.
