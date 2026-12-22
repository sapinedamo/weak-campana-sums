# R17 · The six-full input in signature (2,4,6)

Under the paper's comparison and local hypotheses, the stated finite calculations and **the averaged mixed reflection rule S**, every remaining primitive sum has **A > C with both inputs odd**. In particular 4 divides A + C. The two even-input sum branches left in R16 are excluded. The signature remains open.

Here A is fourth-full, C is six-full and J is powerful. The inputs are positive and coprime. Write a = log₂ A, c = log₂ C, m = v₂(A) and n = v₂(C). The [paper section](section.tex) states the precise hypotheses. S is assumed throughout the sum conclusions. The new C − A restriction is independent of S.

## What changed

| Case | R16 | R17 |
| --- | --- | --- |
| A + C, A > C, m = 5 | 83 ≤ a < 93.79 under S | Excluded under S |
| A + C, A > C, n = 7 | 83 ≤ a < 109.12 under S | Excluded under S |
| A + C, C > A | Already excluded under S | Unchanged |
| C − A, C > A | c ≥ 108.861 forces C = y⁶ with y squarefree and coprime to six | Same conclusion for c ≥ 106 |
| A + C, odd inputs | a < 128, c < 118.18 under S | For a ≥ 127.48 or c ≥ 117.50 only A = x⁴ and C = 11y⁶ survive, with 11 dividing y and x ≡ ±2 modulo nine |

In the last row both bases are squarefree and coprime to six. The stronger upper endpoint for C − A comes from a separate later calculation in R17.

## Combined projection under S

The [combined calculation](post.tex) adds the later exclusion of signature (2,4,7), the upper bound c < 108.861 for C − A, and the exact c limits in the supplementary table below. Every remaining C must have an odd prime of order exactly six. Otherwise C is seven-full. The columns are counts of distinct C values within each branch. They can overlap between branches. They give necessary conditions only.

| Index | J | (m,n) | With an order six | Retained C | Exceptional A still possible | C square | C square and A/2ᵐ forced to be x⁴ |
| ---: | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | A − C | (0,0) | 6,929,994 | 6,889,490 | 2,420,874 | 4,420,012 | 3,122,914 |
| 1 | A + C | (0,0) | 751,556 | 744,892 | 307,389 | 183,597 | 0 |
| 2 | A − C | (5,0) | 301,293 | 298,686 | 180,522 | 182,894 | 66,808 |
| 3 | A − C | (0,7) | 253,946 | 253,390 | 73,296 | 0 | 0 |
| 4 | C − A | (0,0) | 165,738 | 165,738 | — | 112,005 | — |

Here exceptional A means A/2ᵐ is outside the fourth powers of squarefree integers. The last column counts retained squares for which the exceptional test fails. In row 2 this forces **A = 32x⁴**. For A > C no exclusion follows just from a square C and this fourth-power condition. For C > A, the separate [paired-factor calculation](../paired/section.tex) excludes every fourth power A when C is a square. In particular this applies to all 112,005 square inputs in row 4.

In row 4 the [later height cut](../top/section.tex) removes 6,745 sixth powers, leaving 166,284 values. The order-six condition removes another 546. Exactly 24,774 retained values have 106 ≤ c < 108.861. All are C = y⁶ with y squarefree and coprime to six. Each requires **4A < C** by the additional ratio test below, independently of S.

## Preliminary projection under S

The two independent enumerations count distinct C values separately in each row. This projection precedes the later R17 exclusion at (2,4,7) and the reduction to c < 108.861 for C − A. Row 4 deliberately keeps the older upper endpoint 109.50. Different rows can overlap. The initial column uses outward-rounded eighth-bit intervals subject to the starting restrictions on c. The retained column is an **upper count** after both height comparisons and lower charges on prime orders. In the last column A/2ᵐ must also fail to be a fourth power of a squarefree integer. Dashes indicate an uncomputed refinement. No partner A is asserted to exist.

| Index | J | (m,n) | Height bounds | Initial C | Retained C | Additional condition on A |
| ---: | --- | --- | --- | ---: | ---: | ---: |
| 0 | A − C | (0,0) | 83 ≤ a < 144.35, c < 137.91 | 46,369,579 | 7,181,267 | 2,519,219 |
| 1 | A + C | (0,0) | 83 ≤ a < 128, c < 118.18 | 4,368,930 | 852,773 | 338,633 |
| 2 | A − C | (5,0) | 83 ≤ a < 115.21, c < 111.88 | 2,034,494 | 311,357 | 190,320 |
| 3 | A − C | (0,7) | 83 ≤ a < 121.54, c < 114.36 | 1,174,413 | 281,011 | 81,191 |
| 4 | C − A | (0,0) | 86 ≤ c < 109.50 | 1,433,987 | 173,029 | — |

For indices 0–3 the following strict upper bounds on (a,c) apply separately to the conditions shown. The last numerical column applies when C falls outside the family in the final column. Each y is squarefree and coprime to six. The extra condition 11 ∣ y applies at index 1. The rational comparisons are in [upper.py](upper.py) and [upper.log](upper.log).

| Index | Additional condition on A | 3 ∣ A | C outside family | Family of C |
| ---: | --- | --- | --- | --- |
| 0 | (134.69, 130.07) | (138.43, 133.10) | (142.16, 135.38) | y⁶ |
| 1 | (117.31, 110.39) | (119.34, 110.95) | (127.48, 117.50) | 11y⁶ |
| 2 | (110.94, 108.52) | (113.38, 110.43) | (112.18, 108.59) | y⁶ |
| 3 | (110.97, 105.73) | (114.98, 108.99) | (119.54, 112) | 128y⁶ |

## Exact pair tests

Across the three tables this directory covers **325,558,334,693 positions**. Of 99,071,063,244 remaining after bit sets, two give powerful outputs. Both are nonprimitive.

A position is an ordered pair after the size, ratio and retained order tests. The next column counts positions after bit sets reject shared small factors, exact first orders and the specified cancellation modulo 27 where applicable. Only the last two columns refer to powerful outputs.

| A + C, A > C | Rows | Positions | After bit sets | Powerful | Primitive |
| --- | ---: | ---: | ---: | ---: | ---: |
| m = 5 | 519 | 3,750,179,236 | 1,374,882,465 | 2 | 0 |
| n = 7, a ≥ 106 | 25 | 28,278,744,823 | 8,249,682,854 | 0 | 0 |
| n = 7, a < 106 | 1,196 | 250,279,210,803 | 72,319,163,708 | 0 | 0 |
| Total | 1,740 | 282,308,134,862 | 81,943,729,027 | 2 | 0 |

The two powerful sums have A = 32(ry)⁴ and C = y⁶. The [witnesses](examples.log) have (r,y) = (91,9353) and (107,8867). In both cases gcd(A,C) = y⁴ > 1. This total covers the new R17 calculations only. The earlier upper interval for m = 5 is covered by [R16](../../new16/five/section.tex).

For C − A the remaining exceptional inputs in the new interval have C = py⁶ with p ∣ y. The comparison and congruence arguments eliminate p = 11, 17, 19 directly. The tests below eliminate 5 and 13.

| p | Band for c | Rows | Positions | After bit sets | Powerful | Primitive |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 5 | 106 ≤ c < 106.8 | 13,357 | 11,233,952,619 | 5,843,977,883 | 0 | 0 |
| 13 | 106 ≤ c < 106.8 | 6 | 107,270,202 | 21,495,904 | 0 | 0 |
| 5 | 106.8 ≤ c < 108.861 | 378 | 13,196,529,725 | 7,033,263,674 | 0 | 0 |
| Total | All bands | 13,741 | 24,537,752,546 | 12,898,737,461 | 0 | 0 |

For the 24,774 bases with 106 ≤ c < 108.861, the test with C = y⁶ uses D = 65,536 and t = A/C. As C is odd, Dt cannot equal 21,845. The [two exact ratio grids](pure.py) cover Dt > 16,383. The upper ratio conclusion requires the paired-factor exclusion and the top height cut. It does not require S or the exclusion at seven.

| C − A, C = y⁶ | Rows | Positions | After bit sets | Powerful | Primitive |
| --- | ---: | ---: | ---: | ---: | ---: |
| 21,845 < Dt | 169 | 4,518,695,205 | 826,897,010 | 0 | 0 |
| 16,383 < Dt < 21,845 | 719 | 14,193,752,080 | 3,401,699,746 | 0 | 0 |
| Total | 888 | 18,712,447,285 | 4,228,596,756 | 0 | 0 |

## Arithmetic and independent checks

- [core.py](core.py), [direct.py](direct.py) and [lcost.py](lcost.py) use rational enclosures for the scalar comparisons, logarithms, cubic roots and local order costs. The grids round budgets up and costs down. Assertions must remain enabled.
- [budget.py](budget.py), [nseven.py](nseven.py) and [lower.py](lower.py) generate the sum grids. [five_shape.py](five_shape.py) and [shape_extra.py](shape_extra.py) generate the difference grids. Every input row can be regenerated from these scripts.
- [run.cpp](run.cpp), [run7.cpp](run7.cpp), [base.cpp](base.cpp), [fast2.cpp](fast2.cpp), [fast3.cpp](fast3.cpp) and [shape.cpp](shape.cpp) perform exact searches. A powerful odd remainder is v³w² with min(v,w)⁵ at most that remainder. Square and cube classes select admissible smaller factors, followed by integer divisibility and GMP root checks. Grouped residue arrays evaluate the classes of a sum or difference by two offsets.
- [audit.py](audit.py), [audit7.py](audit7.py), [audit_lower.py](audit_lower.py) and [audit_shape.py](audit_shape.py) independently count input values and ordered positions, using a second decomposition of C or summing over y first. They verify domain coverage and counts. They do not rerun the powerfulness test independently.
- For each list bound the small controls cover all 50,000 odd inputs below 100,000, including 236 powerful integers. A further 20,000 constructed positives and 20,000 constructed negatives of exact order one at 131 exercise the large-number tests.
- [cases.py](cases.py) generates the comparison table for the five residual branches. [counts.cpp](counts.cpp) adjoins one prime power at a time. [audit_cases.cpp](audit_cases.cpp) splits the odd part of C into d times a sixth power, with the sixth-power base supported on primes of exact order six outside three. Their five records agree in the preliminary pass and in the [combined pass](post_counts.log). In the latter pass the first implementation tests the exponents and uses ceilings on the odd part of C. The second tests the residual factor d and uses inclusive whole-number bounds on C.

## Reproduction

Run in this directory using Python 3.10 or newer, a 64-bit GNU C++17 environment with unsigned 128-bit integers, OpenMP and GMP. The programs in this directory run on CPUs. The fast check regenerates the grids, recomputes comparison constants and reconciles the row counts and output ledgers.

```bash
sha256sum -c SHA256SUMS
python3 -B verify.py
```

To repeat all searches, controls and independent counts from source and compare the resulting logs byte for byte, run the full replay. This takes considerably longer than the fast check.

```bash
OMP_NUM_THREADS=4 ./replay.sh
```

To export the combined C values for a single branch, replace the argument 1 with an index from 0 through 4. The second output field is 1 when the additional condition on A also survives the projection. For index 4 it is always 0 because that refinement was omitted.

```bash
g++ -std=c++17 -O3 -DPOST audit_cases.cpp -lgmp -o audit_cases
./audit_cases 1 < cases.txt > odd-sum-C.txt
```

For the preliminary projection, omit `-DPOST`. To recheck all five combined exports without storing their full text, run `python3 -B exports.py ./audit_cases` with the combined executable. The [export manifest](exports.log) records the row counts and SHA-256 digests. This check reads every submitted value, tests the height endpoints and dyadic orders, and counts squares by exact integer roots. The [verification output](verify.log) records the grid digests and both sets of comparison counts.
