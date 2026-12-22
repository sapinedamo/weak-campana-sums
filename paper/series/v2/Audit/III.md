# Paper III • Review record

This article combines 07, 08, 16, 17 and 18 with selected bounds from 20, including notation and local calculations from Sections 25–27 of the cumulative manuscript. All relative constants are reset in Section 5. There are no claims of priority or complete formal certification.

## Evidence and limits

The local copies of OpenAI's December 14 absolute spectral-height paper, Theorem 3.3 and equations (3.8), (10.5)–(10.9), Theorem 10.2 and Lemma 10.3, and its progression paper, Section 15, were inspected. These statements remain external inputs. The existence of a common realization meeting every local hypothesis and the full analytic proofs require independent specialist review. The unit specialization is separate from the uniform variable-gap input.

The primary public records of DeLise and justin confirm the prior two-pair conclusion. The latter's Corollary 2, abstract, local work on pp. 7 and 13, and Appendix A give comparisons and cutoffs. Ercan, Theorems 5, 8 and 9, Pham's length-three argument, Plymesser's all-length claim and the author's 2612.03045v2, Theorem B(b) and Section 3, were checked for overlap. DeLise's numerical claims and description of Lean scope were read in his abstract. Jain's range is reported as historical, supported by the record and citations in both prior works. The original Zenodo download was inaccessible via the bibliographic tool. No argument needs that search. These checks cannot establish exhaustive priority.

## Result-level review

| Result | Premises and dependencies | Proof checks and exceptional cases | Status and attribution |
|---|---|---|---|
| A | H48, 5.5, 5.8 | Compared both signs, common factors and K=1, rounded slopes upwards | Conditional. Smaller intercept and a larger exponent than justin |
| B | Two alternative rows, 4.1 and 6.1, or 5.5 and 5.7 | Distinguished numerator and larger endpoint. Noncubes have at least one order above three | Conditional. No enumeration in either row |
| C | F88, 6.4 and either comparison at unit gap | Checked ordered pairs, v3 of both successors and the unit | Prior result of DeLise and justin. Finite computation and conditional extension |
| D | U(T), 7.1 and unique factorization | Verified the strict cutoff for x squared, parity and both prime cubes | Elementary transfer. Compare Pham, Plymesser and the earlier power-sum paper |
| E | U(T), 8.1 | Checked the two initial powers, order, divisibility recursion and odd bases | Qualitative transfer only. Ercan supplies stronger quantitative results |
| 3.1 | Absolute joint Witt inputs, zero weight | Checked truncation at depth 1, pair order, middle-first evaluation and third congruence | Local argument under the stated rules. DeLise supplies the pair method |
| 4.1 | H24, 3.1, 4.2, 4.3 | Checked special prime cases, clipped minima, the noncube split and 30 cells in degree24.py | Conditional. Hotta's map and the rational spectral comparison |
| 4.2 | Two Witt digits | Checked bounds for all three terms, allowing zero inputs and cancellation | Local calculation |
| 4.3 | Common shifted kernels, 3.1, 4.2 | Reviewed endpoint minima for 22, last pivot for 121 and proximity to an integral scalar | Local under the stated kernel rules. Joint realization subject to review |
| 5.1 | Independent orders, relative frame, two metrics | Compared coefficient change and the stable auxiliary test with cited formulas | Explicit hypothesis. Full external proof outside scope |
| 5.2 | Relative frame (5.1) | Each recursion removes an off-target positive entry. Checked zero terminal case | Deterministic valuation bound under the frame rules |
| 5.3 | 5.2 and exact depth c | Verified the need for equality of column depths and enlargement of the final bin | 360 exact dyadic tests passed. Lower depth alone would not suffice |
| 5.4 | Local part of 5.1, 5.2–5.3 | Recomputed 15 dyadic rows and seven ternary losses, denominator poles, reduced orders 1 and 2 and the omitted-bonus branch | Conditional local specialization. Compare justin and Hotta |
| 5.5 | H48, 5.4 and tame coefficient estimate | Checked beta > 2 and v(K) >= v(g) >= 2 on common support. Content cancels with the same sign as in (5.3) | Conditional. Credit to justin for the cover and gap weights |
| 5.6 | 5.5 at K=1, 6.3 | Finite bound exceeds analytic threshold. The two solutions have the same sign | Prior classification, conditional on analytic and finite inputs |
| 5.7 | 5.4 and 5.5 | Recomputed thresholds 77, 79 and 80. Savings are taken at disjoint primes | Conditional and checked numerically |
| 5.8 | 5.4, 5.5 and 5.7 | Verified all 14 rows and tail comparisons at 12 and 15, decreasing secant and short-order allowance | Conditional and checked numerically |
| 6.1 | OpenAI 3.3 and Section 2 in the rational model, 4.1 | Checked nonrationality test, positive heights and shift normalization | Conditional within the stated spectral model |
| 6.2 | OpenAI 10.2 and 10.3, 5.4–5.5 | Checked denominator 2, discriminant 12, singleton instability argument and removal of both bonuses | Conditional. The 85-bit margin exceeds 0.1267 |
| 6.3 | Exhaustive signed run and elementary parametrization | Audited unique squarefree decomposition, four-factor residual, CPU cube factorization, archived hits and program records | Finite computation. No GPU execution was claimed for the revision |
| 6.4 | 6.1 or 6.2, and 6.3 | Checked both bounds against 88 bits and handled the lower range | Conditional classification. No priority |
| 7.1 | x > 1 | gcd(x,x squared minus one) = 1, including x=2 | Elementary |
| 7.2 | D and U(T) | Checked m=1,2,3 and strict m=87 endpoint | Finite or conditional. Earlier work reaches exponent 1082 |
| 8.1 | Odd p with simple valuation | Checked nonvanishing of the geometric quotient modulo p | Elementary |

## Reproduction

Run the unit-gap archive verifiers with assertions enabled, then run gap_profiles.py with the unit-gap directory as its argument. The additional script cross-checks the propagated valuation table, higher-order constants and signed gap bounds using the archive's rational library. The three CPU sieve controls use the direct factor sieve and cover 16, 19 and 21 bits. The replay logs give the exact ranges freshly executed. No finite test checks the global analytic premise.

Figures include the earlier simultaneous-reading diagram, fixed-gap plot, unit-bound comparison and the measured-share panel. Historical points outside the new proofs are explicitly identified. The jet panel about a different signature belongs in the separate signature paper.

## Supplementary CPU replay

The three disjoint runs of `audit.cpp` used arguments `81`, `84 81` and `88 84`. The logs are `noncubes81.log`, `noncubes81to84.log` and `noncubes84to88.log`. The last run reproduced all the counts in `unit-gap/records/upper.log`, including 1,480,732,302 noncubes, 2,961,464,604 signed tests, 937,828,538 survivors of the small-prime filter, 287,370,351 coprime cases and zero hits. The thread count and elapsed time differ.

Together the runs checked all 2,450,885,214 cube-full noncubes strictly between 1 and 2^88, with 4,901,770,428 signed tests and zero hits. Exact integer cube roots give 676,414,962 additional nontrivial cubes, agreeing with the archived total of 3,127,300,176 inputs. The independent `degree24.py` check covered their bases through the larger cutoff 2^30 (exclusive), finding only 2 and 23 with sign +1. This CPU replay supports the finite input F88 independently of re-executing the CUDA program. The spectral hypotheses are unchanged.

## The signed-sum restriction in Proposition 10.1

Keep the hypotheses from M §24 separate from the unit classification. The latter excludes the unit term. At order 101 the older odd row at 64 forces the term below the smallest eligible odd prime power. The height bound excludes the simultaneous presence of two distinct primes. At order 128 the even row gives the strict upper cutoff of 159 on the exponent of two. The script [sum_orders.py](../Reproduction/III/sum_orders.py) checks the four strict margins using positive rational partial sums of the logarithm series. The support restriction has no bearing on existence at smaller orders. The two lemmas behind the imported estimates are traced in [Notes.tsv](Notes.tsv).

The revised attribution and scope table is in [Coverage.md](Coverage.md). The variable-gap verifier was repeated and its output matched the saved log. The 88-bit CPU replay described above belongs to the initial consolidation. No new GPU run was needed for this revision.
