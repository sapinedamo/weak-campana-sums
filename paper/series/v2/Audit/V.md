# Review of Paper V

The starting texts were the notes on signed twists, sixth powers, dihedral orders, equal powers and the arithmetic derivative. The cumulative manuscript at revision 6d09ecc is denoted by M. Its local source and the Git object were byte-identical. The paper relocates the symmetric six-full search to a separate section. The primary equal-power assertion for exponents at least six now uses a direct computation on exact powers only. The separate, larger two-pass searches remain premises of the extended assertions.

## Proof review

All rows below refer to the numbering in the merged manuscript. The notes record the scope of the checking performed. They are neither formal certificates nor a claim of exhaustive bibliographical priority.

| Result | Assumption and dependencies | Argument and checks | Status or remaining issue |
| --- | --- | --- | --- |
| A at five | 2.1, 4.1 and Section 5 | Checked the linear-factor interval, both signs, the factor five, the squarefree cutoff and all four ratio bounds. Repeated both prime-cube progression searches. | Conditional on the height and local estimates and large signed run. |
| A above five | 2.2 and 6.3 | The greater input is strictly larger. Under the estimate its binary height is below 67. Tested 1,830,697 triples and both signs directly. | Conditional on the dihedral comparison, independent of 9.1. |
| B | 2.3 and A at five | Checked the four disjoint exponent regimes, unit, signs, the two impossible dyadic orders and the two possible output types. Compared M 68.7, 73.5, 92.1, 161.2, 163.4 and 172.1. | Conditional. The odd-base fourth-minus-sixth orientation remains open for powerful nonsquares that are not cube-full. |
| C | 10.1 and 10.2 | Both cyclotomic factors retain their odd order after multiplication. | Unconditional, with no priority claim for the classical descent. |
| D | 2.2 and 9.1–9.3 | Checked the list of exceptional orders, including the derivative subclass. | Conditional, extended searches reported only. |
| E | 11.1 | Threshold tested at zero valuation and at the first omitted binomial coefficient. | Unconditional. |
| F | 2.4 and 12.1 | Both signed enumerations repeated using integer tests. | Conditional on the cyclic comparison. |
| 4.1 | Primitive signed bases | Congruences modulo the linear factor and modulo 25, exact coprimality after removing five. | Elementary. |
| 6.1 | Local slots in M 25.1 | Reconciled the two masses and dyadic pattern with M 38.1. | Assumes simultaneous realization of the local comparison. |
| 6.2 | 2.2 and 6.1 | Restored the definitions of the metric, content, distinct marks, upper scalar cost and measured depths. | Comparison and derivative rules retained as inputs. |
| 6.3 | 6.2 | Recomputed the piecewise integrals, mass, six dihedral ceilings and worst-case ceiling by floating-point substitution as a diagnostic. | The rational enclosure method is described in the text. No independent interval implementation claimed. |
| 9.1 | Reported full-integer searches | Verified the square or cube residual test and regenerated the ordinary 72-bit input size. | Large pair tests retained as reported. |
| 9.2 | 9.1 and dihedral local rules | Rechecked the two additional orders, list and ordering of the least prime powers. | Enlarged list regenerated, paired search not repeated. |
| 9.3 | 9.2 and new local cases | Reviewed the reduction modulo three and the cases at two. Regenerated 126,424 inputs. | Extended comparison and final pair search remain inputs. |
| 10.1 | Standard elliptic-curve group law and finite generation | Reviewed both kernels, index, negative valuations and exceptional classes. | Classical two-descent. |
| 10.2 | 10.1 and Nagell–Lutz | Verified the reduction of the negative square class modulo three, divisor bounds and both values at the last pair. | Unconditional. |
| 11.1 | Uniform column mean | Compact feasible set, determinant test, negative and zero exponents, first-order entropy. | Elementary. |
| 11.2 | Approximate derivation rules and 11.1 | Product error and division by the differentiated monomial. | Local argument under the stated axioms. |
| 11.3 | Cyclic frame in 2.4 and 11.2 | Restored the two branch coordinates, the common parameter and scalar cost. | Conditional on the local and global tests. |
| 11.4 | Direct flag witness and 11.2 | Checked the split between the ordinary active constructor and direct flag criterion. | The extension has no independent Lean certification. |
| 11.5 | Wild local derivative rules | Restored the slope calculation from M, including both dyadic unit classes. | Conditional on the local flag model. |
| 11.6 | 11.5 and score optimization | Recomputed all 36 cells of the old active-gain diagram directly from the formula and matched their rounding. | Local comparison only. |
| 11.7 | Explicit radicals | Monotonicity by concavity and one-sided radical bounds. | Elementary calculation. |
| 11.8 | 2.4, 11.3 and 11.7 | Checked the distinction between the two orientations for the odd dyadic order. | Conditional. |
| 12.1 | 2.4 and 11.4 | Prime support, monoid generation and two possible cutoffs. Replayed all 113,208 and 1,129,980 signs. | Finite step reproduced. Global inference remains conditional. |

## Sources, figures and computation

The underlying ASH Theorem 3.3 and Beal Corollary 7.3 were checked in the December 14 texts. The latter gives a separate exclusion of cube-full outputs. The earlier equal-power Theorem B(b) and Ercan Theorem 5 were checked against the original preprints. The unit-gap overlap was checked against the DeLise and justin abstracts. The Pham comparison uses the attribution in M and the public abstract. A direct check of all the numerical entries in that preprint remains pending. The Elkies and Goel identity was checked against their paper and both fourth-power identities were independently evaluated by integer arithmetic. No global priority conclusion is drawn.

The old active-gain heat map is re-created with inline TikZ from the local formulas. Plots of other signatures, the unit gap, and the asymmetric support at thresholds six and eleven belong to different comparisons. They are not evidence for this paper's symmetric order-six result.

Compile check_powers.cpp with a C++17 compiler supporting 128-bit integers, leaving assertions enabled. The recorded CPU output is replay.log. The full signed character sieve for 179,066,769,394 positions and the two-pass searches on arbitrary full numbers are not included in this replay. The companion calculation does reproduce the signed position counts, both CRT searches, the order-six list sizes and all arithmetic-derivative cases. No GPU run or formal verification of the manuscript is claimed.

The independent finite program was compiled using GCC 14.2.0 with -O3 and -std=c++17 on CPU, with assertions enabled. In the direct exact-power run the cumulative count at exponent six was 1,605,715 pairs. The total at exponent 66 was 1,830,697. No larger exponent is possible below the strict input bound. The first and last tested larger bases for m=6 were 2 and 2298.

## Checks in this revision

The revision retains every named internal result from notes 04, 05, 13, 14 and 19. The shared descent lemma appears once. The introductory claims are mapped by statement because the old notes each numbered their own introductory theorem A.

| Source | Destination in Paper V | Contribution and limits |
| --- | --- | --- |
| 04, Signed Twists | Lemma 10.1, Proposition 10.3, Theorem 10.4, Corollary 10.5 | The oriented point with reduced coordinates forces an infinite-order point with denominator b² in its abscissa in the residual fourth-minus-sixth case. Under the mixed hypotheses the coefficient is not a cube, explaining why the signed family does not settle that case. Both cube orientations impose independent squarefree-part tests. For even a and m an odd multiple of three at least nine, each sign of a^m ± 1 has a prime above three, outside the class 5 modulo 12, to odd order. |
| 05, Sixth Powers | Theorem C, Lemma 10.1 and Proposition 10.2 | The congruence classes for odd multiplicities and the least possible odd order on an h-full value survive. Odd multiplicity need not be one. |
| 13, Dihedral Orders | Theorems A and D, Proposition 6.2, Theorem 6.3, Lemma 9.1 and Theorems 9.2–9.3 | The exact-power argument uses its own small finite test. The stronger statement on arbitrary full inputs retains the wider pair searches as assumptions. |
| 14, Equal Powers | Theorem A, Lemma 4.1, Sections 4–5 and 7 | Both signs at five, both congruence progressions, the reported sieve and the fourth-power counterexamples are retained. Section 8 gives the separate mixed implication and the unresolved direction in Corollary B. |
| 19, Arithmetic Derivative | Proposition E and Theorem F, results 11.1–11.4, 11.7–11.8 and 12.1 | The first-order calculation agrees with the single normalized block of Paper I at scale one. At higher depth the marked exterior profile has its own definition. The active-gain chart remains in the source. |

## Evidence and priority

Theorem 10.4 uses both descent images. The local exclusions were checked at primes exceeding three and at two and three, including the signed congruence when D is even. The cube application uses the first twist with V equal to one and odd squarefree output. The oriented construction credits Khadjavi and Scharaschkin following Elkies, the Type 3 account and related descent work. There is no claim of priority for the classical method.

Pineda Montoya, Hexagon 2612.03045v2, Theorems B(b) and V(a,b), already gives both signs above exponent ten, a finite check through 2^105 from exponent five, and a conditional all-height result under a proposed truncated-radical bound. The present 67-bit check falls within that earlier finite range. The focus here is the alternative comparison at exponents 5–10. The fifth-power sieve reaches a larger base range under a separate computational premise. Ercan's quantitative comparison at exponent 140 and above remains credited.

## Reproduction

The C++17 program paper/series/Reproduction/V/check_powers.cpp was compiled with g++ -O3 -std=c++17 and assertions enabled. Its entire CPU output matched paper/series/Reproduction/V/replay.log byte for byte. This covers 1,830,697 exact-power triples, both prime-cube searches, two derivative enumerations, support and signed-position counts and three list sizes. Historical programs named in the text refer to reports in M. The large character sieve, two-pass pair searches and dihedral interval calculation were not repeated. No same-named script for a different signature was substituted.

The 35-page PDF built without overfull lines or unresolved references. The three inline drawings remain. Repository links point to the checked sources at a2703f9.
