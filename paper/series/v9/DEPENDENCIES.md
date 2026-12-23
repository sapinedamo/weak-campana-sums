# What the arguments require

The numbers and printed pages below refer to the ninth edition. A deduction from a named theorem assumes that theorem in the cited revision. This edition does not certify the external projects. A computed interval certifies only the range proved to be covered by its generator. A comparison, even with a positive margin, cannot by itself certify the coverage of a list.

## Independent profiles and the scope of the extension

- [Averaged reflection](II_Reflection.pdf), pp. 23–29. Lemma 5.9 supplies and absorbs disjoint levels. Theorem 5.10 applies the filtered volume comparison with the classes defined before evaluation. It uses the external filtered volume theorem and local lemmas, without using the independent-orders theorem as its conclusion. Corollaries 5.11–5.14 give a correction for one excess line, the metric converse, the orbit test and change of indexing field.
- With the original heights the half-mass test is necessary only for validity uniformly over all compatible metrics. A single adverse line gives a family of counterexamples. No converse for one fixed metric is claimed. The slope of the correction is sharp. Its constant is not claimed optimal.
- Theorem 10.2 of OpenAI already allows independent profiles with its class and envelope requirements. The metric converse is adapted from [Chen, Theorem 2.1](https://hexagonmath.org/pdf/2612.02852v1). The orbit balancing in OpenAI 10.9 precedes the calculation in Proposition 5.15. The latter gives a lower estimate for separate lines and attains it when every nonempty support on a side is the full union for that side. This distinction matters for a zero-order piece at a partially active automorphism.
- [Spectral gaps](III_Gaps.pdf), pp. 20–21. Theorem 5.4 and Corollary 5.5 preserve the original classes and cost. This route is independent of the new signed-form proof. The progression comparison also has its own derivation.
- The GPU results check finite identities. The proof of the estimate for all profiles does not depend on a sample or a numerical search.

## Three earlier questions

| Statement | Derivation | Scope |
| --- | --- | --- |
| II, Theorem 5.3, p. 19 | Lemmas 4.4 and 4.5, finite admissibility, the filtered volume comparison of OpenAI (8.4), its local lemmas, the prime-modulus null estimates and Davenport's bound | The averaged sign is 1 minus twice the fraction of real embeddings of the field of the constant mark. Unrestricted nonnegative weights are allowed for nonrational marks. This construction uses rational flags, a common metric and a single profile. The independent case has a separate proof in Theorem 5.10. |
| III, Proposition 5.1, p. 17 | Theorem 5.2 and Lemma 5.3, pp. 17–19, from OpenAI 10.2 and 10.3 | Includes H48(1). One embedding carries the profile. The stable estimate is calibrated on opposite coordinate lines. An overweight flag is treated by testing on earlier kernels. The local first coefficient is transported in the relative lattice. |
| IV, Propositions 3.1 and 8.1, pp. 4 and 11 | Same external independent-orders theorem and coefficient change, with a separate derivation and rational interval checks for both profiles | Both margins in the unstable case are positive. The proof of the minimum 24 and uniqueness of (1,25,49) uses these specializations and the enumerations. The conclusion for centre below 2^64 and step at most 24 is computational and does not need the height theorem. |

Two auxiliary steps in II are now derived in Lemma B.1 and Proposition C.1. The latter uses one real embedding of the pentagonal field. Lemma C.2 checks the local correction at five. Lemma 17.1 separates the output of *exact* powers, using Zelator's exclusion of a square and OpenAI's result on primes of order three. An integer with every positive valuation at least four need not be a fourth power.

## All remaining numbered hypotheses

Each row specifies what an argument would have to supply to remove the assumption. Cross-references in [Audit.tsv](Audit.tsv) use the labels in each article.

| Article and location | What remains and why |
| --- | --- |
| I, 9.1, p. 18 | The local price axioms are verified for cuts and obtained for planar sites using the simultaneous comparison. They are structural assumptions on more general widths. Proposition 9.4 rules out a universal extension to all monotone widths because intersecting sets force subadditivity. The matrix identities are independent of this issue. |
| II, 2.1, p. 7 | The primitive signed fifth-power assertion needs the estimates listed in V, 2.1. The parity and orientation statement uses E.3. An output test on exact fourth and sixth powers does not prove these two premises. |
| II, E.1, p. 152 | Initial height floors, sign exclusions and exceptional local costs. One must prove the costs and cover every input below each floor before restricting to the projected regions. |
| II, E.3, p. 154 | The five orientation and parity rows at six, including the square exclusion for the reverse direction. The reflection theorem supplies a term in the inequality, not the row endpoints or list sizes. |
| II, E.4, p. 154 | Specific height ceilings for the three residue classes at five. A congruence identifies which row to use but supplies no height bound. |
| II, F.1–F.4, pp. 154–155 | Strict bounds at odd inputs, completeness of the initial list at seven and both refinements. Tests on projected values do not rule out omitted values. Reconstructing the projections from the inequalities is necessary. |
| II, F.5, p. 155 | The local Gaussian and reciprocal costs for that projection require separate estimates at exceptional valuations. |
| II, G.1–G.2, pp. 161–162 | The initial conditions at six, including the extra gain at three, and the upper ranges and special forms at high height. These need bounds on the actual local readings and the preceding domain reductions. |
| II, G.3–G.4, p. 162 | The projected counts at six and refined endpoints require a complete enumeration from the initial regions. A test inside one row cannot certify coverage of another. |
| II, H.1–H.3, p. 169 | The dyadic ceilings for two five-full terms, the initial reverse bound, forward charges and coverage of the two coefficient lists at high height. The signed Witt bound is too large to put every case into these lists. |
| V, 2.1, p. 4 | For the small squarefree part q below 2^17 it suffices to prove h below 135. For larger q one needs the forward and reverse inequalities in the stated ranges. The signed search below 2^24 and the congruence tests are finite checks. The known Witt bound leaves a much larger interval. |
| V, 2.3, p. 4 | The mixed exclusions at (2,5,6) and (2,4,7) and the orientation and parity assumptions at (2,4,6) remain separate. The dihedral and cyclic comparisons, now Propositions 2.2 and 2.4, do not give these reductions. |

There are 19 numbered hypothesis environments, including the structural one in I. The count is not a count of independent conjectures. In II, section 2 also makes each arithmetic application conditional on any row estimates and computations that it uses without a derivation. The table does not turn an imported enumeration into a proof of coverage.

## Remaining scope beyond the numbered hypotheses

- **II.** Both (2,4,6) and (2,5,5) remain open. This includes the residual cases with the fourth-full input larger and the five-full case with output coprime to 30. The signed bounds of Proposition 18.1 use the counted Witt project independently of spectral height. Their top parameters 51.973987 and 51.962751 are arguments of three nested powers of two, not bit lengths.
- **III.** For the signed sum of two cube-full terms in section 10, the comparison bounds the ratio from above. At fixed output it remains true as the larger summand increases. For order at least 92 and nonunit output an exception to Proposition 10.2's power-of-two conclusion would require log M above 112.129 and ratio below 0.000014. The much larger counted bound does not exclude this region. Theorem H uses a separate counted bound to count distinct orders. The fourth-power check alone is finite.
- **IV.** The Witt argument in Proposition 10.1 proves finiteness at each fixed step without the spectral estimate. It cannot by itself give the minimum. The all-height proof uses the cited spectral theorem and the stated finite tests.
- **V.** A fourth power minus a sixth power with odd coprime bases might still be powerful with a prime of order exactly two. The nonsquare and non-cube-full tests do not exclude that possibility.
- **VI.** Proposition 3.1 follows from OpenAI 3.3, the local pivot lemmas and slot separation. Over general fields the positive archimedean margin is an actual restriction. Opposite orientations of conjugate units can consume the entire height. The rational and imaginary quadratic applications have zero loss.

## Logical checks

[Main.tsv](Main.tsv) associates the 36 headline statements with selected proof steps and scope. [Audit.tsv](Audit.tsv) includes 294 statements, including the 19 named assumptions. It records the statement, location, proof pointer and directly identified references. The comparison with V8 is textual, including changes of notation. The 13 new labels are not a count of original results.

The reference scan includes explicit references inside the statements and their immediate or explicitly titled proofs. Equation labels belonging to these blocks are assigned to the enclosing statement. Headers, stand-alone discussion and a claim's references to its own equations are outside the graph. There are 576 reference records and 536 distinct directed pairs. [Navigation.tsv](Navigation.tsv) records the 12 references identifying a conclusion or comparison. Adding selected proof milestones and removing these navigation links gives [598 directed pairs](Dependencies.tsv). The two graphs are acyclic. The fields called hypotheses are identified by the printed environment, not by the internal label prefix. In particular IV 8.1 and V 2.2, 2.4 are propositions.

The distinction is necessary even across the manuscripts. The planar price theorem in I is not required by the local computation in V. The mixed-power conclusions of II and V are not used to establish their own signed fifth-power inputs. The special square exclusion in II G is a separate premise. In II I, the counts use the difference part at (4,7) to force an odd prime of exact order six. An integer that is merely six-full need not have such a prime.

The graph does not encode all implications in prose, validate the external theorems or independently review every exceptional valuation. No claim of first priority or formal proof is based on these checks.

## Inputs and verification boundary

The [spectral preprint](https://github.com/openai/math/tree/d8a83e95f2784780115951f4e26343f0de305676/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026) and the [combined Witt estimates](https://github.com/sapinedamo/Witt_ABC_Lean/tree/61a7dd962dd6e6a458c9af57d970f7987d65c02f) are different inputs. The latter incorporate the counted vanishing work of Alpöge, Anonymous and Claude. This edition relies on the specified declarations and does not add a formal verification. See the [computations](Reproduction/) for the independent checks and the boundary between current and archived runs.
