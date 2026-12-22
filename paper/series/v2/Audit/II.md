# Paper II — scope and checks

The paper combines the proofs in notes 06, 10, 11 and 12 with the transformed product calculation of the cumulative manuscript, a new finite replay, an explicit statement of the five possible orientations at (2,4,6), and deductions about the two open cells. The original fourth-full intersection plot is retained. The signature tower, historical dyadic bounds and interval comparison are restored as editable TikZ. The series does not claim priority for the unit-gap classification or for the exclusion of cube-full outputs.

## Reading the hypotheses

The terms “M” and the green citations refer to the fixed source snapshot 6d09ecc. The analytic inputs, scalar lists, first-order local rules, initial domain cuts, and unrepeated searches listed in the paper are retained as assumptions. In particular the product calculation has L=5 and b/2<a, whereas the earlier specialized setup has L<5 and a<b/2. The paper specifies the actual ordering and takes the corresponding local inputs explicitly. Applicability of a given local or global bound must be assessed on those profiles. Specialized admissibility is not inferred simply by citing a general volume theorem.

The mixed-power implication uses M 120.1 for signed fifth powers, M 172.1 for parity and direction, M 161.2 for a larger square opposite a fourth power, M 73.5 to exclude a square output, and M 92.1 to find an odd prime of exact order two. OpenAI, *Beal's conjecture and primes of order three*, Corollary 7.3 gives a separate route to the cube-full exclusion. Neither open boundary signature is assumed empty. A nonsquare powerful fourth power minus a sixth power with odd bases is still open under this argument. The restrictions for (2,5,5) exclude two simultaneous perfect powers. For (2,4,6) and (2,5,5) the exclusion of a shared triple allows different assignments.

## Evidence and provenance

- Compared the volume assumptions, frequency measures and arithmetic statement of ASH with the available release text, especially Sections 2 and 8. Checked the exact conclusion of OpenAI, Beal, Corollary 7.3. References for Hotta, DeLise, justin and Davenport are inherited from the cited source and deserve a separate full bibliographic review. Browning–Verzobio is contextual. The original preprints, all cited proofs, the entire prior manuscript and priority have not been independently certified.
- Independently recomputed the finite component of M 105.4 using GCC 14.2.0, C++17, CPU. Compile spacing.cpp with g++ -O3 -std=c++17 and run the executable. This version first imposes the exact necessary gap bound. Therefore its number of A tests differs from M. It covers X<2^102 in the (4,6) row and X<2^85 in (5,5). It checked 298,511,749 and 188,452,183 candidates respectively and found zero hits. No coprimality condition was introduced.
- Ran product_rates.py with Python 3.12.16, using rational breakpoints, directed interval arithmetic, the logarithm series and explicit remainder. It recovers the numerical costs of the product section. The 70-digit decimal exploratory calculation was superseded by exact interval tests. These checks concern numerical constants and do not derive the contact inequalities themselves.
- Repeated new15/sign/check.py, new15/local/check.py, and new17/seven/audit.py on CPU. The last log matched the historical record byte for byte. The large GPU searches of the earlier notes are historical inputs. A numerical replay of the entire height argument, an independent human audit and formal proof remain missing.

## Source comparison

All 37 labelled technical statements from the four source notes occur in II with their original labels. The introductory statements are consolidated into A and B. After whitespace normalization, 33 of the 37 technical statements agree verbatim. At eight and in the two forward results for five against six we spell out finite or analytic assumptions. At seven we replace a historical statement about the then-open difference by a reference to its separate proof. No exclusion has been strengthened.

| Source | Location in II | Retained results |
| --- | --- | --- |
| 06 | A, §§4–5 | All nine statements. Symmetric offsets, change of coefficients, common profiles, finite admissibility, scalar control, averaged reflection, both fibre counts and the restriction on permutations. Section 6 sets out the local conventions. |
| 10 | First row of B, §§7–8 | All five. The two-orientation intersection, double targets, sixth-order mass and short orders. The specialisation to neighbours has its own finite check in §8.2. |
| 11 | Second row of B, §§9–11 | All eight. The sum needs S. The ternary refinement cuts the projected difference list but the separate difference sieve uses the larger domain without S. |
| 12 | Third row of B, §§12–14 | All 15. Both size orderings, the rational and relative estimates, the two residual sum classes and the ten searches. Theorem 13.6 retains the simple-prime product estimates and the independent gap exponent 1/122 for the larger five-full term. |

All seven editable TikZ figures remain. Figures 1–3 give dependencies. Figures 4–7 show the intersection at eight, the earlier dyadic comparison, the signature diagram and the comparison of intervals with and without S.

## Four implications

1. Theorem C and §15 give gaps above the 1/17 and 1/14 powers of the larger entry even with common factors. The transformed product requires its own local estimates.
2. Corollary D and §16 give exact input minima and exclude a shared unordered witness, even with different assignments. Hypothesis 2.1(i) additionally excludes two perfect-power inputs at (2,5,5).
3. Corollary E and §17 restrict mixed powers with coprime positive bases and exponents at least four summing to at least ten to the possible powerful difference of an odd fourth power and an odd sixth power. The remark gives an elementary equivalence in terms of the two odd parts and the necessary minimum prime orders of the bases.
4. The same corollary excludes every perfect-power output in that range using the separate square and cube-full arguments. The introduction explicitly credits OpenAI, Beal, Corollary 7.3 for the conditional order-two conclusion in both open cells. In the remaining mixed orientation divisibility by eight forces that exact order to occur at an odd prime.

## Reproduction in this revision

Section 19 names the particular repository files for each calculation. All 43 distinct paths in the path macros were checked against the applicable Git tree, a2703f9 for the series programs and logs or 6d09ecc for M. The revised file contains no local URLs. This verifies the referenced paths in those commits only.

The following checks ran on CPU for this revision.

- In paper/series/Reproduction/II, product_rates.py and spacing.cpp reproduced product_rates.log and spacing.log byte for byte. The C++17 search covered 298,511,749 and 188,452,183 candidates with no hits.
- The checks new15/local/check.py and new15/sign/check.py passed. The output of new16/finish.py matched new16/gpu.log. The output of new17/seven/audit.py matched the series ternary.log. The output of new17/lower/check.py matched new17/lower/check.log.
- The scripts unit-gap/check_records.py, new17/device_hashes.py and scripts/intervals18.py passed. The command python3 -B new17/nonprimitive/verify.py --gpu-log new17/lower/pure.log confirmed all 26 domains and counts of 20 nonprimitive powerful hits.

The large GPU searches were not rerun. The original programs for the intersection at eight and the ten searches at five against six are absent from the archived snapshot. Historical names for unavailable scripts have been removed from the article. The algorithms, reported outcomes and explicit dependencies on M remain. Neither the historical fifth-power search nor the external height proofs were independently certified.

Three pdflatex passes produced 58 pages without warnings or overfull or underfull boxes. The heading, arithmetic deductions, charts and last pages were sampled visually.
