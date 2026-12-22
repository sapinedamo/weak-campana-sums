# VI. Split markings

Note 15 is the source. The Campana conjecture, work on marked projective lines, and the dessin correspondence are distinguished in the paper from the comparison assumed here. There is no assertion of general Campana finiteness over arbitrary fields.

| Result | Check | Conditions and limitations |
| --- | --- | --- |
| Hypothesis 3.1 | Restrict the external comparison to the stated constant marks, metric, fields and local readings. | Common realization and the global comparison remain premises. |
| 3.2 | Control the different by the local degree and normalized ramification. | The degree bound applies to each point separately. |
| 3.3 | Use the chosen local parameter and keep the derivative loss at a bad prime. | The error depends on the fixed data and degree. |
| 3.4 | Sum over a complete fibre. Keep the terms for omitted primes and short orders. | No rational lift is assumed. Exceptional values and ramification require the stated treatment. |
| 3.5 | Count the darts, boundary lengths and marked leaves in Figure 1. Apply the fourth-power map after normalization. | Distinct vertex valencies fix the markings. The two degrees after composition are 56 and 48. |
| 3.6 | Select the orientation that avoids the archimedean loss and use the complete-fibre bound. | Both exceptional sets and any fixed finite set of omitted primes must be kept. |
| 4.1 | Recalculate the clipped integrals using rational breakpoints and bounded logarithms. | The order-four and order-three gains exceed 1.0888088609 and 1.0060660871 respectively. The program checks constants only. |
| 4.2 | Recheck the two normalized covers of degrees 96 and 88 and the opposite orientations. | The archimedean choice is global. |
| 4.3 | Compare each hyperbolic triple starting at two to one of the two minimal triples. | Requires split markings and the stated comparisons. |
| B and 5.1 | Take the smaller of the two total archimedean losses, allowing degree-bounded changes of field. | Taking minima separately at each embedding would change the estimate. The real quadratic example shows the distinction. |
| A and 5.2 | Conjugate embeddings have equal moduli at the two rational orientations. Use the height bound and Northcott finiteness. | Applies to the rational and fixed imaginary quadratic fields under the comparison. |

The dessins are editable combinatorial drawings. They do not purport to give the Euclidean shapes of polynomial inverse images. The global and local comparison inputs require independent specialist review.

## Checks in this revision

All ten named internal results in note 15, Split Campana, remain. The two main conclusions are Theorems A and B. The split markings must be field-rational. In the normalized coordinate the thresholds at zero, one and infinity are k, 2 and ℓ, with 3 ≤ k ≤ ℓ and 1/k + 1/ℓ < 1/2.

| Source argument | Destination | Scope |
| --- | --- | --- |
| Bounded local degree, bad primes and propagation along a fibre | Lemmas 3.2–3.3 and Proposition 3.4 | Hypothesis 3.1 isolates the comparison for nonrational marks. Rational marks are handled separately. |
| Two dessins at (2,4,5) | Lemma 3.5 and Theorem 3.6 | The degree-56 map measures A. The degree-48 map measures C. The example 81 − 32 = 49 shows why a finite set can be nonempty. |
| Order-three Gaussian score, two dessins at (2,3,7), hyperbolic triples | Lemma 4.1, Theorem 4.2 and Corollary 4.3 | Degrees 88 and 96 measure A and C respectively. The bound for omitted primes is retained. |
| Bounded-degree height inequality and imaginary quadratic specialization | Theorem 5.1 and Corollary 5.2 | Opposite archimedean orientations cause a quantified loss. The example over the real quadratic field shows that the loss can equal the full height. |

The introduction gives a degree and orientation table, a worked rational example and the condition under which the bounded-degree inequality gives finiteness. Campana, Colliot-Thélène, the polynomial abc argument, the rational comparison and the dessin correspondence are credited at their respective uses. No complete list of points, unconditional proof or priority claim is asserted.

The shared Python script paper/series/Reproduction/Progressions/earlier/gains.py was run with Python 3. Its output agreed byte for byte with gains.log in the same directory. Only its final two Gaussian enclosures supply constants for VI. Neither the spectral hypothesis nor the geometric combinatorics follows from that script. The dependency diagram and both paired drawings are inline TikZ. The 14-page PDF built without overfull lines or unresolved references.
