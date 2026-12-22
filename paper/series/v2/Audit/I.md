# I. Adelic defects and integral gradings

The paper joins notes 01–03. The determinant inequality, entropy projection and method of types are background. The paper records the exact loss for the stated model. Its higher-order formulation in C is included for this edition. Priority for any of these refinements has not been established.

| Result | Argument reviewed | Scope and exceptional cases |
| --- | --- | --- |
| A and 3.1 | Keep the same entropy maximizer at every place. Take the small-scale limit locally, apply the product formula to a nonzero maximal minor and keep each residual loss. Check the factor of one half with a single identity block. | Count complex embeddings with the stated normalization. A supremum need not be attained at positive scale. This is a matrix identity. |
| 3.2 | Apply the same local equality after the prescribed flattening. | The cut is fixed before optimization. Changing cuts may change the data. |
| 3.3 | Substitute the jet matrices with the given price normalization into the cut formula. | Only a common reading gives the stated global comparison. Extra height estimates would require a separate theorem. |
| 4.1 | Restrict to the minimal face. Subtract the two first-order equations and use equality in the relative entropy inequality. | Coordinates excluded from the face do not occur in logarithms. |
| B and 5.1 | Factor the normalized Smith polynomials over the rationals. Their value at one fixes scalar factors. An integral basis for the row space modulo constants supplies the labels. | The row of ones is free. If all rows are constant no extra label is needed. |
| 5.2 | Use the zero value at one and Rolle's theorem. The logarithmic derivative has a numerator of degree strictly below the squarefree degree. | Scales are distinct and positive. The constant polynomial case is vacuous. |
| 5.3 | Compare the two extreme valuations compatible with truncated elementary divisors. | The input and the block price must have the same truncation convention. |
| 6.1 | Differentiate the stationarity equations on the positive face. Summation is finite. | No uniform differentiation through an infinite set of active places is assumed. |
| C | Project the logarithmic coefficients onto the weighted orthogonal complement. The first residual of order m gives half its squared norm at order 2m. The same rational derivative bounds m. | The complement uses the weights pi. If all residuals vanish equality persists at every scale. The example with quartic loss checks the need for higher orders. |
| 7.1 | Bound entries of the inverse by the degrees in the reciprocal series and the column denominators. Check the sharp case N=p and the determinant separately. | Length b concerns one block. Marking each column separately changes the price. |

The arguments are symbolic. No empirical test substitutes for positivity on the face or the same grading at all places. Independent mathematical review is pending.

## Applications and tensor records

| Result | Proof and check | Limit |
| --- | --- | --- |
| 8.1 | Column rescaling preserves normalized exterior norms. Uniform entropy forces mass on the full set. The determinant of the primitive integral columns is a unit exactly when every Smith exponent vanishes. The truncated binomial valuation argument works for negative exponents and treats zero separately. | The two vanishing tests agree in every order. Numerical equality is asserted only at order one and scale one. |
| §8 applications | The local estimate in Paper V uses the first-order indicator. At exponent 6 and a square root at 2, the lower bound on the derivative valuation improves from 1 to 2. For the integers 4, 8, 9 and 72, the two indicator rows and the constant row have rank three. In the second jet of 4 the unit 2-by-2 minor and determinant 4 yield Smith orders 0, 0, 2. | The grading and precision examples illustrate other uses. V still requires an approximate product rule and a separate global estimate. |
| 9.1 and 9.2 | Positive width is needed on active diagonals and on supports of direct sums. One ordinary cut gives width one across the cut and zero on either side. The distance to lower rank in the maximum norm is the corresponding Smith norm. Integral contractions therefore preserve the required inequalities. | Every active diagonal and direct sum must cross this cut. The argument does not verify the half-perimeter price family. |
| 9.3 | The multiplicity of a factorized joint type has the same exponential rate as the product of the marginal multiplicities. A polynomial-size cover of the latter by translates of the former suffices. | Degrees must respect products and branches for the factorized optimizer argument. |
| 9.4 | Triangularize within degrees. Prescribed output counts then force diagonal pivots. Summation by parts expresses the contribution in terms of prefix-minor heights. The shared diagonal gives sharpness. | A distinguished coordinate records each word. The coupled triangle is conditional for half-perimeter width. |
| 9.5 | For products of shared diagonals the sum of the ordering functions is constant on each edge. Strict order forces all retained pivots to be diagonal. Averaging over edge permutations and using the best admissible order gives the bound. | The flag terms can be signed. The sufficient sign conditions use feasible uniform marginals or additive edge widths. |

The prior tensor comparison is credited to the OpenAI preprint of 14 December 2026. Its title and version were checked against the repository at d8a83e95. The earlier matrix, entropy and information-projection sources remain cited. No priority claim or independence of the cyclic height comparison is inferred.

No repository script, search, external dataset or generated data file is used in the mathematics. Section 11 identifies the paper source and the cumulative manuscript by repository path. Compilation used three pdfLaTeX passes. The 21-page PDF has two figures and seven bibliography entries. The build log contained no warnings or overfull or underfull boxes. The two diagrams and the bibliography were inspected after rendering. These checks do not constitute independent mathematical review.
