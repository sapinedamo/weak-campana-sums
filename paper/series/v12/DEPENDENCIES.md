# Proof guide and scope of the computations

This guide explains which propositions carry each conclusion. The section and theorem numbers in each part refer to the named manuscript unless the text identifies another work. For the precise quantifiers, signs, excluded places and finite tests, use the linked statements. The full table of conditions cannot be recovered by counting the occurrences of the word “hypothesis”.

## Adelic defects and integral gradings

The block decomposition, the rank and integrality test and the first variation of a marked column are local statements with explicit hypotheses. The elementary realization of a cut is separate from the use of Theorem 1.3 of *Simultaneous adelic comparison* for general planar prices. Theorem D makes this distinction.

Corollary 9.17 treats data in {0,a} with a positive. Zero sets identify sites which must have the same colour. The positive sets must meet both colours. In a laminar family the stated monotonicity and singleton conditions suffice. For a complete set of pair widths, Corollary 9.19 checks the Euclidean Gram matrix and then verifies the prescribed half-perimeters. The rank condition alone cannot enforce the latter. The Gram calculation is the usual Euclidean distance criterion.

The neighbour and equal-power manuscripts use the first-variation calculation to identify what happens at a marked column. A valuation or determinant identity does not yield a global height estimate. In particular the spectral comparisons do not follow from the grading test.

## Averaged reflection and weak Campana sums

### Which spectral comparison is used

For a constant nonrational mark, the argument uses (3.8) of OpenAI's *Absolute spectral height inequalities on the projective line*. For a rational mark disjoint from the flags, flag mass at least the mark mass leaves the stable case or (3.9) with a flag as the excess line. The change of local basis must preserve the filtered input lattice. One weight and flag are fixed across the slots at the given mark and place.

With one active quadratic embedding the lines factor through restriction to the quadratic field. The stable step uses Theorem 10.2 and the coefficient reduction uses Lemma 10.3. The unstable estimate has a coordinate calibration with equality of the two masses. The argument also covers a disjoint quadratic-field mark when the flag mass is at least R/2.

Rule S for the common profile uses the filtered volume theorem 8.4 together with the construction of the packets and its arithmetic estimates. When the mark profiles vary, one must weight the individual real proportions. The counts twelve and eight assume a common normalized kernel. Independent orders retain the mass condition or the correction specified in Theorem K. The external volume theorem by itself does not imply any exclusion of integers.

The zero-weight calculation applies at all primes to consecutive runs with orders zero through two. For a pair of double slots the saving in upper units is at least min(1,c+pD)+min(1,D). The specialization includes the ternary order pattern (2,1) and permits either order of the inner dyadic cuts. [The rational checks](Reproduction/profiles/admit.log) cover 19 recorded cut sets, 525 boundary configurations and 2,550 parameter intervals in the double-slot inequality.

### What was replayed at seven

- The sum in Theorem 9.1 needs S in the initial orientation through Lemma G.13 and in the final reflected estimate. The unsigned count of 44,094 is a projection on odd inputs with A > C and log2 A at least 85. It has no claim to unrestricted coverage in the absence of the orientation.
- The difference in Theorem 11.3 uses just the difference part of the orientation and the unsigned estimates. Its 44,132 entries precede the type restriction on the partner. Type one requires W = 1. The domain, endpoint and integer tests are independent steps in this implication.
- [The CPU records](Reproduction/seven/host.log) include regenerated endpoints and progression lists. The separate nonprimitive calculation reconstructs the 20 powerful returns of the pure group. The [arithmetic checks](Reproduction/queues/README.md) treat both residue masks, integer widths, endpoint padding, the two queues and the character lists.
- [The CUDA records](Reproduction/seven/README.md) measure positions in the assigned computations. The two repeated cells of band seven are counted once. The work totals exclude device controls and exclude the duplicate CPU controls. A matching transcript tests repeatability. Proving coverage from the initial Diophantine assumptions requires the reductions preceding the device calculation.

### Hypotheses retained

Hypothesis E.1 records initial exclusions for (4,6) and (5,5), the extended floors where invoked and the extra exclusions in the final interval summary. Lemma G.13 explicitly assumes the applicable local comparisons, finite exclusions and coverage. It does not establish all the inputs of E.1. The present work does not extend a cutoff or resolve (2,4,6) or (2,5,5). The signed application of the counted Witt theorem in Theorem F is independent of reflection. It is an effective size result, with no inference of nonexistence from its size alone.

## Spectral gaps and powerful neighbours

The finite portion of Corollary C concerns cube-full A with 1 < A < 2^88 and a powerful neighbour. The exact cubes are handled separately using their factorization, including the small exceptional bases. The two oriented hits are A = 8 and 12,167, both with A + 1. Neither neighbour is cube-full. A fourth-full input has a shorter route through Proposition 7.3. A separate fourth-power calculation treats the odd part of x^4 + 1.

The global classification uses either the rational absolute comparison or the relative comparison with its coefficient lemma and the corresponding finite range. The 81-bit route already suffices with its own comparison. For Problem 366 the order is powerful followed by cube-full, which is the opposite of both exceptional pairs. At step one the progression implication concerns Problem 364. The product argument in Problem 137 is restricted to length three. For Problem 936 the consequence concerns the two exponential families. No factorial result is claimed here.

Theorem H counts common orders simultaneously for reduced rational bases with 1 ≤ b < a ≤ L(X) and log L = o(log X). The prime witnessing the same order can depend on a/b. The counted Witt input suffices in this argument. There is no appeal to the mixed-power exclusion, or to the spectral proof of the unit gap. The comparison with earlier work in the manuscript explains which individual questions and fixed-base results have other proofs.

## The least common difference of three powerful integers

For centres below 2^64 and positive steps at most 24, the only progression is 1,25,49, by finite computation. The direct check through 2^50 + 23 lists 72,767,527 powerful integers. It independently finds the same progression among 506 candidate pairs. The independent check overlaps the production search.

In the complementary search the branch generating the upper endpoint formerly tested the lower one twice. This could only admit extra candidates. The [corrected code](Reproduction/progressions/tail_checked.cpp) tests the lower endpoint and the centre. It rejects 81,103,125 at the second test. The five production groups agree with the archived integer columns. The [replay instructions](Reproduction/progressions/README.md) distinguish endpoint visits from distinct integers. The six odd endpoint searches above twelve have 7,889,905,706 admissible visits and no hits.

The global minimum and uniqueness in Theorem D require OpenAI's Theorem 10.2 and Lemma 10.3, the local estimates and the finite work. Proposition 8.1 checks a single active embedding of the quadratic field for step functions of positive mass with orders 0,1,2 on [1,11). The coordinate calibration follows justin. It removes a separate numerical stability premise. The proof does not permit two arbitrary active embeddings. The dyadic certificate checks 63 savings over 626 closed rational intervals. The fixed-step finiteness application of Witt is separate from the minimum. The older searches for an alternative longer profile are unnecessary for that minimum.

## Simple prime divisors of equal powers

Theorem A invokes Theorem 3.3 of the absolute spectral manuscript, the finite tests and, only at exponent five, the square case of Liu's cyclotomic classification. The arithmetic replay of the fifth-power certificates uses the earlier device records and the integer controls named in the manuscript. It does not run a new fifth-power device search.

Corollary 8.1 uses Theorem A at a prime q at least five. The product of primes occurring to exponent one in the linear factor must divide q. This eliminates order one for the difference, or order two for the sum. The surviving orders are q and 2q respectively. The resulting simple prime is non-Wieferich for the rational base. This statement about prescribed orders does not use the common-order density result of the neighbour manuscript.

The mixed-power corollary uses selected exclusions from the reflection manuscript. In the other direction, the application to two fifth powers uses Theorem A alone, and the Gaussian coordinate lemmas are local inputs. The unit cases may use the fourth-full result at distance one. These distinctions prevent a dependence of Theorem A on its own mixed-power application.

## Dessins and split three-point conditions

The field estimate uses the indicated spectral comparison, local determinant estimates and existence of the relevant dessins. The exceptional rational calculation applies the already proved rational case to coprime squares. It never invokes the field conclusion to prove that rational case. Corollary 5.4 allows moving split markings by charging the places of collision to the sum of their heights. Its orientation margin and degree restriction remain in force. It makes no uniform claim without the stated control of the moving data.

## Witt inputs and the limits of the audit

The [Witt check](Reproduction/witt/README.md) pins the reported combined declarations at revision `61a7dd962dd6`. The radical estimate uses `WittABCIndependent.heightCounted`. The multiplicity statements `campana245Merged` and `campana334Merged` have their own hypotheses and constants. The local lemmas take a counted vanishing estimate as a parameter. The combined declarations incorporate the upstream input. The check distinguishes these versions and the older transfer-dependent bound. The signed rational substitutions were also evaluated separately. This work did not run Lean or independently reprove the upstream estimate.

The graph stores links in statements and associated proofs together with selected additional proof steps, applications and alternative routes. It is acyclic on the included proof links. It can reveal a circular citation, but cannot exclude a hidden assumption expressed only in prose. The guide and recorded tests support review of the manuscripts and do not replace a referee's reading.
