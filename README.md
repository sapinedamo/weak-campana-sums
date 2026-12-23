# Weak Campana sums and powerful neighbours

**23 December 2026 · Edition 14 (reproducibility documentation).** [Six complete manuscripts](paper/series/v14/) · [PDF and LaTeX index](paper/series/v14/README.md) · [Computational revision](https://github.com/sapinedamo/weak-campana-sums/tree/fa1e76192e718d47ae4d81727c3103efd4c4241d)

Manuscripts II–VI now cite the public repository and identify the specific programs, computation domains, execution modes and comparison records used. Manuscript I is unchanged because its proofs do not require a computational input. All mathematical statements, hypotheses, cutoffs and open signatures are unchanged from editions 12–13.

**23 December 2026 · Ninth edition.** [Six manuscripts](paper/series/v9/) · [Main results](paper/series/v9/Main.tsv) · [Assumptions](paper/series/v9/DEPENDENCIES.md) · [Reproduction](paper/series/v9/Reproduction/)

[Theorem K](paper/series/v9/II_Reflection.pdf) gives a rank-two signed comparison for independent orders under the cited volume and local results. It identifies exactly when the original heights work for every compatible metric. A single excess line controls the correction otherwise. Proposition 5.15 compares this form with the optimum over invariant envelopes for separate lines. [Theorem I on gaps](paper/series/v9/III_Gaps.pdf) retains the earlier envelope and uses a separate argument.

The two minimal signatures (2,4,6) and (2,5,5) remain open. No arithmetic cutoff has been improved in this edition. The computational checks of the profile construction are independent of the old arithmetic searches.

**23 December 2026 · Eighth edition.** [Six manuscripts](paper/series/v8/) · [Dependencies and open cases](paper/series/v8/DEPENDENCIES.md) · [Statement index](paper/series/v8/Audit.tsv) · [Computations](paper/series/v8/Reproduction/)

The new arguments derive averaged reflection for rational flags with a common profile, the relative gap comparison including H48(1), and the two profiles for powerful progressions. They rely on the cited spectral theorems of OpenAI. The minimum step 24 and its equality case also use finite searches. A separate counted Witt argument gives a quantitative lower bound for distinct orders of non-Wieferich primes. Two traversals verify the odd part of x^4 + 1 for 2 ≤ x < 2^27. **Both (2,4,6) and (2,5,5) remain open.**

## Earlier editions

**23 December 2026 · Seventh edition.** [Six research manuscripts](paper/series/v7/) · [Statement index](paper/series/v7/Audit.tsv) · [Finite computations](paper/series/v7/Reproduction/)

The [local price rules](paper/series/v7/I_Adelic.pdf) hold for cuts and follow from the simultaneous adelic comparison for planar configurations. An obstruction rules out arbitrary monotone widths. [Averaged reflection](paper/series/v7/II_Reflection.pdf) includes the local arguments and lists the arithmetic inputs still required. Both (2,4,6) and (2,5,5) remain open. [Spectral gaps](paper/series/v7/III_Gaps.pdf) distinguishes the global theorem from the degree-48 specialization. The [cyclic and dihedral checks](paper/series/v7/Reproduction/cyclic/) include a separate integer search and rational enclosures.


**22 December 2026 · Sixth edition of the six papers.** The two minimal signatures in Paper II remain open. The new searches improve the two even differences at (2,4,6) and reduce the exceptional factors at (2,5,5). Paper IV covers every positive step through 24 for centres below 2⁶⁴. Its all-height assertion requires the relative comparison and local rules stated there.

[Six complete papers and LaTeX sources](paper/series/v6/) · [Paper II](paper/series/v6/II_Reflection.pdf) · [Paper IV](paper/series/v6/IV_Progressions.pdf) · [Programs and transcripts](paper/series/v6/Reproduction/)

### Paper II

The table uses h = log₂ A with A > C. It assumes the orientation restrictions, the indicated comparisons, the local estimates and the finite tests in the paper. The number of possible C is an upper bound on distinct smaller inputs. A retained input need not have a partner.

| Signature and output | Even input | Necessary interval for h | log₂ C below | At most this many C | Mixed rule S for these bounds |
| --- | --- | --- | --- | --- | --- |
| (2,4,6) sum | Neither | [83, 126.75) | 117.134 | 590,086 | Yes |
| (2,4,6) difference | Neither | [83, 144.290) | 137.852 | 6,020,313 | No |
| (2,4,6) difference | v₂(A) = 5 | [83, 109) | 106.978 | 213,535 | No |
| (2,4,6) difference | v₂(C) = 7 | [83, 117.80) | 111.091 | 188,439 | No |
| (2,5,5) either sign | See below | [87, 148.75) | — | — | Yes |

**Correction to the fifth edition.** The old exceptional character test used C − A in place of A − C. The replacement in `four/exception.cpp` covers the affected ranges and checks the signed residues against direct integer tests on 2,952,821 samples. The new CPU and GPU searches cover 11,157,593,000 and 285,838,725,292 positions respectively, with zero primitive hits. The old exceptional transcript is superseded.

For (2,5,5) at h ≥ 144.06, the output is a square with squarefree root prime to 30, v₂(AC) = 5 and v₃(A) is zero or five. In A = Xu⁵ and C = Yv⁵, retain in X and Y every full prime power of order above five and any order five at the prime five. Four further searches test 214,703,514,272,456 signed positions for 585 disjoint choices of even side, X and Y. Of the previous 2,365 choices at most 1,780 remain. When X and Y both exceed one, at most 677 choices remain, with X a prime sixth power of base at most 479 and Y a power of 3, 5 or 7. The additional ternary conditions are separate. The [residual list](paper/series/v6/Reproduction/search/residual.csv) records necessary conditions only.

The counted Witt comparison gives separate bounds T₃(51.973987) and T₃(51.962751), with T₃(51.954778) for the indicated large-output subcase at five. These bounds use the counted input and the two-column argument. They do not require the spectral comparisons. The arithmetic script checks the parameters. There is no new Lean verification.

### Paper IV

For a progression of positive powerful integers x − d, x, x + d with x < 2⁶⁴ and 1 ≤ d ≤ 24, the only example in the finite computation is (1,25,49). The same classification at all heights is conditional on the specified profile, including the local first-coefficient rules. Neither this computational result nor the conditional classification settles either signature of Paper II.

## Earlier editions

**22 December 2026 · Paper II, fifth edition.** Both minimal signatures remain open. Under the reductions of the paper, the previous exclusion with C greater than A at (2,4,6) leaves four orientations. The new version shortens all four intervals and sharpens the coprime-output case at (2,5,5).

[Six papers in English](paper/series/v5/README.md) · [Paper II](paper/series/v5/II_Reflection.pdf) · [LaTeX](paper/series/v5/II_Reflection.tex) · [Reproduction](paper/series/v5/Reproduction/) · [Previous edition](paper/series/v4/)

| Primitive case | Earlier upper bound on log₂ A | Fifth edition | What remains |
| --- | --- | --- | --- |
| (2,4,6), odd sum | 127.48 | **126.75**, log₂ C < 117.134 | At most 590,086 smaller inputs under the signed comparisons, including S. |
| (2,4,6), odd difference | 144.300 | **144.290**, log₂ C < 137.852 | At most 6,020,313 smaller inputs under the stated comparisons. |
| (2,4,6), difference with v₂(A) = 5 | 114 | **110.94**, log₂ C < 108.493 | Lower heights. The height estimates use no mixed reflection. |
| (2,4,6), difference with v₂(C) = 7 | 121 | **118.34**, log₂ C < 111.734 | The cut at 118.59 holds without the revised 121 reading. |
| (2,5,5), both signs | 149 | **148.75** | At heights from 144.06 the remaining output is a square with squarefree root coprime to 30, v₂(AC) = 5 and v₃(A) = 0 or 5. |

Each row uses its stated spectral, local and finite inputs. For the differences the new estimates do not require the mixed rule S. The odd sum and the signed results at five retain S. In the first two rows the counts of C are upper bounds on distinct smaller inputs for each sign. They do not count solutions. At five the restriction on v₃(A) uses the V4 dyadic refinement but is independent of the narrower one-profile list in Proposition 23.1.

The two-column Witt calculation gives T₃(51.974404) and T₃(51.963420) under the counted comparison, independently of the spectral estimates. Its new specialization has a numerical certificate and a written proof. The earlier Lean check does not certify this specialization. Section 18 compares the external Witt estimates.


## Earlier results and cumulative record

**22 December 2026 · Paper II, fourth edition.** Both minimal signatures remain open. The larger six-full difference has been excluded under the stated comparisons, local estimates and finite checks. The proof for this sign does not need mixed reflection. At five against five the signed results retain rule $S$.

[Six papers in English](paper/series/v4/README.md) · [Paper II](paper/series/v4/II_Reflection.pdf) · [LaTeX](paper/series/v4/II_Reflection.tex) · [Checks and source](paper/series/v4/Reproduction/) · [Previous edition](paper/series/v3/)

| Case | New conclusion | What is required |
| --- | --- | --- |
| $(2,4,6)$, $C>A$, difference | All 66,836 projected values of $C$ tested. Of 1,752 powerful differences after filtering, none was primitive. | Rational and all-real comparisons, local bounds and earlier finite reductions. No $S$. |
| $(2,4,6)$, either sign | A witness must have $A>C$. One sum row and three difference rows survive. | The difference result plus the earlier signed sum exclusion with $S$. |
| $(2,4,6)$, $C>A$ | The products of simple primes exceed $C^{1/270}$ for the difference and $C^{1/290}$ for the sum. | The respective exclusions and simple-prime local estimates. With $AC$ even the exponents increase to $1/181$ and $1/194$. |
| $(2,5,5)$, $A>C$ | $h=\log_2 A<149$. For $h\ge144.06$, $J$ is the square of a squarefree integer prime to 30. | Signed inputs of M, local bounds, earlier lists and signed tests of both signs. Independent of the new dyadic refinement. |
| $(2,5,5)$, $144.06\le h<149$ | The even-$C$ list falls from 2,750 to 2,126 pairs. One has $v_3(A)\le8$. If $3^6\mid A$, then $C=v^5$ with $v$ squarefree and prime to five. | Additional local Witt calculation and two searches on the reduced lists. |

The signed two-column Witt bounds in Proposition F and the spacing estimates in Theorem C are retained. The counted comparison used in Proposition F is separate from the spectral estimates used for the search domains. The R18.1 tables and figure below document the earlier stage of the argument.

[![Revision 18 signature tower and status of all three cases under averaged reflection](docs/campana-signature-status-r18.png)](paper/Campana_Map_R18.pdf)

**Revision 18.1 · 22 December 2026 · Santiago Pineda Montoya**

*Unit-gap update. R18.1 adds the analytic deductions for Erdős 366 and the independently reproduced search below $2^{88}$. The signature tower and the two remaining Campana intervals retain their R18 status.*

[Cumulative R18.1 manuscript](paper/Weak_Campana_Sums_R18_1.pdf) · [LaTeX](paper/Weak_Campana_Sums_R18_1.tex) · [R18 manuscript](paper/Weak_Campana_Sums_R18.pdf) · [Three-page map](paper/Campana_Map_R18.pdf) · [Map source](paper/Campana_Map_R18.tex) · [Interval table](data/intervals_R18.csv) · [Guide to the proofs](new18/audit/README.md) · [Proof index](new18/audit/results.tsv)

**Computational infrastructure.** The computational work in this research programme is supported by the author's companion repository [PrimeLabCUDA (primelab-cuda)](https://github.com/sapinedamo/primelab-cuda), which provides the CUDA prime-sieving and prime-table infrastructure used on ManuPC. The project-specific search kernels, exact numerical certificates and independent CPU verification routines are archived in this repository for reproducibility. PrimeLabCUDA is currently a private repository; access to its source requires permission.

## The problem and the significance of the project

**The main objective is an exact existence classification for primitive Campana points on the projective line with three marked points and signatures of the form $(2,k,\ell)$.** This is an infinite family of arithmetic problems. Proposition 88.2 of the manuscript shows that the proposed classification is equivalent to excluding two minimal cases, $(2,4,6)$ and $(2,5,5)$. R18 excludes the third former frontier case, $(2,4,7)$, under the comparison framework described below. The two minimal cases remain open. The distinction between [exact powers and full integers](docs/PowerfulNumbers.md#the-exact-power-cases) explains what remains.

[Geometric background](#from-orbifold-geometry-to-integer-equations) · [The two decisive signatures](#why-two-signatures-decide-the-entire-family) · [Consolidated implications](#consolidated-implications-and-dependencies) · [Erdős 366](#erdos-366-unit-gap-classification) · [Implications](#what-a-complete-resolution-would-establish) · [Erdős and powerful numbers](#powerful-numbers-and-consecutive-integers) · [Current bounds](#what-is-settled-under-s) · [Proof dependencies](#what-the-comparison-hypotheses-mean) · [Reproduction](#reproduce-the-evidence)

### From orbifold geometry to integer equations

Campana's theory of orbifolds assigns a multiplicity to each marked divisor. It provides an arithmetic framework that interpolates between rational points and integral points and connects questions of finiteness with the geometry of the underlying pair. A basic test case is the projective line with three marked points, $0,1,\infty$, and integer multiplicities $m_0,m_1,m_\infty\ge2$. The associated orbifold divisor is

$$
\Delta=\left(1-\frac1{m_0}\right)[0]
+\left(1-\frac1{m_1}\right)[1]
+\left(1-\frac1{m_\infty}\right)[\infty].
$$

Its log canonical degree is

$$
\deg(K_{\mathbb{P}^1}+\Delta)=1-\frac1{m_0}-\frac1{m_1}-\frac1{m_\infty}.
$$

Positive degree is the hyperbolic (general type) case. The orbifold Mordell problem asks for finiteness of Campana points under the appropriate arithmetic conditions. See [Campana's foundational paper](https://doi.org/10.1007/s00229-005-0570-5) ([preprint](https://arxiv.org/abs/math/0410469)) and [Poonen's exposition on the projective line with three fractional points](https://math.mit.edu/~poonen/slides/campana_s.pdf).

Here we use the **standard model over $\mathbb{Z}$**, over the rational field, and impose the weak (non-classical) multiplicity condition at every finite prime. A rational point outside the marks is represented by $t=a/b$, where $\gcd(a,b)=1$, $b>0$ and $a(a-b)\ne0$. At any prime $p$, the orders of contact with the three marked sections are precisely $v_p(a),v_p(a-b),v_p(b)$. For each mark a positive order must be at least its multiplicity. Thus the three positive integers $|a|,|a-b|,b$ are pairwise coprime, and one is the sum of the other two. Conversely, every such labelled triple determines a rational point satisfying the prescribed contact conditions. This dictionary, including all real placements, is Proposition 16.1 of the [manuscript](paper/Weak_Campana_Sums_R18.pdf).

A positive integer $N$ is *$m$-full* if every prime dividing $N$ has exponent at least $m$. In particular, $2$-full integers are called powerful. The unit $1$ is $m$-full for every $m$ because it has no prime factors. The condition allows unequal orders. For example, $72=2^3 3^2$ is powerful. It is neither a square nor a cube. Likewise, $2^4 3^5$ is fourth-full.

The family studied here asks for pairwise coprime positive $A,C,J$ satisfying one of the following two equations.

$$
J=A+C,\qquad J=|A-C|>0,
$$

where $J$ is powerful, $A$ is $k$-full and $C$ is $\ell$-full, with $2\le k\le\ell$. The sign and the ordering of the inputs account for all placements of the labelled entries. The unit remains allowed. For $(2,k,\ell)$ the hyperbolic threshold is $1/k+1/\ell<1/2$.

### Why this is connected to abc and generalized Fermat equations

The classical generalized Fermat equation $x^r+y^s=z^t$ imposes perfect-power conditions. Requiring each positive contact order to be divisible by the prescribed multiplicity gives the classical orbifold condition. The weak Campana condition only requires the order to reach the threshold. Thus perfect-power solutions form a subfamily of the weak problem, and a proof for exact powers alone cannot exclude general full integers. For instance, excluding $(2,4,6)$ excludes primitive positive solutions to $x^4+y^6=z^2$ and to its difference variants, as well as all the corresponding mixed-order full-integer equations.

The abc conjecture predicts finiteness in the hyperbolic region. To see the mechanism, write the positive primitive sum as $u+v=w$ with $w=M=\max(u,v,w)$ and thresholds $r,s,t$ assigned to the three entries. Write $\mathrm{rad}(uvw)$ for the product of the distinct prime divisors of $uvw$. Then

$$
\mathrm{rad}(uvw)\le M^{1/r+1/s+1/t}.
$$

The usual abc inequality $M\le K_\varepsilon\mathrm{rad}(uvw)^{1+\varepsilon}$ would give an upper bound for $M$ when $1/r+1/s+1/t<1$, by choosing $\varepsilon>0$ sufficiently small. Such finiteness alone permits exceptional solutions. The present project seeks effective numerical bounds and, where possible, emptiness of the relevant Campana point sets.

The surrounding literature includes [Browning and Verzobio, *Sums of three powerful numbers*](https://arxiv.org/abs/2608.24512), on counting primitive Campana points of bounded height, and [Dahmen and Siksek, *Perfect powers expressible as sums of two fifth or seventh powers*](https://doi.org/10.4064/aa164-1-5), on perfect-power equations. The analytic framework developed in this repository uses the [OpenAI absolute spectral-height inequalities](#what-the-comparison-hypotheses-mean), ramified covers and local arithmetic estimates to obtain explicit constraints on the more general full-integer problem.

## Why two signatures decide the entire family

For ordered thresholds, existence is monotone downwards. A witness for a signature is also a witness for any signature obtained by decreasing its multiplicities. Conversely, emptiness propagates upwards. Therefore, one can prove infinitely many exclusions at once by excluding the minimal signatures of an upward-closed region.

There are explicit witnesses on the proposed nonempty side of the boundary.

| Identity | Assignment of $(J,A,C)$ | Signatures witnessed |
| --- | --- | --- |
| $1+8=9$ | $(9,8,1)$ | $(2,3,\ell)$ for every $\ell\ge3$, and the ordered family with $k=2$ |
| $3^4-2^5=7^2$ | $(49,81,32)$ | $(2,4,5)$ and $(2,4,4)$ |
| $11^4+3^5=122^2$ | $(14884,14641,243)$ | Another witness for $(2,4,5)$ and $(2,4,4)$ |

The two last triples have input minimum orders four and five. They show why the boundary cannot be moved further down. For the first identity, the unit has no finite prime-order restriction, even when the multiplicity is arbitrarily large.

The complementary region has just two minimal signatures.

| Ordered region | A single exclusion that decides the whole region | R18 status |
| --- | --- | --- |
| $k=4$, $\ell\ge6$ | $(2,4,6)$ | Open. Some higher signatures, including $(2,4,7)$, are already excluded under the adopted framework. |
| $\ell\ge k\ge5$ | $(2,5,5)$ | Open. Stronger signatures have separate exclusions. |

Proposition 88.2 establishes an **unconditional logical equivalence** (the exclusions themselves still need to be proved). Both minimal signatures are empty if and only if the following existence classification holds for every $3\le k\le\ell$.

A primitive weak sum of signature $(2,k,\ell)$ exists exactly when $k=3$, or when $k=4$ and $\ell\le5$.

For $k=2$ the first witness already establishes existence. Excluding the two cases would therefore prove the stated classification for the entire family with first multiplicity two. The same proposition gives a sharp arithmetic formulation. Define

$$
\mu(N)=\min_{p\mid N}v_p(N)\quad(N>1),\qquad\mu(1)=+\infty.
$$

For every primitive weak sum with powerful output and both inputs fourth-full, the proposed sharp universal inequality is

$$
\mu(A)+\mu(C)\le9.
$$

Indeed, if two minima of at least four sum to ten or more, their ordered pair dominates either $(4,6)$ or $(5,5)$. The two witnesses with minima $(4,5)$ attain equality. In particular, every surviving $(2,4,5)$ triple would have exact minimum orders four and five on the respective high inputs.

## Consolidated implications and dependencies

Here **None** means that the result does not require the exclusion of either remaining signature. It does not remove the hypotheses of a cited theorem. The results are presented within the paper's comparison framework. The new unit-gap derivation in R18.1 discharges both specific comparison assumptions by applying statements from the pinned OpenAI spectral-height preprint (ASH). Its general theorems and the arithmetic proof still await independent human review.

| Implication | Established in the manuscript or consequence of the proposed exclusion | Signature still needed |
| --- | --- | --- |
| **Averaged reflection S** | Theorem 148.3 derives the rule for the specified common metric and common order profile. Corollary 148.4 retains the other arithmetic hypotheses. | None |
| **Erdős 366** | Negative answer using ASH as stated. R18.1 derives the required degree-24 and degree-48 comparisons separately and checks the common finite interval below $2^{88}$. No use of S. See the [unit-gap proof](#erdos-366-unit-gap-classification). | None |
| Cube-full neighbours | The only pairs (cube-full, powerful) at distance one are $(8,9)$ and $(12167,12168)$ under the unit-gap theorem. In particular there are no consecutive cube-full integers. | None |
| Neighbours of fourth-full integers $X>1$ | Each of $X-1$ and $X+1$ has a simple prime divisor, by Theorem 64.3 with its hypotheses. | None |
| **Erdős 364** | Three consecutive powerful integers are excluded under Theorem 64.3. OpenAI supplies a separate proof of the Erdős–Mollin–Walsh conjecture. | None |
| **Erdős 137, length three** | For $n\ge1$, the product $n(n+1)(n+2)$ cannot be powerful by Theorem 64.3. Longer products are outside this deduction. | None |
| **Erdős 936, powers of two** | For $m\ge1$, the only powerful numbers among $2^m\pm1$ are 1 and 9, under Theorem 64.3. The factorial variants are separate. | None |
| Fermat numbers | Every $2^{2^j}+1$ has a simple prime divisor under Theorem 64.3, giving infinitely many base-two non-Wieferich primes. | None |
| Three powerful terms in arithmetic progression | Under Hypothesis 34.1 and the stated checks, the step satisfies $d\ge6$ and the centre satisfies $x<2^{34}d^{12.409}$. The unit-gap specialization in R18.1 does not remove the hypotheses for the general step. | None |
| Higher signatures | Exclude $(2,4,7)$, $(2,5,6)$ and all signatures dominating either, under their respective rational and relative inputs. | None |
| Exact powers with equal exponents | For coprime $a>b>0$ and $m\ge5$, each of $a^m\pm b^m$ has a simple prime divisor under Theorems 120.1 and 56.4. Both signs have fourth-power counterexamples. | None |
| Exact powers with mixed exponents | For coprime positive bases and $4\le r\le s$, $r+s\ge10$, the proofs cover all sums. Only $a^4-b^6>0$ with odd bases and a powerful nonsquare output remains among the differences. | None for the reduction |
| Generalized Fermat in that range | With all the relevant inputs, the result cannot be $z^t$ with $t\ge2$. In the outstanding orientation, Corollary 73.5 excludes squares and Theorem 92.1 excludes cube-full outputs. | None |
| Separation with common factors | For distinct inputs of maximum $M$, the gap exceeds $M^{1/17}$ for fourth- and sixth-full inputs and $M^{1/14}$ for fifth-full inputs, under Theorem 105.4. | None |
| Restrictions on possible witnesses | Exact minimum prime orders $(4,6)$ or $(5,5)$. In the latter case at least one input must fail to be a perfect power of any exponent greater than one. Uses the higher-signature and fifth-power exclusions. | None for the restrictions |
| **Entire region $k=4,\ell\ge6$** | Every sum and positive absolute difference of coprime fourth- and sixth-full inputs would have a simple prime divisor. Includes the outstanding exact-power difference. | **$(2,4,6)$** |
| Product of three terms in arithmetic progression | $(x-d)x(x+d)$ would have a simple prime divisor for coprime $x>d>0$ if the step is cube-full, or if the centre is cube-full and the step powerful. | **$(2,4,6)$** |
| **Entire region $\ell\ge k\ge5$** | Every sum and positive absolute difference of coprime fifth-full inputs would have a simple prime divisor, allowing unequal prime orders within each input. | **$(2,5,5)$** |
| **Complete existence classification $(2,k,\ell)$** | For $2\le k\le\ell$, existence would be equivalent to $k\le3$, or $k=4$ and $\ell\le5$, with the unit permitted. | **Both** |
| **Sharp bound on orders** | If both inputs are fourth-full and the output is powerful, $\mu(A)+\mu(C)\le9$ would hold. Explicit examples attain nine. | **Both** |
| Rigidity of $(2,4,5)$ | Every witness would have respective minimum orders exactly four and five. | **Both** |

Here $\mu(N)$ is the least positive prime order of $N$, with $\mu(1)=+\infty$. A simple prime divisor has exponent one. See [the detailed implications and assumptions](docs/PowerfulNumbers.md) for proofs, theorem references and examples.

## Erdos 366 unit-gap classification

**R18.1: a negative answer derived from the cited OpenAI theorems, with the finite step independently reproduced.** The two specific comparison assumptions isolated in R18 are discharged for the unit-gap problem. The proof uses the external spectral statements as theorems. It does not require S, $(2,4,6)$ or $(2,5,5)$. It is not a claim that ASH has been independently established, formally verified or accepted by the mathematical community.

| Route | Analytic deduction, with ASH as stated | Required finite endpoint |
| --- | --- | --- |
| Degree 24 over the rationals | ASH Theorem 3.3 and Section 2 (common Witt lattice, arbitrary interleavings and weights); $\log_2 X<87.351$. | $2^{88}$ |
| Relative degree 48 over $\mathbb{Q}(\sqrt{3})$ | ASH Theorem 10.2 and Lemma 10.3, plus the elementary dominant-flag bound. Discarding the two extra simple-centre gains still gives $\log_2\max(X,B)<85$. | $2^{85}$ (covered by $2^{88}$) |

An exact rational check reproduces the original 81-bit estimate with its two gains, and certifies a margin greater than 0.1267 for the simpler 85-bit alternative. The finite calculation covers the entire interval required by either route.

| Upper endpoint (strict) | Cube-full inputs greater than one | Both signed neighbours | Powerful predecessors | Powerful successors |
| --- | ---: | ---: | ---: | ---: |
| $2^{84}$ | 1,238,588,366 | 2,477,176,732 | 0 | 2 |
| $2^{88}$ | 3,127,300,176 | 6,254,600,352 | 0 | 2 |

The only pairs with the cube-full entry first are $(8,9)$ and $(12167,12168)$, and in each pair the powerful entry is larger. Both searches ran on an RTX 3050 Laptop GPU (CUDA 12.9), without CPU fallback. An independent CPU enumeration and exact cube-factor test reproduce the classification throughout the 88-bit interval. Section 174 of the [revised paper](paper/Weak_Campana_Sums_R18_1.pdf) (pp. 655–658, Propositions 174.1–174.2, Lemma 174.3 and Theorem 174.4), the [reproducibility package](unit-gap/README.md) and the [88-bit execution record](unit-gap/records/check88.txt) contain the proof and evidence.

The classification agrees with the earlier conditional results of DeLise and justin (see bibliography and the [audit notes](unit-gap/README.md)). OpenAI's [Lean scope statement](https://github.com/openai/math/blob/main/lean/docs/385.md) explicitly states that the formalization for this family does not cover the main spectral-height results used here. Peer review and independent verification of those analytic statements remain essential.


## What a complete resolution would establish

If both frontier cases are proved empty and all proof dependencies are validated, the program would achieve the following.

| Consequence | Meaning |
| --- | --- |
| Complete signature classification | Decide existence for every sorted $(2,k,\ell)$, including every hyperbolic signature of this form over the standard rational model. |
| Exact emptiness on a geometrically defined region | Show that all the corresponding three-point rational Campana sets with $k=4,\ell\ge6$ or $k\ge5$ are empty. This is stronger than finiteness on those sets. |
| Sharp prime-order constraint | Establish the universal bound nine above, with explicit equality examples. |
| Simple prime divisors | For coprime positive inputs, both the sum and every positive absolute difference would have a prime of exponent exactly one whenever the inputs are fourth-full and sixth-full, or both are fifth-full. |
| Fifth-full inputs | Theorem 120.1 treats exact fifth powers under its own assumptions. Excluding $(2,5,5)$ would extend the conclusion to **all** coprime fifth-full inputs, including unequal prime exponents within a single input. [Fourth-power counterexamples for both signs](docs/PowerfulNumbers.md#why-five-would-be-sharp) show sharpness. |
| Mixed powers and generalized Fermat equations | For coprime positive $a,b$ and integers $r,s\ge4$ with $r+s\ge10$, each positive sum or absolute difference of $a^r,b^s$ would have a simple prime. In particular, it could never equal $z^t$ for a positive integer $z$ and $t\ge2$. The two mixed witnesses above attain $r+s=9$. |
| Products in arithmetic progression | Excluding $(2,4,6)$ would rule out a powerful product $(x-d)x(x+d)$ for **every cube-full step** $d$ with $x>d>0$ and $\gcd(x,d)=1$. The two endpoints may share a prime. |

**What is already known within the draft.** For coprime integers $a>b>0$, Theorems 120.1 and 56.4 together give a simple prime in each of $a^m+b^m$ and $a^m-b^m$ for every $m\ge5$ under their stated inputs. With the additional exclusion of $(2,5,6)$, any witness for $(2,5,5)$ would require at least one input that is **not a perfect power of any exponent greater than one**. For exact powers with $r,s\ge4$ and $r+s\ge10$, combining the R18 results already covers the sum. For positive differences the only case these arguments leave is $a^4-b^6>0$ with odd bases and a nonsquare powerful output. [Proofs and precise assumptions](docs/PowerfulNumbers.md#the-exact-power-cases).

**Scope.** The proposed classification would decide existence by signature. Listing all points on the nonempty signatures remains a separate problem. For example, Theorem 79.1 finds exactly two $(2,4,5)$ triples below 70 bits. Corollary 101.1 leaves room for others at larger heights. The proposed classification covers the standard rational model with no omitted primes. If 2 is omitted, even $1+1=2$ passes all the remaining tests. The manuscript also gives a separate [finiteness result](docs/PowerfulNumbers.md#related-results-in-the-manuscript) for a wider class of models. The general Campana, abc and Beal problems lie outside this existence classification.

**If a witness exists.** A single example in either open case would refute the bound nine while remaining compatible with hyperbolic finiteness. Under the separate R18 exclusions of $(2,4,7)$ and $(2,5,6)$, the two open cases are the only undecided cells. A witness at six must have input minima $(4,6)$ and one at five must have $(5,5)$. Even after relabelling, the same triple could not witness both. [See the argument and its assumptions](docs/PowerfulNumbers.md#what-if-a-witness-exists).

## Powerful numbers and consecutive integers

A **powerful** number is 2-full. A **cube-full** number is 3-full. For example, $432=2^4\cdot3^3$ is cube-full even though it is not a perfect power. A **simple prime divisor** of $N$ is a prime that occurs exactly once in its factorization. A positive integer is powerful exactly when it has no simple prime divisor.

[Erdős problem 366](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/366.lean) asks whether a powerful positive integer $n$ can have a cube-full successor $n+1$. **The order matters.** The examples $8+1=9$ and $12167+1=12168$ put the cube-full term first. Both witness the reverse direction.

| Question | What follows and which assumptions it uses |
| --- | --- |
| **366** · Powerful predecessor of a cube-full integer | R18.1 derives the two required comparisons from ASH on the actual unit-gap profiles and reproduces the finite classification through 88 bits. The negative answer uses the cited ASH theorems as stated. Neither open signature is required. |
| **364** · Three consecutive powerful integers | Already excluded under the rational comparison, local rules and checks of Theorem 64.3. The [OpenAI paper on Erdős–Mollin–Walsh](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/The-Erdos-Mollin-Walsh-conjecture-and-gaps-in-powerful-progressions-December-14-2026/paper.pdf) gives a separate proof. |
| **137, length three** · Can the product of three consecutive positive integers be powerful? | The same Theorem 64.3 rules this out even when only the product is assumed powerful. Longer products require other arguments. |
| **936, powers of two** · When are $2^m-1$ or $2^m+1$ powerful? | Under Theorem 64.3, for $m\ge1$ the only cases are $2^1-1=1$ and $2^3+1=9$. The factorial variants are separate. |

**Why the unit matters.** Theorem 64.3 excludes $(2,4,8)$ under its stated inputs. Setting the eight-full entry to 1 shows that every fourth-full $X>1$ has a simple prime in **each** of $X-1$ and $X+1$. This covers $X=2^m$ for $m\ge4$. In problem 366, a cube-full $X$ could still have a prime of order exactly three. The exclusions at $(2,4,6)$ and $(2,5,5)$ alone do not address that case.

**Why the product matters.** If $x>1$ and $(x-1)x(x+1)$ is powerful, coprimality of $x$ and $x^2-1$ makes both factors powerful. Then $x^2$ is fourth-full and $x^2-1$ is its powerful predecessor, contradicting the unit argument. For a cube-full step $d$ coprime to $x$, the same identity gives the [square-input case of $(2,4,6)$](docs/PowerfulNumbers.md#products-with-a-variable-step) through $x^2-d^2=(x-d)(x+d)$.

[Proofs, exact hypotheses, prime-order restrictions and further consequences](docs/PowerfulNumbers.md) · [R18 statement matrix](new18/audit/matrix.tsv)

## How the proof strategy and the tower fit together

The research combines three complementary stages.

1. **Global height inequalities.** Apply the rational or relative spectral-height comparisons to suitable ramified covers. Averaged reflection $S$ refines certain real-place terms and improves the resulting inequalities. The [dependency table](#what-the-comparison-hypotheses-mean) records exactly which comparisons are used. These bounds reduce infinite problems to explicit finite ranges.
2. **Local arithmetic.** Impose prime valuations, congruences, signs, relative sizes and coprimality. Project the necessary conditions onto smaller lists of possible inputs or exceptional factors.
3. **Finite certification.** Exhaust the resulting search domains with reproducible CPU and GPU computations and exact integer checks, including the nonprimitive returns. A candidate list is a necessary-condition list. A remaining entry does not certify a Campana point.

For the two minimal cases the height variable is $h=\log_2\max(A,C)$. The direct certified lower cutoffs recorded in R18 are $83$ and $87$ bits.

| Signature | R18 possible height with $S$ | Sufficient uniform height target for exclusion | Remaining width in bits |
| --- | --- | --- | ---: |
| $(2,4,6)$ | $83\le h<144.315$ | $h<83$ | 61.315 |
| $(2,5,5)$ | $87\le h<149.212$ | $h<87$ | 62.212 |

A proof can also close a signature by ruling out every remaining local branch directly, without reducing its global ceiling to the indicated target. The width in bits measures a gap between height bounds. It gives no probability of existence.

In the signature tower at the top of this README, a green check indicates a known witness, a star marks a first exclusion in an indicated comparison family, a cross marks an exclusion inherited or established in that family, and teal cells use averaged reflection. An amber H marks an effective height bound with a remaining search problem. For existence classification, the two amber cells at $(2,4,6)$ and $(2,5,5)$ are decisive. The comparison assumptions indicated by the colours must be retained when interpreting any exclusion.

**Research status.** The project accepts the stated OpenAI comparisons and $S$ within their hypotheses. R18.1 is a cumulative AI-assisted research draft. The local derivations, domain coverage, numerical certificates and applicability of the global inputs remain subject to independent mathematical and computational review. The results reported below refer to the published R18 snapshot.

## What is settled under S?

**(2,4,7) is excluded in all placements. The signatures (2,4,6) and (2,5,5) remain open.** R18 takes the cited OpenAI results and averaged reflection S as working inputs. The local arguments and finite searches in this research draft remain subject to independent review. The [dependency table](#what-the-comparison-hypotheses-mean) identifies which results are used.

A weak sum is a triple of pairwise coprime positive integers, one the sum of the other two. A number is *k-full* if each positive prime order is at least k. The unit is allowed. Write A and C for the k-full and ℓ-full entries in (2,k,ℓ). The remaining entry J must be powerful, meaning 2-full. For a sum, the first letter identifies the larger input. For a difference, it is the minuend. At equal thresholds take A > C.

| Signature | R17 with S | R18 with S | Remaining question |
| --- | --- | --- | --- |
| (2,4,7) | Excluded | **Excluded** | Independently check the comparison arguments and the exhaustive search. |
| (2,4,6) | C−A in [86,108.861). Sum below 128. | C−A in **[87,106)**. Sum below **127.48**. A−C below **144.315**. | Find or exclude a compatible partner in each of five remaining branches. |
| (2,5,5) | Below 149.218, or 148.263 if 5 divides J | Below **149.212**, or **148.242** if 5 divides J | Resolve the sums and the differences with A > 6C. |

## Interval comparison for every iteration

The height is $h=\log_2\max(A,C)$, $m=v_2(A)$ and $n=v_2(C)$. At (2,5,5), the rows with r concern a short difference $A\le6C$, where $r$ is the number of primes $p$ with $v_p(AC)\ge6$. The final row includes every sum and the longer differences. The ranges are necessary conditions. An empty set denotes exclusion under the assumptions of its column. The left endpoint is included and the right endpoint is strict. Bold entries changed in R18.

### With averaged reflection S

<!-- with-S -->

| Signature | Case | R14 | R15 | R16 | R17 | R18 |
| --- | --- | --- | --- | --- | --- | --- |
| (2,4,6) | C−A, m=0 | [86,109.50) | [86,109.50) | [86,109.50) | [86,108.861) | **[87,106)** |
| (2,4,6) | C+A, m=0 | ∅ | ∅ | ∅ | ∅ | ∅ |
| (2,4,6) | C+A, m=5 | ∅ | ∅ | ∅ | ∅ | ∅ |
| (2,4,6) | A+C, n=0 | [83,128.55) | [83,128) | [83,128) | [83,128) | **[83,127.48)** |
| (2,4,6) | A−C, n=0 | [83,144.35) | [83,144.35) | [83,144.35) | [83,144.35) | **[83,144.315)** |
| (2,4,6) | A+C, n=7 | [83,109.12) | [83,109.12) | [83,109.12) | ∅ | ∅ |
| (2,4,6) | A−C, n=7 | [83,121.54) | [83,121.54) | [83,121.54) | [83,121.54) | **[83,121)** |
| (2,4,7) | A+C | [85,121) | [85,119) | ∅ | ∅ | ∅ |
| (2,4,7) | A−C | [85,129.125) | [85,128) | [96.550,127.5) | ∅ | ∅ |
| (2,5,5) | A−C, r=1 | ∅ | ∅ | ∅ | ∅ | ∅ |
| (2,5,5) | A−C, r=2 | ∅ | ∅ | ∅ | ∅ | ∅ |
| (2,5,5) | A−C, r=3 | ∅ | ∅ | ∅ | ∅ | ∅ |
| (2,5,5) | A−C, r=4 | ∅ | ∅ | ∅ | ∅ | ∅ |
| (2,5,5) | Other cases, including sums | [87,149.225) | [87,149.223) | [87,149.223) | [87,149.218) | **[87,149.212)** |

<!-- end-with-S -->

### Without averaged reflection S

<!-- without-S -->

| Signature | Case | R14 | R15 | R16 | R17 | R18 |
| --- | --- | --- | --- | --- | --- | --- |
| (2,4,6) | C−A, m=0 | [86,109.50) | [86,109.50) | [86,109.50) | [86,108.861) | **[86,106)** |
| (2,4,6) | C+A, m=0 | [86,115.290) | [86,115.290) | [86,115.290) | [86,115.290) | [86,115.290) |
| (2,4,6) | C+A, m=5 | [86,98.125) | [86,98.125) | [86,98.125) | [86,98.125) | [86,98.125) |
| (2,4,6) | A+C, n=0 | [83,141.22) | [83,141.22) | [83,141.22) | [83,141.22) | [83,141.22) |
| (2,4,6) | A−C, n=0 | [83,144.35) | [83,144.35) | [83,144.35) | [83,144.35) | **[83,144.315)** |
| (2,4,6) | A+C, n=7 | [83,121.65) | [83,121.65) | [83,121.65) | [83,121.65) | [83,121.65) |
| (2,4,6) | A−C, n=7 | [83,121.54) | [83,121.54) | [83,121.54) | [83,121.54) | **[83,121)** |
| (2,4,7) | A+C | [85,129.125) | [85,128) | [94.137,127.5) | [94.137,127.5) | [94.137,127.5) |
| (2,4,7) | A−C | [85,129.125) | [85,128) | [96.550,127.5) | ∅ | ∅ |
| (2,5,5) | A−C, r=1 | [90,106) | [90,106) | [90,105) | [90,105) | [90,105) |
| (2,5,5) | A−C, r=2 | [90,105) | [90,105) | [90,103) | [90,103) | [90,103) |
| (2,5,5) | A−C, r=3 | [90,103) | [90,103) | ∅ | ∅ | ∅ |
| (2,5,5) | A−C, r=4 | [90,100) | ∅ | ∅ | ∅ | ∅ |
| (2,5,5) | Other cases, including sums | [87,149.298) | [87,149.296) | [87,149.296) | [87,149.296) | [87,149.296) |

<!-- end-without-S -->

Page 2 of the manuscript lists both R18 columns. Page 3 displays the signature tower. The [map](paper/Campana_Map_R18.pdf) puts the tower first, the two sets of assumptions on page 2 and a comparison of the remaining intervals on page 3. Teal identifies exclusions using S. The earlier relative route to (2,5,7) also remains available.

## What remains at (2,4,6)

The five rows distinguish the orientation and dyadic orders. The [projection for A > C](new18/odd/section.tex) combines four comparisons. The [opposite orientation](new18/reverse/section.tex) splits the ratio interval separately for each C. The limits are strict.

| J | (m,n) | R17 count of C | R18 count of C | Removed | R18 h | R18 upper limit on log₂ C |
| --- | --- | ---: | ---: | ---: | --- | ---: |
| C−A | (0,0) | 165,738 | 126,178 | 39,560 | [87,106) | 106 |
| A+C | (0,0) | 744,892 | 645,896 | 98,996 | [83,127.48) | 117.50 |
| A−C | (0,0) | 6,889,490 | 6,458,261 | 431,229 | [83,144.315) | 137.872 |
| A−C | (5,0) | 298,686 | 270,354 | 28,332 | [83,114) | 110.906 |
| A−C | (0,7) | 253,390 | 232,474 | 20,916 | [83,121) | 113.917 |
| **Sum of row counts** | | **8,352,196** | **7,733,163** | **619,033** | | |

A value of C may appear in several rows. These counts are upper bounds within each row. Each entry still needs a compatible coprime partner. For C−A, the projection removes 8,063 inputs. The lower and forced fourth-power checks together remove another 6,723 distinct inputs. The last 24,774 removals cover every remaining C at height at least 106. Among the 126,178 remaining inputs, 80,681 are squares.

### R18 search evidence

| Branch and domain | Processor | Positions before internal filters | Primitive powerful |
| --- | --- | ---: | ---: |
| [C−A, 86 ≤ c < 87](new18/reverse/README.md) | CPU | 17,430,284,156 | 0 |
| [C−A, forced fourth powers](new18/reverse/README.md) | CPU | 10,864,827,731 | 0 |
| [C−A, square A, 106 ≤ c < 108.861](new18/reverse/README.md) | CPU | 491,927,633,238 | 0 |
| [C−A, nonsquare A, same heights](new18/gpu/README.md) | CUDA | 933,374,308,366 | 0 |
| [A+C, odd upper band](new18/odd/README.md) | CPU | 7,583,341,187 | 0 |
| [A−C, m = 5 and a ≥ 114](new18/direct/README.md) | CUDA | 89,100,195,991 | 0 |
| [A−C, n = 7 and a ≥ 121](new18/direct/README.md) | CUDA | 96,794,815,839 | 0 |

The two CUDA jobs processed **1,119,269,320,196 positions**, excluding controls. For nonsquare A, 6,333 powerful differences survived. Independent factorization and gcd checks showed that all were nonprimitive. For the two even-input rows, 68,726 device returns led to zero powerful differences. All ordered input digests were reproduced on the CPU. These figures measure the indicated search domains. They do not estimate the probability of a solution in a remaining interval.

## What remains at (2,5,5)

At height at least 144.06, J is an odd square with squarefree root. Write A = Xu⁵ and C = Yv⁵, retaining the full contribution of 5 and all orders at least six in X,Y. A second Witt digit strengthens the reciprocal inequality to give log₂(A/C) > 16.217. Nine local profiles refine the [ordered exceptional pairs](new18/five/refined.csv.gz). Signed square tests then exclude the top product ranges. The [remaining pairs](new18/five/remaining.csv.gz) still require compatible squarefree multipliers u,v.

| Even input | R17 ordered pairs | R18 after inequalities | R18 after search | Coefficient pairs | Necessary product bound |
| --- | ---: | ---: | ---: | ---: | --- |
| C | 3,866 | 2,964 | 2,750 | 2,229 | $XY<2^{63}$ |
| A | 658 | 489 | 440 | 393 | $XY<2^{52}$ |

The signed searches processed **26,020,566,520,877** values. The final integer square test rejected the one surviving value. Altogether the ordered list fell from **4,524 to 3,190** entries.

When 5 divides J in this height range, at most **276** coefficient pairs remain for even C and **49** for even A by the fifth-power residue classes modulo 25.

[Corollary 171.6](new18/five/section.tex) restricts the joint branch $3\mid A$ and $5\mid J$ from 144.06 bits. Either $Y=1$ or $X=1$ and $Y=7^e$ for $6\le e\le9$. For even A the latter requires $e=6$. If $2\mid A$ and $3^6\mid A$ as well, only three values of X remain with Y = 1.

$$
X \in \{3^7\cdot 11^6,\ 3^8\cdot13^6,\ 3^7\cdot23^6\}.
$$

The [branch check](new18/five/branch.log) records the residue and height restrictions. These are three exceptional factors, each admitting a range of multipliers.

Reducing the exceptional exponents modulo five can identify several ordered pairs. The two columns therefore count different objects. The [proof and numerical certificates](new18/five/README.md) apply to both signs. Below 144.06 bits the high-height restrictions on the exceptional factors need not hold.

## Scope of the averaged rule

R18 **accepts S** on the stated data. Theorem 148.3 derives it from the filtered volume theorem, local estimates and null-profile results cited there. The derivation uses one common real metric and a common order profile. For a constant nonrational mark P the reflected term is

$$
D_{\mathrm{av}}(a)=\left(1-2\frac{r_1(\mathbb{Q}(P))}{[\mathbb{Q}(P):\mathbb{Q}]}\right)D_+(a).
$$

### What the comparison hypotheses mean

The main external source is OpenAI, [*Absolute spectral height inequalities on the projective line*](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/paper.pdf), 14 December 2026, pinned revision `d8a83e95f2`. The following distinctions are important.

| Input | Exact source or role | Status in the R18 proof framework |
| --- | --- | --- |
| Ordinary absolute spectral-height comparison | OpenAI Theorems 2.1 and 3.3 (nonrational marks for unrestricted weights); the rational Gaussian/dihedral specializations in R17, including the comparison in the fourfold and dihedral sections | Accepted external theorems; verify their application to each fibre |
| Averaged reflection S | R17 Theorem 148.3 and Corollary 148.4, using OpenAI Theorem 8.4, (6.3), Lemmas 6.18, 9.2, 9.6 and 3.2, together with Davenport's 1937 Möbius estimate | Derived in the manuscript for its stated data; accepted as a working input, not a separate conjecture |
| Local gain estimates | Contact depths, derivative valuations, flag admissibility, exceptional primes (especially 2 and 3), nonrationality of the marks, and explicit Gaussian/dihedral profiles | Mathematical lemmas and specializations in this manuscript; external comparison results do not automatically certify them |
| Finite exhaustion | Directed rounding, candidate-domain completeness, exact arithmetic and the CPU/CUDA searches and controls | Recorded computational evidence; a full independent reproduction is distinct from checking hashes and controls |
| Cube-full neighbours | Degree 24 under Theorem 32.1, or relative degree 48 over $\mathbb{Q}(\sqrt{3})$ under Hypothesis 34.1 | For problem 366 the specific instances follow from ASH in the new unit-gap section. The general variable-gap statements retain their own hypotheses. Neither route needs averaged reflection S. |
| Relative comparison | OpenAI Theorem 10.2 specialized over the real quadratic field of discriminant 5 | Separate input for the relative route to (2,5,6) and its consequences, not an additional input to the (2,4,7) rational route |

In particular, the (2,4,7) difference theorem (163.3) does not use S; the sum theorem (156.1) does, and their combination is Corollary 163.4. No separate unproved global conjecture is explicitly invoked in that rational route beyond accepting the cited comparisons. Independent review of the deduction of S, applicability, local arguments and finite exhaustion is pending. The [statement matrix](new18/audit/matrix.tsv) records dependencies and proof locations. The source parser checks document structure only. The historical R17 PDF and tag retain their original wording.

## The R17 exclusion at (2,4,7)

The relevant dihedral fibres have no real lines for this difference. The inverse Gaussian test already uses all eight real lines. The reflected rule therefore gives no additional saving here. The calculation instead uses the smaller input C to restrict its possible fourth-full partners.

1. The [analytic refinement at three](new17/seven/README.md) reduces the R16 list of 43,796 possible C to 43,465 and forces a fourth power on 64 additional inputs. These are necessary input conditions.
2. The [device search](new17/lower/README.md) starts from a larger R15 list with the endpoint cuts, independently of this new refinement. It tests 4,903,870 progressions in 66 groups. A second construction reproduces all 66 input digests.
3. The host checks each returned position with exact arithmetic. Coprimality is essential. The [separate CPU calculation](new17/nonprimitive/README.md) reconstructs the nonprimitive powerful differences in the pure family.

For instance, $x=746545865$ and $y=57613$ yield $x^4-y^7=2^2\cdot3^3\cdot103^2\cdot229^2\cdot3389^7$. The gcd of $x^4$ and $y^7$ is $3389^7$. Dividing it out leaves order one at 3389 in the first input.

Write $A=Wx^4$ and $C=wy^7$. The position count precedes the additional device tests. Control positions are excluded.

| Family | Groups | Positions | Returned | Powerful | Primitive |
| --- | ---: | ---: | ---: | ---: | ---: |
| W > 1 | 18 | 46,981,398,312 | 20,480 | 15 | 0 |
| W = 1 and w > 1 | 22 | 270,537,328,701 | 97,293 | 47 | 0 |
| W = w = 1 | 26 | 2,980,192,233,663 | 886,955 | 20 | 0 |
| **Total** | 66 | 3,297,710,960,676 | 1,004,728 | 82 | 0 |

The [original device hashes](new17/device_hashes.py) check the three CUDA transcripts after restoring Windows line endings. The [packet ledger](data/search_247_R17.csv) records the two pure queues and hashes. The [device transcripts](new17/lower) include the two direct controls and the mask controls. A [sequential CPU translation](new17/seven/partner-audit.md) checks the generated kernels on constructed examples.

Without S, [44,094 possible C](data/Campana_247_R17.csv) remain for the **sum** alone. Of these, 23,079 require W = 1. The two sum columns encode the ordinary and reflected flags. A value of 0 excludes an input, 1 requires a fourth power and 2 retains the broader fourth-full case. See the [counts by bit](data/strata_R17.csv).

Raising either threshold preserves an exclusion. Under these assumptions (2,k,ℓ) is excluded whenever k ≥ 4 and ℓ ≥ 7. Consequently at (2,4,6) an odd prime must have order exactly six in C. At (2,5,5) each input must have an order of five or six. The stronger requirement of order five on each input uses the separate relative result at (2,5,6).

## Reproduce the evidence

~~~bash
git clone --branch R18 https://github.com/sapinedamo/weak-campana-sums.git
cd weak-campana-sums
bash verify18.sh extended
~~~

Use a little-endian 64-bit host with Python 3.12, NumPy, SymPy, GNU C++17, OpenMP, GMP with its C++ interface and OpenSSL development files. Leave assertions enabled. The script sets single-threaded BLAS. Some checks require several minutes.

| Command | Coverage |
| --- | --- |
| `bash verify18.sh` | Validate the manifest, past evidence, CUDA transcripts, R18 numerical records, proof index, map and interval tables. |
| `bash verify18.sh domains` | Reconstruct the R18 domains, comparison meshes, input digests and projections. |
| `bash verify18.sh extended` | Run both R18 checks. |
| `bash verify.sh integrity` | Check the SHA-256 manifest. |
| `bash verify17.sh` | Check the snapshot, prior records, R17 transcripts, interval tables, proof index, factor lists and arithmetic controls. |
| `bash verify17.sh domains` | Reconstruct the difference packets twice, compare CPU kernel controls, rebuild the upper-band domain and repeat the independent checks described in the script. |
| `bash verify17.sh extended` | Run both the record checks and the domain checks. |
| `bash verify.sh rebuild` | Rebuild the R15 projections and input domains. |
| `bash verify16.sh extended` | Include the additional R16 pure and upper-end checks. |

For full replays see the component guides for [even differences](new18/direct/README.md), [odd sums and projections](new18/odd/README.md), [larger six-full inputs](new18/reverse/README.md), [nonsquare GPU inputs](new18/gpu/README.md) and [five-full entries](new18/five/README.md). Record verification uses the CPU. The two GPU searches used a GeForce RTX 3050 Laptop GPU with 6 GB, Windows x64, Python 3.14 and CUDA 12 NVRTC. The nonsquare job and the R18.1 unit-gap CUDA search use the companion [PrimeLabCUDA2 package](https://github.com/sapinedamo/primelab-cuda), version 2.0.0. Full replays of the long searches are separate.

From the paper directory, run pdfLaTeX on each R18 source with Latin Modern and TikZ. Repeat until references stabilize. The source fragments under `new18` are embedded in the flat paper. Run `python3 scripts/intervals18.py` to reconcile both sources with the interval tables and plots. Its `--emit` option writes the CSV and both README tables.

### Earlier revisions

[R17 evidence and comparison assumptions](docs/R17.md) · [R16 evidence](docs/R16.md) · [R15 snapshot](https://github.com/sapinedamo/weak-campana-sums/tree/2681e60268c149de70bcd6cb822292d94b751ea0) · [R14 notes](docs/R14.md) · [Git history](https://github.com/sapinedamo/weak-campana-sums/commits/main/)

The manuscript is cumulative. Earlier sections retain the bounds and assumptions at each stage. For the current conclusions start with pages 2–3 and Section 172.
