# From twenty exploratory notes to six papers

The original set had 105 technical statement occurrences and 23 introductory statements. The first nineteen notes account for 99 of the technical occurrences, all retained. The descent lemma shared by 04 and 05 appears once in V. Introductory theorems often repeat a result proved in the body. The counts describe coverage, not a number of independent discoveries.

[Notes.tsv](Notes.tsv) records the original wording, label, destination, page and treatment of all 128 occurrences. Join it to [Results.tsv](Results.tsv) by paper and destination label for the revised statements and proof locations. The keys in the old introductions were local to each note. We compared their mathematical content separately. The two remarks in the source notes are outside the statement count.

## Scope of the consolidation

| Note | Paper | Technical entries | Destinations | Use |
| --- | --- | ---: | --- | --- |
| 01 | I | 3 | A, 3.1, 3.2, 3.3 | Fixed cut and jet identity |
| 02 | I | 3 | 9.4, 9.3, 9.5 | Nested records under local price rules, with the triangle and a verified single cut |
| 03 | I | 6 | B, 4.1, 5.1, 5.2, 5.3, 6.1, 7.1 | Integral labels, precision, first loss and normalized jets |
| 04 | V | 4 | 10.4, 10.3, 10.1, 10.5 | Signed twists and cube pairs. The descent lemma is shared with 05 |
| 05 | V | 2 | C, 10.1, 10.2 | Odd valuations for sixth powers |
| 06 | II | 9 | A, 4.1, 4.2, 4.3, 4.4, 5.1, 5.2, 5.3, 5.4, 5.6 | Averaged reflection on a common metric and order profile |
| 07 | III | 7 | C, 4.1, 4.2, 4.3, 6.1, 6.2, 6.3, 6.4 | Both orientations, finite below 2^88 and conditional globally |
| 08 | III | 8 | A, 5.1, 5.2, 5.3, 5.4, 5.5, 5.6, 5.7, 5.8 | Variable gap, common divisors and refined orders |
| 09 | IV | 3 | B, C, 3.1, 4.1, 5.1 | Prime support, finite tests and conditional step bound |
| 10 | II | 5 | B, 7.1, 7.2, 7.3, 8.1, 8.2 | Both neighbours of a fourth-full integer |
| 11 | II | 8 | B, 9.1, 9.2, 10.1, 10.2, 11.1, 11.2, 11.3, 11.4 | Both signs at (2,4,7) under distinct inputs |
| 12 | II | 15 | B, 12.1, 12.2, 13.1, 13.2, 13.3, 13.4, 13.5, 13.6, 14.1, 14.2, 14.3, 14.4, 14.5, 14.6, 14.7 | Both orderings at (2,5,6) and the residual classes |
| 13 | V | 5 | D, 6.2, 6.3, 9.1, 9.2, 9.3 | Dihedral estimates and small orders. Larger pair searches remain assumptions |
| 14 | V | 1 | A, 4.1 | Fifth powers, higher equal powers and limits at four |
| 15 | VI | 10 | A, 3.2, 3.3, 3.4, 3.5, 3.6, 4.1, 4.2, 4.3, 5.1, 5.2 | Split markings, four covers and the cost of opposite orientations |
| 16 | III | 1 | D, 7.1 | Length three only, with the location of a simple prime |
| 17 | III | 1 | D, 7.2 | General bases and both signs at base two |
| 18 | III | 1 | E, 8.1 | Prescribed orders at even bases and infinitude at all fixed bases |
| 19 | V | 7 | F, 11.1, 11.2, 11.3, 11.4, 11.7, 11.8, 12.1 | Local tests and the cyclic alternative |
| 20 | III | 6 | 10.1 | Conditional height and quota, ratio diagram and conditional restriction on prime support |

In I, §8 explains the use in V. At first order and scale one the two computations agree numerically. At higher order only the vanishing criterion is identified. The tensor calculation in §9 requires local price rules, verified in the ordinary cut example. V §10 uses 04 to interpret signed twists, including the unresolved mixed direction. The rank-zero test has hypotheses of its own.

For 20 the destination denotes a use of the estimates. III §10 identifies the two comparison hypotheses, imports the height and ratio results, and uses them with the unit-gap classification. The double-vanishing and real-estimate lemmas and the complete cover calculations remain in [M §24](https://github.com/sapinedamo/weak-campana-sums/blob/6d09ecc6be2cd8f7e31a5519e29ad70a4b81c2dc/paper/Weak_Campana_Sums_R18_1.tex#L6750). The numerical lower threshold 11.77713 lies below 28.104788. No contradiction follows for general (3,3,4).

## The original implication table

The first fifteen entries have identified arguments. Each inherits the assumptions in the cited article. In particular, a finite calculation does not justify the unrestricted conclusion.

| Question | Destination | Reach |
| --- | --- | --- |
| Averaged reflection S | II A | Common metric and common order profile |
| Erdős 366 | III B–C | Powerful predecessor excluded under the global hypotheses |
| Cube-full neighbours | III C | Two oriented cube-full/powerful pairs, neither with both entries cube-full |
| Fourth-full neighbours | II B, III C | Both signs for the stated nonunit inputs |
| Erdős 364 | III D, IV C | Step one, also recovered from the length-three product |
| Erdős 137 | III D | Three factors only |
| Erdős 936 | III 7.2 | Both signs at base two. Factorials are outside the proof |
| Fermat numbers and non-Wieferich primes | III E | Prescribed orders at even bases, qualitative infinitude at every fixed base at least two |
| Powerful progressions | IV A–C | Conditional least positive step between 13 and 24 |
| Higher signatures | II B | The two higher exclusions at (2,4,7) and (2,5,6) |
| Exact powers with equal exponent | V A | Both signs under its precise input and sign conventions |
| Exact powers with mixed exponents | II E, V B | The only surviving orientation in the indicated range is a positive odd-base fourth power minus an odd-base sixth power |
| Generalized Fermat in this range | II E, V B | Separate square and cube-full exclusions eliminate perfect-power outputs |
| Spacing with common factors | II C | Exponents 1/17 and 1/14 with separate local and finite inputs |
| Restrictions on witnesses | II D | Exact minima, incompatibility and the extra fifth-power restriction |
| Full fourth-full row from order six | Open | Depends on (2,4,6) |
| Progression products with cube-full step or centre | Open | Depends on (2,4,6) |
| Full region with both orders at least five | Open | Depends on (2,5,5) |
| Complete existence classification | Open | Depends on both boundary cases |
| Sharp sum of minimum orders | Open | Depends on both boundary cases |
| Rigidity at (2,4,5) | Open | Depends on both cases. Conditional finiteness in VI is weaker |

## Prior work relevant to III

- [justin](https://hexagonmath.org/2612.02830v1) explicitly credits the concurrent classification of [Timothy DeLise](https://hexagonmath.org/2612.03010v1) and the searches of Jain and Cameron. Both classifications have stated premises. The present improvement concerns the unit intercept in the relative estimate. Its exponent of the variable gap is larger.
- [OpenAI](https://github.com/openai/math/tree/d8a83e95f2784780115951f4e26343f0de305676/preprints/The-Erdos-Mollin-Walsh-conjecture-and-gaps-in-powerful-progressions-December-14-2026) reports the step-one and step-two exclusions. [Pham](https://hexagonmath.org/2612.04745v1) and DeLise address length three. [Plymesser](https://hexagonmath.org/2612.02795v1) and [Pineda Montoya](https://hexagonmath.org/2612.03045v1) give conditional longer-product results.
- [Pham](https://hexagonmath.org/2612.03202v1) treats all four families of 936 conditionally. The base-two lists already occur in the author's [earlier preprint](https://hexagonmath.org/2612.03045v2).
- For non-Wieferich primes, compare [Silverman](https://doi.org/10.1016/0022-314X(88)90019-4) under abc, [Bachmann](https://arxiv.org/abs/2612.09531) for base two, and [Ercan](https://hexagonmath.org/2612.05401v1) for quantitative fixed-base results using spectral estimates.

These references establish prior treatment. They do not establish an absolute publication order, certify the inputs, or constitute independent verification of the preprints.
