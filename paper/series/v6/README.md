# Adelic defects and weak Campana sums

Santiago Pineda Montoya · Six articles in English · 22 December 2026

| Article | Earlier notes | Full text | Main result and scope |
| --- | --- | --- | --- |
| I. Adelic defects and integral gradings of matrix blocks at a prescribed mean | 01–03 | [PDF, 22 pp.](I_Adelic.pdf) · [TeX](I_Adelic.tex) | Two-sided fixed-scale residual estimate. The block calculation is algebraic. The transfer to specific local tensor records uses their stated price rules. |
| II. Averaged reflection and weak Campana sums with a powerful entry | 06, 10–12 | [PDF, 95 pp.](II_Reflection.pdf) · [TeX](II_Reflection.tex) | Signed height restrictions, an independent counted Witt estimate and corrected searches. Two signatures remain open. |
| III. Spectral gaps and powerful neighbours | 07, 08, 16–18, 20 (selected) | [PDF, 39 pp.](III_Gaps.pdf) · [TeX](III_Gaps.tex) | The odd part of x⁴ + 1 has a simple prime for 2 ≤ x < 2²¹ by two finite computations. The all-base order conclusion assumes H₄₈(1). |
| IV. The least common difference of three powerful integers under a relative height comparison | 09 | [PDF, 18 pp.](IV_Progressions.pdf) · [TeX](IV_Progressions.tex) | The only example with centre below 2⁶⁴ and step at most 24 is (1,25,49). The extension uses the stated relative comparison and local rules. |
| V. Simple prime divisors of equal powers and short orders in powerful sums | 04, 05, 13, 14, 19 | [PDF, 35 pp.](V_Powers.pdf) · [TeX](V_Powers.tex) | The signed fifth-power search was repeated on the GPU. The general statements have distinct inputs for the fifth-power, dihedral, mixed and cyclic settings. |
| VI. Dessins and conditional finiteness for split three-point Campana conditions | 15 | [PDF, 14 pp.](VI_Dessins.pdf) · [TeX](VI_Dessins.tex) | Conditional finiteness now permits moving exceptional sets with sublinear total logarithmic weight under the stated archimedean margin. |

All 223 pages are included. Each source contains its figures. Compile with pdfLaTeX three times in a TeX Live installation with AMS classes and TikZ. The cumulative manuscript and earlier versions are retained in the repository.

[Computational record](Reproduction/) · [Statement index](Audit.tsv) · [Build table](Build.tsv) · [SHA-256 manifest](SHA256SUMS)

The index compares the text of each result or hypothesis with V5 for Paper II and V3 for the other articles. It records source locations and selected dependencies. An unchanged statement may have a revised proof. The index does not certify proofs or external inputs.

**22 December 2026 · Sixth edition of the six papers.** The two minimal signatures in Paper II remain open. The new searches improve the two even differences at (2,4,6) and reduce the exceptional factors at (2,5,5). Paper IV covers every positive step through 24 for centres below 2⁶⁴. Its all-height assertion requires the relative comparison and local rules stated there.

[Six complete papers and LaTeX sources](./) · [Paper II](./II_Reflection.pdf) · [Paper IV](./IV_Progressions.pdf) · [Programs and transcripts](./Reproduction/)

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

For (2,5,5) at h ≥ 144.06, the output is a square with squarefree root prime to 30, v₂(AC) = 5 and v₃(A) is zero or five. In A = Xu⁵ and C = Yv⁵, retain in X and Y every full prime power of order above five and any order five at the prime five. Four further searches test 214,703,514,272,456 signed positions for 585 disjoint choices of even side, X and Y. Of the previous 2,365 choices at most 1,780 remain. When X and Y both exceed one, at most 677 choices remain, with X a prime sixth power of base at most 479 and Y a power of 3, 5 or 7. The additional ternary conditions are separate. The [residual list](./Reproduction/search/residual.csv) records necessary conditions only.

The counted Witt comparison gives separate bounds T₃(51.973987) and T₃(51.962751), with T₃(51.954778) for the indicated large-output subcase at five. These bounds use the counted input and the two-column argument. They do not require the spectral comparisons. The arithmetic script checks the parameters. There is no new Lean verification.

### Paper IV

For a progression of positive powerful integers x − d, x, x + d with x < 2⁶⁴ and 1 ≤ d ≤ 24, the only example in the finite computation is (1,25,49). The same classification at all heights is conditional on the specified profile, including the local first-coefficient rules. Neither this computational result nor the conditional classification settles either signature of Paper II.
