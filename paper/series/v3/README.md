# Six papers on adelic defects and weak Campana sums

Santiago Pineda Montoya · 22 December 2026

| Paper | Notes | Files | Main distinction |
| --- | --- | --- | --- |
| I. Adelic defects and integral gradings of matrix blocks at a prescribed mean | 01–03 | [PDF](I_Adelic.pdf) · [TeX](I_Adelic.tex) | Adelic loss, integral gradings and an application to V. Nested tensor records require local price rules. |
| II. Averaged reflection and weak Campana sums with a powerful entry | 06, 10, 11, 12 | [PDF](II_Reflection.pdf) · [TeX](II_Reflection.tex) | Signed two-column Witt bounds, sharper spacing and three new finite exclusions. Both minimal signatures remain open. |
| III. Spectral gaps and powerful neighbours | 07, 08, 16–18, 20 (selected) | [PDF](III_Gaps.pdf) · [TeX](III_Gaps.tex) | The classification below 2^88, two conditional extensions and a restriction on a signed sum of two cube-full terms. Earlier classifications by DeLise and justin are credited. |
| IV. Small common differences in three-term progressions of powerful integers | 09 | [PDF](IV_Progressions.pdf) · [TeX](IV_Progressions.tex) | The finite exclusions are separated from the conditional lower bound of 13 on the common difference. |
| V. Simple prime divisors of equal powers and short orders in powerful sums | 04, 05, 13, 14, 19 | [PDF](V_Powers.pdf) · [TeX](V_Powers.tex) | Signed twists and four separate sets of inputs for the fifth-power, dihedral, mixed and cyclic cases. |
| VI. Dessins and conditional finiteness for split three-point Campana conditions | 15 | [PDF](VI_Dessins.pdf) · [TeX](VI_Dessins.tex) | The comparison is explicit. The field extension retains the archimedean loss. |

## Changes in Paper II

| Case | Result in the revised Paper II | Scope |
| --- | --- | --- |
| Two-column Witt comparison | $M<T_3(51.974624)$ at $(2,4,5)$ and $(2,4,6)$, $M<T_3(51.963655)$ at $(2,5,5)$ | $M$ is the largest of all three entries and $T_3(x)=2^{2^{2^x}}$. The signed argument uses the counted comparison, independently of spectral estimates. The new specialization is a paper proof. |
| $(2,4,6)$, $C-A>0$ | $97\le\log_2 C<106$, with at most 66,836 projected values of $C$ | M 172.1 including $S$, and the new GPU test |
| $(2,4,6)$, $A-C>0$, odd inputs | $\log_2 A<144.300$, $\log_2 C<137.860$ | M 112.4 and 167.1, plus the finite test. No $S$ required. |
| $(2,5,5)$, $A>C$, $3\mid A$, $5\mid J$ | $\log_2 A<144.06$ for either sign | M §171 with $S$ and the signed test. The general upper bound remains 149.212. |

The sharper conditional spacing exponents in Theorem C are $3/50$ and $3/40$. The [previous edition and its audit](../v2/) are preserved.

The baseline for Proposition F is the [two-column calculation](https://github.com/sapinedamo/Witt_ABC_Lean/blob/61a7dd962dd6e6a458c9af57d970f7987d65c02f/Reports/Counted.md) based on Project 11 of Alpöge, Anonymous and Claude. The proof in §18 uses a signed placement, reduction of Frobenius powers and division before substituting the Witt coordinates. The new argument was checked on paper. Its recorded parameter calculations do not establish a new Lean theorem.

In §19 the global hypotheses are explicitly separated from the finite tests. For the reverse difference, 739,300,584,904 pairs satisfy A<C in the raw projected search. All 457,659 powerful differences failed coprimality. The separate CPU search covers the first five bands. The quintic sieve covered 9,836,576,572,080 signed positions in the specified branch. The upper-end quartic test covered 49,317,261,726 pairs.

## Reproduction and review

- [Change ledger](Changes.tsv) gives result numbers, pages, dependencies and finite evidence. The [original audit](../v2/Audit/) describes the previous versions. Figure 4 is new and Figure 8 updates the height intervals.
- [Witt](Reproduction/II/witt/) uses Python 3 with assertions enabled. Run `python3 signed_witt.py` and compare the result with signed_witt.log.
- [Spacing](Reproduction/II/spacing/) includes serial and OpenMP C++17 runs and an independent Python count. The source generator takes the checkout root as its argument.
- [Reverse difference](Reproduction/II/reverse/README.md), [two five-full terms](Reproduction/II/quintic/README.md) and [upper-end difference](Reproduction/II/quartic/README.md) contain the separate finite tests.
- The earlier [reproduction records](../v2/Reproduction/) remain applicable to unchanged arguments. Missing historical tests remain assumptions, as listed in the article. Some programs use inputs elsewhere in the repository.
- Build the manuscripts with three passes of pdfLaTeX. All graphics are embedded in the sources. The [checksums](SHA256SUMS) cover the files in this edition.
