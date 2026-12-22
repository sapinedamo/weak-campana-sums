# Six papers on adelic defects and weak Campana sums

Santiago Pineda Montoya · 22 December 2026

| Paper | Notes | Files | Main distinction |
| --- | --- | --- | --- |
| I. Adelic defects and integral gradings of matrix blocks at a prescribed mean | 01–03 | [PDF](../v3/I_Adelic.pdf) · [TeX](../v3/I_Adelic.tex) | Adelic loss, integral gradings and an application to V. Nested tensor records require local price rules. |
| II. Averaged reflection and weak Campana sums with a powerful entry | 06, 10, 11, 12 | [PDF](II_Reflection.pdf) · [TeX](II_Reflection.tex) | Revised two-column Witt bounds and five conditional height cuts. Both minimal signatures remain open. |
| III. Spectral gaps and powerful neighbours | 07, 08, 16–18, 20 (selected) | [PDF](../v3/III_Gaps.pdf) · [TeX](../v3/III_Gaps.tex) | The classification below 2^88, two conditional extensions and a restriction on a signed sum of two cube-full terms. Earlier classifications by DeLise and justin are credited. |
| IV. Small common differences in three-term progressions of powerful integers | 09 | [PDF](../v3/IV_Progressions.pdf) · [TeX](../v3/IV_Progressions.tex) | The finite exclusions are separated from the conditional lower bound of 13 on the common difference. |
| V. Simple prime divisors of equal powers and short orders in powerful sums | 04, 05, 13, 14, 19 | [PDF](../v3/V_Powers.pdf) · [TeX](../v3/V_Powers.tex) | Signed twists and four separate sets of inputs for the fifth-power, dihedral, mixed and cyclic cases. |
| VI. Dessins and conditional finiteness for split three-point Campana conditions | 15 | [PDF](../v3/VI_Dessins.pdf) · [TeX](../v3/VI_Dessins.tex) | The comparison is explicit. The field extension retains the archimedean loss. |

## Fifth edition of Paper II

**22 December 2026 · Paper II, fifth edition.** Both minimal signatures remain open. Under the reductions of the paper, the previous exclusion with C greater than A at (2,4,6) leaves four orientations. The new version shortens all four intervals and sharpens the coprime-output case at (2,5,5).

| Primitive case | Earlier upper bound on log₂ A | Fifth edition | What remains |
| --- | --- | --- | --- |
| (2,4,6), odd sum | 127.48 | **126.75**, log₂ C < 117.134 | At most 590,086 smaller inputs under the signed comparisons, including S. |
| (2,4,6), odd difference | 144.300 | **144.290**, log₂ C < 137.852 | At most 6,020,313 smaller inputs under the stated comparisons. |
| (2,4,6), difference with v₂(A) = 5 | 114 | **110.94**, log₂ C < 108.493 | Lower heights. The height estimates use no mixed reflection. |
| (2,4,6), difference with v₂(C) = 7 | 121 | **118.34**, log₂ C < 111.734 | The cut at 118.59 holds without the revised 121 reading. |
| (2,5,5), both signs | 149 | **148.75** | At heights from 144.06 the remaining output is a square with squarefree root coprime to 30, v₂(AC) = 5 and v₃(A) = 0 or 5. |

Each row uses its stated spectral, local and finite inputs. For the differences the new estimates do not require the mixed rule S. The odd sum and the signed results at five retain S. In the first two rows the counts of C are upper bounds on distinct smaller inputs for each sign. They do not count solutions. At five the restriction on v₃(A) uses the V4 dyadic refinement but is independent of the narrower one-profile list in Proposition 23.1.

The two-column Witt calculation gives T₃(51.974404) and T₃(51.963420) under the counted comparison, independently of the spectral estimates. Its new specialization has a numerical certificate and a written proof. The earlier Lean check does not certify this specialization. Section 18 compares the external Witt estimates.


[Results by statement and page](Changes.tsv) · [Reproduction](Reproduction/README.md) · [Build](Build.tsv) · [Checksums](SHA256SUMS) · [Earlier manuscript](../v4/README.md)

Papers I and III–VI retain their third-edition text and figures. All nine figures in Paper II are embedded in its LaTeX source. Compile the manuscript three times with pdfLaTeX.
