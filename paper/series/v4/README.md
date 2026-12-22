# Six papers on adelic defects and weak Campana sums

Santiago Pineda Montoya · 22 December 2026

| Paper | Notes | Files | Main distinction |
| --- | --- | --- | --- |
| I. Adelic defects and integral gradings of matrix blocks at a prescribed mean | 01–03 | [PDF](../v3/I_Adelic.pdf) · [TeX](../v3/I_Adelic.tex) | Adelic loss, integral gradings and an application to V. Nested tensor records require local price rules. |
| II. Averaged reflection and weak Campana sums with a powerful entry | 06, 10, 11, 12 | [PDF](II_Reflection.pdf) · [TeX](II_Reflection.tex) | The larger six-full difference, two Witt digits and new conditional exclusions at five. Both minimal signatures remain open. |
| III. Spectral gaps and powerful neighbours | 07, 08, 16–18, 20 (selected) | [PDF](../v3/III_Gaps.pdf) · [TeX](../v3/III_Gaps.tex) | The classification below 2^88, two conditional extensions and a restriction on a signed sum of two cube-full terms. Earlier classifications by DeLise and justin are credited. |
| IV. Small common differences in three-term progressions of powerful integers | 09 | [PDF](../v3/IV_Progressions.pdf) · [TeX](../v3/IV_Progressions.tex) | The finite exclusions are separated from the conditional lower bound of 13 on the common difference. |
| V. Simple prime divisors of equal powers and short orders in powerful sums | 04, 05, 13, 14, 19 | [PDF](../v3/V_Powers.pdf) · [TeX](../v3/V_Powers.tex) | Signed twists and four separate sets of inputs for the fifth-power, dihedral, mixed and cyclic cases. |
| VI. Dessins and conditional finiteness for split three-point Campana conditions | 15 | [PDF](../v3/VI_Dessins.pdf) · [TeX](../v3/VI_Dessins.tex) | The comparison is explicit. The field extension retains the archimedean loss. |

## Fourth edition of Paper II

The other five manuscripts remain at V3. Both minimal signatures are open. The finite checks below are over explicit projected domains. The exclusions of arbitrary integer inputs remain conditional on the reductions in the paper, including the cited spectral comparisons of OpenAI. Proposition F uses the counted two-column comparison of Project 11 of Alpöge, Anonymous and Claude. The new searches do not use its tower bound.

| Case | New conclusion | What is required |
| --- | --- | --- |
| $(2,4,6)$, $C>A$, difference | All 66,836 projected values of $C$ tested. Of 1,752 powerful differences after filtering, none was primitive. | Rational and all-real comparisons, local bounds and earlier finite reductions. No $S$. |
| $(2,4,6)$, either sign | A witness must have $A>C$. One sum row and three difference rows survive. | The difference result plus the earlier signed sum exclusion with $S$. |
| $(2,4,6)$, $C>A$ | The products of simple primes exceed $C^{1/270}$ for the difference and $C^{1/290}$ for the sum. | The respective exclusions and simple-prime local estimates. With $AC$ even the exponents increase to $1/181$ and $1/194$. |
| $(2,5,5)$, $A>C$ | $h=\log_2 A<149$. For $h\ge144.06$, $J$ is the square of a squarefree integer prime to 30. | Signed inputs of M, local bounds, earlier lists and signed tests of both signs. Independent of the new dyadic refinement. |
| $(2,5,5)$, $144.06\le h<149$ | The even-$C$ list falls from 2,750 to 2,126 pairs. One has $v_3(A)\le8$. If $3^6\mid A$, then $C=v^5$ with $v$ squarefree and prime to five. | Additional local Witt calculation and two searches on the reduced lists. |

## Evidence and provenance

- [Change ledger](Changes.tsv), [build record](Build.tsv), [programs and instructions](Reproduction/README.md) and [SHA-256 checksums](SHA256SUMS).
- The 27 groups of the larger six-full difference contained 2,086,428,433,509 rectangular positions. Independent CPU enumeration agreed with all input digests and modular counts. One of the highest groups was also checked independently on the CPU through exact roots and the final gcd.
- At five, the three primary tests covered 45,201,649,010,819 signed positions in the missing five-divisible branch, 55,472,521,224,867 in its three-divisible complement, and 81,892,936,964,758 in the upper interval with output prime to 15. The additional 30,540,615,259,421 positions for high ternary orders overlap that interval. The tables report the enlarged signed domains separately.
- The signed sum part of Theorem G and the upper interval of Theorem H retain mixed reflection. The difference part of G does not. The two-digit congruence is local. Its application to the reduced lists requires the specified local readings.
- The [previous edition](../v3/) and the [cumulative manuscript](../../Weak_Campana_Sums_R18_1.pdf) are preserved. Earlier computations and the signed two-column comparison remain documented there. Each English LaTeX source embeds its own figures. Run pdfLaTeX three times.
