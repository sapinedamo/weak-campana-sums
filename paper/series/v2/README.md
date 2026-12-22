# Six papers on adelic defects and weak Campana sums

**Santiago Pineda Montoya · 22 December 2026**

The series draws on all 20 exploratory notes in six independent English manuscripts. Each article opens with the relevant background, principal statements and a diagram of proof dependencies. References marked M point to the [fixed cumulative source](https://github.com/sapinedamo/weak-campana-sums/blob/6d09ecc6be2cd8f7e31a5519e29ad70a4b81c2dc/paper/Weak_Campana_Sums_R18_1.tex). The original numbering in that source has been preserved in the citations. Numbering inside each article starts afresh.

| Paper | Notes | Files | Main distinction |
| --- | --- | --- | --- |
| I. Adelic defects and integral gradings of matrix blocks at a prescribed mean | 01–03 | [PDF](I_Adelic.pdf) · [TeX](I_Adelic.tex) | Adelic loss, integral gradings and an application to V. Nested tensor records require local price rules. |
| II. Averaged reflection and weak Campana sums with a powerful entry | 06, 10, 11, 12 | [PDF](II_Reflection.pdf) · [TeX](II_Reflection.tex) | Common profiles, different comparison inputs for different signatures, finite searches and the four implications below. |
| III. Spectral gaps and powerful neighbours | 07, 08, 16–18, 20 (selected) | [PDF](III_Gaps.pdf) · [TeX](III_Gaps.tex) | The classification below 2^88, two conditional extensions and a restriction on a signed sum of two cube-full terms. Earlier classifications by DeLise and justin are credited. |
| IV. Small common differences in three-term progressions of powerful integers | 09 | [PDF](IV_Progressions.pdf) · [TeX](IV_Progressions.tex) | The finite exclusions are separated from the conditional lower bound of 13 on the common difference. |
| V. Simple prime divisors of equal powers and short orders in powerful sums | 04, 05, 13, 14, 19 | [PDF](V_Powers.pdf) · [TeX](V_Powers.tex) | Signed twists and four separate sets of inputs for the fifth-power, dihedral, mixed and cyclic cases. |
| VI. Dessins and conditional finiteness for split three-point Campana conditions | 15 | [PDF](VI_Dessins.pdf) · [TeX](VI_Dessins.tex) | The comparison is explicit. The field extension retains the archimedean loss. |

The [coverage review](Audit/Coverage.md) maps all twenty notes and all twenty-one implications. The [statement concordance](Audit/Notes.tsv) distinguishes incorporated arguments from the two background lemmas in note 20 that remain in the cumulative source. Each paper identifies the programs it uses or explains why none is necessary. The cumulative R18.1 manuscript and its records are unchanged.

## Four implications and their hypotheses

All four are conditional on the specific inputs of Paper II. Neither boundary exclusion is assumed in their proofs.

| Implication | Where to read it | What follows |
| --- | --- | --- |
| Spacing with common factors | II, Theorem C and Section 15 | For distinct positive inputs of maximum $M$, the gap exceeds $M^{1/17}$ at orders at least $(4,6)$ and $M^{1/14}$ at $(5,5)$. The separate local weights and the finite checks are required. |
| Restrictions on possible witnesses | II, Corollary D and Section 16 | The exclusions at $(2,4,7)$ and $(2,5,6)$ force exact input minima. One unordered triple cannot witness both open cases. The additional fifth-power exclusion rules out two perfect powers at $(2,5,5)$. |
| Mixed exponents | II, Corollary E and Section 17. V, Corollary B | For coprime positive bases, $4\le r\le s$ and $r+s\ge10$, the only possible positive powerful value is $a^4-b^6$ with odd bases. The parity and orientation inputs are explicit. |
| Generalized Fermat in that range | II, Corollary E and Section 17. V, Corollary B | The separate square and cube-full exclusions eliminate all perfect powers of exponent at least two in the remaining orientation. A powerful nonsquare of minimum order two is still possible. |

The two signatures $(2,4,6)$ and $(2,5,5)$ remain open. The first prevents an unconditional conclusion for the whole fourth-full row and for the indicated products in arithmetic progression. The second leaves the fifth-full region unresolved. The full classification, the sharp sum of minimum orders and rigidity at $(2,4,5)$ depend on both. This last question is distinct from the conditional finiteness theorem in VI.

## Reading and reproduction

- [Figure concordance](Figures.md) traces the graphs and explains the scope of the originals.
- [Review records](Audit/README.md) include a [statement index](Audit/Results.tsv), a [detailed review of II](Audit/II_review.tsv) and [PDF checks](Audit/Build.tsv).
- [Reproduction](Reproduction/README.md) describes the computations, recorded ranges and limitations.

Each TeX file compiles on its own with pdfLaTeX and a standard full TeX Live installation. Figures use inline TikZ and references use the built-in bibliography. Run the following in this directory to rebuild all six files.

~~~sh
for source in I_Adelic.tex II_Reflection.tex III_Gaps.tex IV_Progressions.tex V_Powers.tex VI_Dessins.tex
do
  for pass in 1 2 3
  do
    pdflatex -interaction=nonstopmode -halt-on-error "$source" || exit 1
  done
done
~~~

These are AI-assisted research drafts. An independent mathematical review is pending. The finite checks do not establish the global spectral estimates or formalize their applications.

## Edition and verification

This revision lives under `paper/series/v2/`. Run `sha256sum -c SHA256SUMS` from this directory or from the root of the extracted package. The package also contains the original figures and the unit-gap computation archive. The unchanged scripts shared with the first edition are identified in the articles by their original paths and fixed Git revisions.
