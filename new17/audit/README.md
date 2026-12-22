# Reading the R17 proof index

The [manuscript](../../paper/Weak_Campana_Sums_R17.pdf) is cumulative. Earlier sections retain the estimates available at each stage. Begin with pages 2–3 for the current table and tower.

| Question | Result to consult | Main dependency |
| --- | --- | --- |
| What is assumed at infinity? | Theorem 148.3 | Filtered volume and local inputs, one common real metric |
| Where was the sum at (2,4,7) excluded? | Theorem 156.1 | Averaged S and R16 finite work |
| What remains at six for a sum? | Theorems 160.1–160.2 | Averaged S and even-input searches |
| How are square six-full inputs handled? | Theorem 161.1 and Proposition 161.3 | Coprimality, fourth powers and the upper square calculation |
| Does the difference at seven require the latest analytic projection? | Proposition 162.2 and Lemma 163.1 | The larger cover in Lemma 163.1 uses the earlier endpoint list |
| Where is the full statement at seven? | Theorem 163.3 and Corollary 163.4 | The difference uses the finite search. The sum adds averaged S. |
| How do these results affect six? | Theorem 164.1 and Corollary 164.2 and Proposition 164.3 | The new upper endpoint, the exact order-six restriction, the counts by placement and the ratio cut |
| What has been removed at five? | Theorem 165.1 and Corollary 165.2 | Averaged S, joint exceptional factors and signed square tests |
| How far does the conclusion propagate? | Corollary 166.1 | Monotonicity in the two fullness thresholds |

The [result list](results.tsv) identifies section, page, label and proof location. The [matrix](matrix.tsv) adds context and links to other statements. The index is generated from the flat source and its saved LaTeX auxiliary file by the [earlier parser](../../new15/audit/ledger.py). The baseline is the R15 list. The context entries for both intervening revisions are in [overrides.json](overrides.json). They do not remove the hypotheses in the text.

The [coverage report](coverage.md) concerns document structure. For instance, a correctly linked proof may still use an unverified theorem. The index provides no independent validation of the external comparison results or their application. The repository verification script reconstructs all three files in a temporary directory.
