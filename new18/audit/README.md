# Guide to the R18 proofs

The [paper](../../paper/Weak_Campana_Sums_R18.pdf) is cumulative. Page 2 has the two interval columns. Page 3 has the signature tower. Sections 167–172 give the R18 changes. The [map](../../paper/Campana_Map_R18.pdf) collects the current conclusions.

| Question | Statement | Inputs or interpretation |
| --- | --- | --- |
| What is assumed about reflection? | Theorem 148.3 and Corollary 148.4 | The cited OpenAI inputs and local rules, one common real metric, one order profile. The project takes S as a working input. |
| What is settled at seven? | Theorem 163.3 and Corollary 163.4 | The difference does not require S. The sum uses S. |
| How do the three A−C upper bounds change? | [Theorem 167.1](../direct/section.tex) | Exact archimedean factors, revised odd comparison and 168 even-input GPU rectangles. |
| Which sums at six remain? | [Theorem 168.1](../odd/section.tex) | S and the earlier even exclusions. The odd upper search uses 104 bands. |
| How are the four A > C counts obtained? | [Proposition 168.2 and Corollary 168.3](../odd/section.tex) | Four comparisons, the order-six test and two projections in opposite orders. |
| How is the C−A lower band excluded? | [Propositions 169.1–169.2](../reverse/section.tex) | Signed projection, independent audit of omissions and two searches. |
| Does c < 106 for C−A use S? | [Proposition 169.3](../reverse/section.tex) and [Theorem 170.1](../gpu/section.tex) | No. Square and nonsquare A are checked separately. |
| Why is the height smaller at five? | [Theorem 171.1 and Lemma 171.2](../five/section.tex) | A second Witt digit with a zero-weight row, separate weights and S. |
| Which high pairs survived? | [Proposition 171.3 and Corollaries 171.4–171.6](../five/section.tex) | Nine local profiles, signed tests and the [remaining factors](../five/remaining.csv.gz). |
| Where are the remaining cases? | Corollary 172.1 and Section 172 | Five placements at six, all sums and the long differences at five. |

The [result index](results.tsv) records labels and proof locations. The [matrix](matrix.tsv) adds the stated context and the references found by the [source parser](../../new15/audit/ledger.py). The [coverage report](coverage.md) is a structural check. It cannot verify the local comparisons, analytic inferences or exhaustiveness of the search. The [context entries](overrides.json) supplement the R15 baseline. All claims remain subject to the hypotheses in the text.
