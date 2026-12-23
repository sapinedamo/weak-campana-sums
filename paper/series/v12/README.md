# Weak Campana sums and powerful neighbours

Version 12 · Santiago Pineda Montoya · December 2026

Each row links to a complete research manuscript. The [proof guide](DEPENDENCIES.md) identifies the external inputs and the role of the finite computations. The two unresolved signatures remain open in this series. No height target or search limit has been changed in this edition.

| Manuscript | PDF | LaTeX | What to check first |
| --- | --- | --- | --- |
| Adelic defects and integral gradings of matrix blocks at a prescribed mean | [PDF](I_Adelic.pdf) | [TeX](I_Adelic.tex) | The elementary width tests in Section 9 have a different scope from the adelic existence theorem. |
| Averaged reflection and weak Campana sums with a powerful entry | [PDF](II_Reflection.pdf) | [TeX](II_Reflection.tex) | At seven, Theorems 9.1 and 11.3 use different inputs. Only the sum uses averaged reflection. |
| Spectral gaps and powerful neighbours | [PDF](III_Gaps.pdf) | [TeX](III_Gaps.tex) | Corollary C separates the finite classification from the global assertion. Theorem H uses the counted Witt theorem. |
| The least common difference of three powerful integers via a relative height comparison | [PDF](IV_Progressions.pdf) | [TeX](IV_Progressions.tex) | Theorem D gives finite and global statements separately. |
| Simple prime divisors of equal powers and short orders in powerful sums | [PDF](V_Powers.pdf) | [TeX](V_Powers.tex) | The proof of Theorem A is independent of the mixed-power exclusions. |
| Dessins and finiteness for split three-point Campana conditions | [PDF](VI_Dessins.pdf) | [TeX](VI_Dessins.tex) | Corollary 5.4 includes the cost of separating the moving markings. |

## Reading the records

- [Main.tsv](Main.tsv) lists the statements in the introductions. [Audit.tsv](Audit.tsv) also indexes the numbered results, their pages and proof locations. [Review.tsv](Review.tsv) records the scope of the review. A locator is a reading aid.
- [References.tsv](References.tsv) records internal links, including some navigation. [Dependencies.tsv](Dependencies.tsv) identifies additional dependencies, alternative proofs and contextual links. The checker includes the alternatives when testing for cycles and omits contextual links.
- [Assumptions.tsv](Assumptions.tsv) lists environments explicitly typeset as hypotheses. Many other assumptions are in theorem statements and surrounding text. Read the [proof guide](DEPENDENCIES.md) before using this table.
- [Build.tsv](Build.tsv) records page, figure and link counts. [SHA256SUMS](SHA256SUMS) covers the edition, apart from the manifest itself.

## Verification

Use a repository checkout or the complete companion archive. Keep the directory structure and original line endings. From its root, with Python 3.11 or later, NumPy, SymPy, GNU C++17, GMP and OpenMP available, run

    python3 -B paper/series/v12/Reproduction/check.py

The default run checks statement records, digests, arithmetic, transcript consistency and selected recomputations. It reads the stored results of the large CPU and GPU computations. Add `--full-host` to reconstruct the CPU domains at seven and rerun the independent nonprimitive calculation. With a separate checkout of [the cited Witt revision](Reproduction/witt/README.md), add `--witt /path/to/Witt_ABC_Lean` to check the precise statements used.

The [device and host instructions](Reproduction/seven/README.md), [queue tests](Reproduction/queues/README.md), [neighbour calculations](Reproduction/gaps/README.md) and [progression calculations](Reproduction/progressions/README.md) specify which programs to run for a full replay. Device jobs require a suitable CUDA installation and the prime provider described there. None starts automatically. Logs for the prior editions are retained as comparison data where needed.

These checks do not formally verify any manuscript, establish a priority claim, or supply the external height estimates.
