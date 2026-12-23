# Weak Campana sums and powerful neighbours — six manuscripts

Santiago Pineda Montoya · 23 December 2026 · Edition 14 (reproducibility documentation)

This edition retains the mathematical content of the previous six-manuscript set (I, III–VI from edition 12; II from edition 13). In II–VI it expands the Code and reproducibility sections, adds a bibliographic repository reference, specifies the roles of the scripts and records, and identifies the computational revision. Manuscript I is unchanged: its arguments are analytic and no external computation is a proof input. No new searches, height improvements, signature closures, proof verification, or changes to mathematical hypotheses are claimed for this editorial revision.

All computational paths in the revised manuscripts are relative to the root of [the public repository at the pinned computational revision](https://github.com/sapinedamo/weak-campana-sums/tree/fa1e76192e718d47ae4d81727c3103efd4c4241d) unless stated otherwise. Earlier script directories and archival logs are retained in place. The default branch is `main`.

| Manuscript | PDF | LaTeX | Computational material |
| --- | --- | --- | --- |
| I. Adelic defects and integral gradings | [PDF](I_Adelic.pdf) | [TeX](I_Adelic.tex) | None required; analytic proofs. |
| II. Averaged reflection and weak Campana sums | [PDF](II_Reflection.pdf) | [TeX](II_Reflection.tex) | [V13 computation guides](../v13/README.md#reproduction), [V12 signed-search guide](../v12/Reproduction/seven/README.md), [queue checks](../v12/Reproduction/queues/README.md), [Witt statement check](../v12/Reproduction/witt/README.md). |
| III. Spectral gaps and powerful neighbours | [PDF](III_Gaps.pdf) | [TeX](III_Gaps.tex) | [Gaps guide](../v12/Reproduction/gaps/README.md), [unit-neighbour programs](../../../unit-gap/), [signed order and density certificates](../v8/Reproduction/III/). |
| IV. Least common difference of three powerful integers | [PDF](IV_Progressions.pdf) | [TeX](IV_Progressions.tex) | [Progressions replay](../v12/Reproduction/progressions/README.md), [complementary integer tests](../v6/Reproduction/oddsteps/), [earlier tests](../Reproduction/Progressions/). |
| V. Simple prime divisors of equal powers and short orders | [PDF](V_Powers.pdf) | [TeX](V_Powers.tex) | [Signed fifth-power CUDA search](../v6/Reproduction/gpu/README.md), [exact power tests](../Reproduction/V/), [cyclic/dihedral checks](../v7/Reproduction/cyclic/README.md), [enlarged fifth-power tests](../v10/Reproduction/fifth/). |
| VI. Dessins and spectral bounds | [PDF](VI_Dessins.pdf) | [TeX](VI_Dessins.tex) | [Rational gain enclosures](../Reproduction/Progressions/earlier/gains.py) and [expected output](../Reproduction/Progressions/earlier/gains.log). |

Use the explicit instructions in each manuscript, with assertions enabled. The instructions distinguish arithmetic certificate checks, full replays, and comparisons of archives. None of these alone proves the analytic comparisons or substitutes for mathematical review. The two minimal signatures remain open. For the unchanged mathematical scope see the [edition 12 proof guide](../v12/DEPENDENCIES.md) and [edition 13 II result index](../v13/Main.tsv).

[Build.tsv](Build.tsv) gives the page and figure counts for this edition. Verify the release files from this directory using `sha256sum -c SHA256SUMS`.
