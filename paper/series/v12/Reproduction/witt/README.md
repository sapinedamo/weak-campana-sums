# Witt inputs

The three applications use the combined declarations at revision [61a7dd962dd6](https://github.com/sapinedamo/Witt_ABC_Lean/tree/61a7dd962dd6e6a458c9af57d970f7987d65c02f). In a separate checkout of that exact revision, the following command verifies the reported statement forms and four document digests.

    python3 -B paper/series/v12/Reproduction/witt/check.py /path/to/Witt_ABC_Lean

The local lemmas in Merged.lean take the counted vanishing input as a parameter. The combined declarations in Logs/CountedNanoda.txt include the upstream estimate. The script checks the statements in that record. This edition did not execute Lean or an independent proof checker. The arithmetic script paper/series/v10/Reproduction/witt/signed_witt_v6.py separately verifies the rational substitutions and rounding used in the signed application.
