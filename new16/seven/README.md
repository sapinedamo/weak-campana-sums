# Odd (2,4,7) inputs before the new endpoint cuts

This directory intersects the R15 projection with six further profiles. The reciprocal Gaussian estimates depend on the sign. Only the last column of the output uses mixed reflection S.

Run from this directory with CPython 3.10 or later and assertions enabled.

```sh
python3 reduce.py --exact --emit
```

The run uses one CPU thread and the standard library. It imports the R15 local enclosure and projection functions from `../../new15/seven` and the R14 forward integral from `../../new14/seven/forward.py`. The input is the R15 endpoint file `../../new15/corner/final.csv.gz`. Its uncompressed SHA-256 is checked before any row is processed. The exact option computes binary logarithm floors from the bit lengths of integer powers. The default shortcut uses directed squaring with exact fallback.

- `profiles.py` bounds the three Gaussian profiles, including the ratio-three scalar term.
- `direct.py` evaluates a second direct dihedral profile and its costs at higher orders.
- `reciprocal.py` evaluates ordinary and conditional reciprocal dihedral profiles with their own ternary corrections.
- `reduce.py` implements the simultaneous tests on a grid of 1/512 bit, preserving earlier height and type restrictions.
- `section.tex` gives the proof and assumptions. The run transcript records the digest of the uncompressed CSV.

The columns of `projected.csv.gz` are `C,w,difference,sum,sum_with_S`. A zero excludes that case. A one requires the partner A to be the fourth power of a squarefree integer. A two still permits other fourth-full partners. The S column is a subset of the sum column. Rows are sorted by C and disappear only if all three flags vanish.

These counts are necessary conditions before the new GPU endpoint sweeps. No surviving row asserts the existence of a partner.

| Case | R15 | Retained | Fourth power required | Other | Dropped | Changed from 2 to 1 |
|---|---:|---:|---:|---:|---:|---:|
| Difference | 55,325 | 54,932 | 25,070 | 29,862 | 393 | 632 |
| Sum | 56,789 | 56,409 | 24,936 | 31,473 | 380 | 647 |
| Sum under S | 10,603 | 10,484 | 6,759 | 3,725 | 119 | 119 |

The unsigned union drops from 77,318 to 76,833 distinct inputs. The two lists overlap in 34,508 values of C. Run `python3 audit.py` to compare the two tables independently of the enclosure code. The logs are `exact.log` and `audit.log`.
