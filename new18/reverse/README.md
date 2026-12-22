# R18 difference at (2,4,6) with C > A

The proofs are in [section.tex](section.tex). Here C is sixth-full, A
is fourth-full, and C − A must be powerful. All three integers must be
pairwise coprime. Heights are binary logarithms. These programs cover
the projected input list, the first height band, a forced family and
the square-A part of the three highest bands.

The input projection assumes the R17 comparison, local and finite
results and averaged reflection S. The high square-A check only uses
the R17 bounds for this orientation, including 4A < C above height
106 and exclusion of simultaneous fourth-power A and square C. Those
bounds do not use S. The high nonsquare-A search is separate.

| Height | Inputs C | Positions | Powerful after masks | Primitive |
| --- | ---: | ---: | ---: | ---: |
| 86 to 87 | 4,555 | 17,430,284,156 | 123 | 0 |
| Forced fourth powers | 2,205 | 10,864,827,731 | 0 | 0 |
| 106 to 107, square A | 7,744 | 128,168,571,056 | 124 | 0 |
| 107 to 108, square A | 8,696 | 171,157,172,204 | 134 | 0 |
| 108 to 108.861, square A | 8,334 | 192,601,889,978 | 146 | 0 |

The lower endpoint is included and the upper endpoint is excluded.
For square A the fourth column counts pairs where both odd parts
are powerful. Every such pair in the three upper bands fails
coprimality.

After removing the first band and the forced fourth powers, the
projection leaves 150,952 candidate values of C, including 105,455
squares. Combining the upper square-A and nonsquare-A exclusions
down to 106 removes 24,774 more values. This leaves 126,178 inputs,
including 80,681 squares, in the half-open range from 87 to 106.
These are necessary conditions and do not imply a partner A exists.

## Reproduction

From this directory run one of the following commands.

| Command | Work performed |
| --- | --- |
| `bash replay.sh records` | Check the stored counts and cross-check the domains. |
| `bash replay.sh domains` | Regenerate the two lists, check every new exclusion and forced restriction against R17 and repeat the independent position counts. |
| `OMP_NUM_THREADS=4 bash replay.sh full` | Regenerate domains, repeat all five CPU scans and compare all logs. |

Use Python 3.10 or later with assertions enabled. The two longer
commands also require Linux, a 64-bit GCC toolchain supporting C++17,
OpenMP, unsigned 128-bit arithmetic and the GNU MP development
library. The high test allocates a 1 GiB bit array in each run.
The replay uses a temporary directory and removes it on exit. The
complete run covers over half a trillion positions and can take
considerably longer than checking the recorded results.

## Input lists

`projection.py --emit` writes the sorted decimal lists `list.txt` and
`forced.txt`. To retain these intermediate files, run this command
directly in a scratch directory using the path to `projection.py`.
The lists are identified by SHA-256 in [audit.log](audit.log). The
first digest there is the published digest of the R17 row generated
by `new17/six/audit_cases.cpp` with `-DPOST` and argument 4.

The new projection uses a common split of the direct and reciprocal
bounds for the ratio A/C. All numerical exclusions use directed integer
bounds. A second verifier, [audit.py](audit.py), reads the R17 integers,
factors all inputs it needs to certify and constructs fresh rational
cuts using a different logarithm algorithm. Its floating point proposal
never decides an exclusion. The old list contains 165,738 entries.
Both routes support all 8,063 omissions and all 2,205 fourth-power
restrictions. The two new lists have 157,675 and 2,205 entries,
respectively. The second is a subset of the first.

## CPU checks

[The lower and forced scans](test.cpp) reuse the trial prime and
character tables from [R17](../../new17/six/shape.cpp). The smaller
factor search covers both factors in the representation of the odd
part as a square times a cube. Before either scan the program checks
the original arithmetic controls, 25,000 additional planted powerful
examples and 25,000 additional comparisons between the modified and
original tests. The offsets represent the two integer quotients by
four. Equal residues modulo four ensure exact subtraction. Each class
line gives the residue, number of inputs and size of the fourth-full
table. The forced run generates odd fourth powers directly and has
no such table. Its total columns and those of the lower scan give
positions, positions after masks, powerful differences and primitive
powerful differences. The 37 forced inputs in the first band occur
in both searches.

[The upper scan](paired.cpp) tests squares A = T² with C = N² in
three bands. It checks both odd parts of N ± T. The header gives
the number of N, the number of odd powerful values below the bound
and the number of distinct bits set. The first two columns on each
remaining line give the half-open range of the squarefree factor k
in T = k³u². The remaining columns are as follows.

| Column | Meaning |
| --- | --- |
| 3 | Distinct T with some admissible N > 2T before the prime masks |
| 4 | Pairs (T,N) before the prime masks |
| 5 | Pairs passing all masks for the primes 5 through 43 |
| 6 | Pairs with a marked bit for the factor of exact dyadic order one |
| 7 | Pairs passing both bit tests and the first exact test |
| 8 | Pairs passing both exact tests |
| 9 | Pairs also passing the gcd test |

All exact roots proposed in floating point are certified by integer
comparisons. For an odd divisor p the programs may test divisibility
by multiplication by its inverse modulo 2^w. The unsigned product is
at most floor((2^w − 1)/p) exactly when the division is exact. Every
inverse used in these tests is checked. The high test compares its
exact classifier and bit coverage with trial division on the 100,000
odd integers below 200,000.

[The independent count](recount.cpp) uses a fourth-power-free factor
for the low scan and arithmetic progressions for the high scans.
The forced count uses nested integer square roots in `audit.py`.
The high bands in `recount.log` are ascending even though the CPU
search runs in descending order. The final joint rows of `audit.log`
give counts conditional on the indicated lower and upper exclusions.
The label 109 is shorthand in the log for retaining the entire R17
upper band below 108.861. The upper exclusion for all A also requires
the separate nonsquare-A evidence.
