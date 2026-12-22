# R18 · The two five-full entries

This directory contains the proof and numerical certificates for the high-height part of the (2,5,5) analysis. The hypotheses are those in section.tex, including S and the comparison and local rules in the R17 paper. Each sign is covered. The small lists describe necessary conditions and still admit unknown squarefree multipliers.

## Results under the stated assumptions

Both signs satisfy `h < 149.212`. If five divides J, the upper bound is `148.242`. The finite reductions below concern only `h >= 144.06`, where the revised ratio estimate gives `log2(A/C) > 16.217`. The signed sieve counts represent positions in the scan windows. One position reached the exact square predicate and failed it.

| Even input | R17 factor pairs | Analytic list | Pairs checked by the signed sieve | Signed positions | Remaining factor pairs | Remaining coefficient pairs | Necessary bound |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| C | 3,866 | 2,964 | 214 | 12,629,291,938,004 | 2,750 | 2,229 | XY < 2^63 |
| A | 658 | 489 | 49 | 13,391,274,582,873 | 440 | 393 | XY < 2^52 |

If three divides A, the final factor counts drop to 1,053 and 171. If five divides J, the unit residue test gives at most 276 and 49 coefficient pairs, respectively, by comparing columns II and III in `collect.log`.

When three divides A and five divides J, either Y equals one or X equals one and Y is a power of seven of exponent six through nine. For even A only exponent six survives in the second case. With even A divisible by 3^6 and five dividing J, only three full pairs remain, all with Y equal to one. See Corollary f18:exception.

## Reproduction

Run from this directory in the complete repository. The quick replay uses the Python standard library with assertions enabled. It regenerates the scalar and list certificates, using the stored mesh integers and signed sieve logs. The real replay additionally regenerates the four mesh integers. The window replay recomputes every window digest and independently counts both signed progressions. The full replay also compiles the R17 scanner with a C++17 compiler, OpenMP and GMP, enumerates the signed progressions and compares all counters and job digests. It can take several minutes or longer. The per-run temporary files go in the default temporary directory.

```sh
sh verify.sh
sh verify.sh --real
sh verify.sh --windows
OMP_NUM_THREADS=2 sh verify.sh --full
```

The input list is the decompressed content of `../../new17/large/remaining.csv.gz` from Corollary lg17:tail. Its construction, the old finite checks and the underlying comparison inequalities are dependencies. Their validation is separate. The Python files import the R17 rational interval, dyadic integration and real mesh modules directly. The signed scanner is the same `../../new17/large/tail.cpp` that R17 used with the indicated parity and denominator. The non-unit denominators for even C use a process-specific constant to avoid recompiling the identical masks for each value. A first-use accessor ensures that this constant is ready when the tables are initialized. No device code or network calls are needed for this directory.

## Certificates

| Files | Role |
| --- | --- |
| section.tex | TeX proof for inclusion in the R18 paper |
| reverse.py, reverse.log | Two-slot dyadic saving and gain in the lower bound on d |
| arch.py, arch.log | Four outward-rounded real mesh integers |
| forward.py, forward.log | Two sets of forward cuts and weights, with the height ceilings |
| weights.csv | Nine fixed profiles. The first three fields give the two cuts in thousandths and the short dyadic weight in hundred-thousandths. The remaining pairs give ordinary and ternary weights in hundred-thousandths in the order specified in the proof |
| refine.py, refine.log, refined.csv.gz | Exact order costs and intersection of affine constraints for the same height parameter |
| extra.py, extra.log | Additional ratio and multiplier bounds, with and without the restriction that three divides A |
| tail.py, mixed.py, evenA.log, evenA52.log, evenA729.log, evenC.log, mixed.log | Signed sieve inputs, SHA-256 digests and complete scan counts |
| windows.py, windows.log | Window digests and signed progression totals rebuilt independently of the C++ mask loop |
| branch.py, branch.log | Combined restrictions at three and five, including the explicit exceptional forms |
| collect.py, collect.log, remaining.csv.gz | Reconciliation after the signed tests, with projected coefficients, unit residues and multiplier bounds |

The compressed CSV columns are `even_input,X,Y,a_A,a_C`. Here A = X u^5 and C = Y v^5, where the two squarefree multipliers are coprime to 5XY and to each other. The coefficients are obtained by reducing prime exponents modulo five. A pair can have several preimages under this projection. Remove rejected full pairs before projecting. The three residue columns use Corollary lg16:list and agree for both signs.

Each log records only the part of the computation described in its row. In particular the signed test checks every admissible multiplier for the listed large-product cases. A zero count there does not settle the other factors.

## Decompressed CSV checksums

| File | SHA-256 |
| --- | --- |
| `refined.csv.gz` | `01b42be4251b2c95fd078bb300724535c91cb0fa02a2b0eaad890ee0bfd620df` |
| `remaining.csv.gz` | `a4f3e859001cd5685699bc73aa1c418015fff70cc538403929db6300340d3687` |
