# Three excluded residue classes for five-full inputs

Run `python3 new16/large/verify.py` from the repository root with Python 3.9 or later. The program uses the R15 interval library and the archived coefficient list. It verifies the uncompressed list hash before counting and writes its results to standard output. Compare them with `verify.log`.

The proof in `section.tex` uses the comparison assumptions specified in the paper. Both signs use the same sieve after multiplying the ratio by the sign. The counts refer to coefficient pairs decorated with ordered residues modulo 25, restricted to inputs prime to five. A surviving residue class does not imply a solution.
