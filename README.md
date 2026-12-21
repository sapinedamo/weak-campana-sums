# Weak Campana sums and powerful neighbours

Private research draft R14, 21 December 2026. The article incorporates the previous work and the additions from the seven parallel questions. Start with page 2, then Sections 138–146 and Figure 32. The baseline table uses 14 rows.

The three signatures remain open. The conclusions assume the specified rational comparisons, local estimates and earlier tests. The last column on page 2 assumes the additional mixed reflection rule S. In particular Section 139 identifies the volume inequality on the finite presentations it needs. The computational checks address discrete or numerical claims. They cannot establish that input.

## What is in the release

* The paper directory contains the R14 article, PDF, TeX file and 14 source figures. Compile from this directory with Tectonic and Latin Modern fonts. The input index in new14/audit uses the compiled auxiliary file. The matrix points to statements and explicit proof blocks. Review status in the index is descriptive.
* The original R14 private archive preserves the R13 distribution and earlier releases. Their own instructions and programs apply to the earlier calculations.
* The new14 directory contains the additions. Reading the TeX fragments individually requires the definitions and numbering in the flat article. The subdirectories checks and audit contain the CPU check outputs and the proof index. Keep the current directory structure for imports and earlier proofs.

## Candidate data

The definitive table is `new14/corner/final.csv.gz`. Decompressing it yields Campana_247_R14.csv. Load C and w as arbitrary-precision integers or text, since spreadsheet number formats can truncate them. Each of the 103728 distinct C values has one row. The representation is C = w y^7. The squarefree factor y is the product of primes other than seven having exact order seven in C. Each of the remaining three fields is a separate condition.

| Field | Meaning | Retained | Type 1 | Type 2 |
| --- | --- | ---: | ---: | ---: |
| difference | A minus C | 75985 | 31845 | 44140 |
| sum | A plus C | 76346 | 31838 | 44508 |
| sum_with_S | A plus C with the additional reflection rule | 15835 | 8988 | 6847 |

0 excludes this smaller input for the indicated case under its hypotheses. 1 requires A = x^4 for a squarefree x. 2 allows a higher prime order in A and can also permit a pure fourth power. All surviving values still require the partner and a powerful result. The first two lists overlap in 48603 entries. The last column concerns a subset of the ordinary sum.

`residues.py` implements the additional necessary local tests for type 1. Its blocks(c,sgn,lo,hi) iterator accepts sign −1 for the difference or +1 for the sum, and a half-open interval of positive bases. It returns arrays needing further tests. The reported fractions refer to complete residue periods with equal weight per C.

## Host checks

Use little-endian 64-bit Python 3.12, NumPy and SymPy with assertions enabled. Run `bash verify-r14.sh all` from the extracted root, or select grids, lower, upper, sum, seven, projection or five. The seven groups were also run separately. Replaying all CUDA tests is a separate operation. Section 146 and the directory notes describe scope.

* grid and signed cover first returns, list matching, common cuts and masks. The volume and local identities require mathematical review.
* lower covers the odd difference at six. Run `python3 -B bounds.py` and `python3 -B check.py` in that directory. To rebuild every input digest by the alternate radical enumeration, use `g++ -O3 -std=c++17 recount.cpp -lgmp -lcrypto -o recount` and `./recount` with GNU C++, GMP and OpenSSL.
* sum covers the order-five sum at six. Run the host supplement as well as the device calculation. The supplementary cusp involves 193877 positions.
* biga covers the larger fourth-full input at six. Its device domain at m = 12 and 13 requires the additional CPU pass for 40198285 positions. The proof includes that pass. The included README gives the regeneration commands.
* seven and sevenplus cover both signs with order seven at two. Run check.py without --quick to regenerate all 208 domains per sign. In sevenplus use `python3 -B project.py --emit`, then `python3 -B refine.py --emit`, then `python3 -B coherent.py --emit`. In corner run `python3 -B bounds.py`, `python3 -B recount.py`, `python3 -B final.py --emit`, `python3 -B check.py` and `python3 -B residues.py`. The host recount compares the three lists of y, counts the bases again by Möbius inversion, and checks ordered input digests.
* small and large cover the fifth-order problems. The C++ tests need GNU C++17, OpenMP and GMP. For full host replay see small/replay.sh and large/README.md.

## Device replay

Use Windows x64, an NVIDIA driver, CUDA 12 with NVRTC, a compute capability 8.6 target and NumPy. Set CUDA_PATH to the toolkit root. The runs used the RTX 3050 6 GB Laptop GPU and the separately installed PrimeLabCUDA2 2.0.0 in the current user's home directory. The GPU prime receipts report the provider's own verification field. The scripts independently compare the generated primes with an elementary sieve or trial division and require CUDA without fallback. The CUDA kernels for testing the expressions are embedded in the Python sources.

Execute these commands from the indicated subdirectories of new14. Save the output separately and compare domain digests, returned-record counts and totals. Timings and available memory vary.

| Directory | Command |
| --- | --- |
| lower | `python -B -u twist.py 880 879 878 877 876` |
| sum | `python -B -u scan.py` |
| biga | `python -B -u grid.py` and `python -B -u other.py` |
| seven | `python -B -u diff.py` |
| sevenplus | `python -B -u sum7.py` |
| corner | `python -B -u corner.py` |

The lower check uses 411370671679 positions. The sum uses 69035641644. The two seventh-order domains use 534779636862, followed by 51546871917 positions for the higher bands, including a separate signed test. Device grids can contain noncoprime inputs and some rectangles include pairs outside the final orientation. These totals describe computational work. They do not represent a count of distinct primitive pairs. The controls are separate. The records do not replace a full replay on independent hardware.

To regenerate the proof index from the extracted root use

```bash
python3 -B new14/audit/ledger.py paper/Weak_Campana_Sums_R14.tex --aux new14/audit/final.aux --output new14/audit --overrides new14/audit/overrides.json --specialized cyclic,degree12 --strict
```

