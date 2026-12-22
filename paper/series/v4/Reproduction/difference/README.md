# Exhausting the larger six-full difference

Theorem G concerns the sign C minus A with C six-full, A fourth-full and C larger. Its reduction uses the rational and all-real comparisons, the local estimates and earlier finite tests specified in Paper II. The mixed rule S is not required for the difference. All calculations here concern the projected domain.

## Quick check

Run Python 3 with assertions on the supplied records.

~~~sh
python3 -B check.py > fresh.totals
cmp totals.log fresh.totals
~~~

The verifier checks both positive controls, all 27 groups, the three input digests per group and the independent counts of positions passing the modular masks. The additional CPU replay in [sample.md](sample.md) covers one full group in the highest band. The other CPU checks reconstruct the domains and the masks. They are not a second full execution of the device character test.

## Rebuilding the inputs and running CUDA

First run the V3 projection from this working directory. Set REV to the absolute directory paper/series/v3/Reproduction/II/reverse in the checkout. Then perform the CPU checks below. Keep the supplied logs for comparison.

~~~sh
python3 -B "$REV/projection.py" --emit
python3 -B project_audit.py > fresh.audit
cmp project_audit.log fresh.audit
~~~

For the device replay copy the generated list.txt and forced.txt to this directory on a Windows x64 CUDA 12 system with Python 3 and NumPy. The tested machine used Python 3.14, an NVIDIA RTX 3050 6 GB Laptop GPU, and NVRTC targeting compute_86. Set CUDA_PATH to the toolkit directory. The public replay uses the ordinary sieve already checked against the private PrimeLabCUDA output. It replaces only the prime table provider and run identifier. All pair computation remains on the same CUDA path.

~~~bat
copy /Y domains.log domains4.log
py -3.14 -B -u public_replay.py 97 98 99 100 101 102 103 104 105 > fresh.log
py -3.14 -B check.py fresh.log
~~~

The optional private run substitutes exhaust.py for public_replay.py. The actual run generated 183,072 primes using PrimeLabCUDA 2.0.0 without fallback. The host asserted equality to the full independent sieve before constructing any domains. The CUDA program checks both buffer bounds and the range of the arithmetic. Assertions must remain enabled. The raw transcript uses the device name, input digests, progress, and elapsed seconds. Its original SHA-256 with CRLF endings is 4dfafaa8ad4c94c93e4d54ae1fdac5e071943d39ffa248ebe6da68a0c7f74da7. The repository uses LF.

A COMPLETE record contains H, residue, square flag, rectangle size, count after the masks (before the individual cut), device hits, powerful differences, primitive powerful differences, SHA-256 of the ordered hit indices, SHA-256 of the powerful (A,C,gcd) triples, seconds in this scan and elapsed seconds. H = 0 denotes a planted small-domain control. The counts in the mask and cut columns of totals.log are independent filters of the original rectangle. Neither is a cumulative count following the other.

## Independent reconstruction of the projected search

Use Linux x86-64 with GCC, GMP and OpenSSL development headers. Keep assertions enabled.
Rebuild list.txt and forced.txt first using the archived projection.py with --emit.
Run in the resulting directory.

~~~sh
g++ -O3 -std=c++17 -march=native domains.cpp -lgmp -lcrypto -o domains
./domains > fresh.log
cmp fresh.log domains.log
~~~

Optional arguments to domains are the first and last integer bands, both inclusive.
The eleven fields are height band H, C modulo 4, the square indicator for C, number of
C, number of A, number of rectangular positions, number with A<C, number with
10000 A < T C, then the SHA-256 digests of A, C and T. For A and C the bytes are
all low words followed by all high words as little-endian unsigned 64-bit integers.
The corresponding T per A is serialized as a little-endian 32-bit integer.

The code enumerates the full products b in decreasing prime order without using
any real bound. It first sorts those products and then scans all odd j with
A = b j^4 up to the indicated cut based on the largest element of the C group,
ignoring the extra charge at 3 to stop this loop and including it to retain
each j. The adjusted parameter T used in each test is stored in the third
digest. The two complete pair counts are computed by binary searches in the
C lists. This program does not test powerfulness.

No unsigned 128-bit multiplication in the search can overflow. In the recursion
the last unnecessary multiplication is bounded by 2^106 times 2^22, strictly.
In the j loop j=1 has already passed the outer bound, and one step increases
the fourth power by at most 81. Even a final rejected value satisfies
10000 A < 810000 times 2^106, strictly below 2^126. GMP bit lengths give the
directed logarithms without floating point. The square test corrects its
floating approximation by integer comparisons on both sides.

## Independent check of the prefilter

The optional masks.cpp count uses domains.cpp for the enumeration. It builds a
bit vector over the complete C group for every residue of A modulo p^2. The
construction sets allowed bits directly by testing the two divisibility
conditions. It uses unsigned 64-bit words and zero padding. The GPU builds
masks on blocks of 32 using a different construction. The final column of
masks.log counts the positions that pass the simultaneous tests at all odd
primes through 47, before comparing 10000 A with T C.

~~~sh
g++ -O3 -std=c++17 -march=native -mprefer-vector-width=512 masks.cpp -lgmp -lcrypto -o masks
./masks > fresh.masks
cmp fresh.masks masks.log
~~~

The preferred vector width flag can be omitted. No GPU is necessary for these
two checks. They confirm domain counts and the mask counts only. The separate
character and powerfulness tests remain necessary.

## Audit starting from every odd six-full integer

Run `python3 -B project_audit.py` in the directory containing list.txt and
forced.txt. Compare with project_audit.log. This enumerates by increasing
primes and all exponents at least six in the interval from 2^86 inclusive
to 2^106 exclusive. It does not use the R17 candidate lists or import the
projection generator. In particular, it isolates the dependence on the
two ratio inequalities in M §131 from the mixed reflection rule needed
in other signs. The directed logarithm and the upper enclosure for the
real cubic are adapted from new18/reverse/audit.py.

All tests certifying exclusions use integer inequalities. A floating estimate
is used solely to select a proposed cut. The counters named endpoint,
exact_height and split record separate tests at t=1 using the integer part
of the height, at t=1 using a lower logarithm enclosure, and at a nontrivial
cut using both inequalities. No_six counts entries without an exact order
six. For every forced input the script also checks the lower bound on A/C
and the exclusion of non-pure fourth powers. The final digest uses decimal
integers in ascending order, with an LF after each.
