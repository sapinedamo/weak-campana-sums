# Replaying the tests at seven

Run from the repository root. The programs in this folder check the two searches for the pair of fullness thresholds (4,7). They never start a device job. Python 3.10 or later, NumPy and SymPy are used. Keep assertions enabled. For exact file digests use a checkout without line-ending conversion.

    dir=paper/series/v12/Reproduction/seven
    python3 -B "$dir/host.py"
    python3 -B "$dir/check.py"
    python3 -B paper/series/v12/Reproduction/queues/check_invariants.py

## CPU reconstruction

The small host test checks the factors of the 20 nonprimitive returns of the pure difference group and prints the digests of the other CPU results. To regenerate those results use the following command with GNU C++17, GMP and OpenMP available.

    python3 -B "$dir/host.py" --full | diff -u "$dir/host.log" -

The full option repeats projection, endpoint and partner construction, including all 66 groups of 4,903,870 progressions. It also compiles sequential controls for the generated device arithmetic. It rebuilds the nonprimitive subdomain, compares an independent mask count and verifies every factorization against its location in the full list. The nonprimitive program includes earlier arithmetic routines from new17/six/run7.cpp. That program's own entry point is never called. No other signature is enumerated. The full option runs the C++ checks in a temporary copy. The repeated integer counts agree with the original logs. In particular, 18,766 nonprimitive rows yield 8,542,968,128 odd positions before masks and 1,662,495,164 after the masks and the least-prime rule.

## CUDA reconstruction

Use the original device programs under new16 and new17 from this checkout. They expect Windows x64, 64-bit Python, NumPy, the CUDA 12 runtime compiler, a compatible driver and a device supporting compute capability 8.6. The band and difference programs also use the measured PrimeLabCUDA 2.0.0 prime provider and check all 13,848 primes through 150,000 against a CPU sieve. The original environment must supply that provider for identical device runs. The packaged CPU verifier does not import it.

The following PowerShell commands are for a fresh serial run. They emit the records to standard output. Run them independently and preserve the logs outside version control. A full run can take hours.

    python -B -u new16/low/prepare.py
    python -B -u new16/low/grid.py
    python -B -u new16/middle/reflect_gpu.py
    python -B -u new16/pure/pure.py
    python -B -u new16/upper/bands.py
    python -B -u new16/middle/sweep.py 93
    python -B -u new17/lower/scan.py @((293..310)+(193..214))
    python -B -u new17/lower/fast.py @((93..100)+@(118))
    python -B -u new17/lower/fast.py @(101..111)
    python -B paper/series/v12/Reproduction/seven/compact.py new17/lower/fast.py
    python -B -u new17/lower/fast_compact.py @(112..117)
    python -B paper/series/v12/Reproduction/seven/blocks.py

The upper run in the release has two pieces. A host memory interruption occurred after the second cell in band 7. The first log is deliberately left incomplete. The second run repeated bands 7 through 10, including both cells. The checker keeps bands 1 through 6 from bands.part.log and bands 7 through 10 from tailbands.log, after comparing both copies of the two shared cells. The reflected range was repeated in full. No unfinished search or device control is counted as a completed domain.

An allocation failed in the original host driver during group 112 of the difference search. The archived partial file otherpart.log ends with the input digest for that group. The checker validates this digest and uses only completed groups 101 through 111 from that file. The next run starts group 112 from its first row. For a fresh run without an interruption the commands above already separate the two domains.

The program compact.py derives a second host driver from fast.py after checking the original file digest. The CUDA code and return ordering for the final digest are unchanged. The driver regenerates the tables for at most 8,192 adjacent rows at a time. In each such block it partitions the prefix sums into consecutive batches of at most 2^25 positions. Each progression is shorter than this limit. When a block starts at row h, the table for row j is now indexed by j − h. The original row number is retained in the sorted result. The script blocks.py recomputes every batch boundary and table index directly on the CPU and checks all six original input digests. The output digests are compared with the full-size runs from the earlier edition.

The upper rectangles contain 336,618,454,865 positions before filtering. Of these, 225,600,096,016 were tested. Including the other four runs gives 765,348,515,415 assigned positions. The remaining difference search uses a separate list of 3,297,710,960,676 positions. Counts across these computations measure work, not the cardinality of a disjoint union of integers. The check compares program digests, control outcomes, domain hashes, queue sizes, returned indices by digest, powerful counts and primitive counts. Wall times and free memory are machine-dependent.

## Scope

Coverage is relative to the analytic and arithmetic reductions in Theorems 9.1 and 11.3. This replay reuses the earlier initial data specified in the paper. It cannot establish an analytic input or certify that all previous projections were lossless. Neither a matching hash nor a second run of a kernel is an independent proof of that kernel's correctness.
