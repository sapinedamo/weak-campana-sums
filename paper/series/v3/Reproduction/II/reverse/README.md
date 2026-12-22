# Reverse difference in Paper II

The computation starts from the projection of M §172. Conditional coverage of that list depends on the earlier comparisons. The finite test itself asks whether any projected odd C and odd fourth-full A<C of the same residue modulo 4 have powerful C−A and gcd(A,C)=1. The full list before deleting the forced cases is used.

## CPU and count checks

Use Python 3.11+, g++ on x86-64 Linux, OpenMP, GMP and OpenSSL development headers. Work in a fresh copy and keep assertions enabled. Run `python3 check.py` to reconcile all saved device and CPU summaries. Run `bash run.sh` to regenerate both projection lists, both sets of input hashes and the separate CPU test for bands 87 through 91. The latter takes substantial time. A direct CPU repeat of all ten GPU bands is not claimed.

The file `projection.py` is from new18/reverse. Its --emit option writes list.txt and forced.txt. The CPU implementation includes shape.cpp from new17/six. Its basic prime enumeration ends before 2^22. For the four bands 88 through 91 the TAIL builds add the only possible missing inputs, p^4 with p above that threshold. This covers the entire domain because p^5 and 81p^4 are then too large. The CPU tests can discard pairs with a common small prime immediately.

The columns in recount.log and highcounts.log are H, residue, count of C, count of A, size of the rectangle, number with A<C, count of C excluding forced entries, squares among that count, and SHA-256 of each of the A and C arrays. The serialization consists of unsigned low words then unsigned high words, all little-endian and 64 bits. The enumerator for b uses decreasing primes followed by a sort. The live count uses binary search. Its source is recount.cpp.

## GPU

The production environment used Windows x64, Python 3.14, NumPy, CUDA 12 NVRTC targeting compute_86 and a GeForce RTX 3050 6GB Laptop GPU. Use the resulting list.txt in the current directory. With PrimeLabCUDA 2.0.0 in the PrimeLabCUDA2 directory in the user's home, run the following in cmd.exe.

~~~bat
py -3.14 -u -B window.py 91 92 93 > scan.raw
py -3.14 -u -B window.py 94 87 88 89 90 > extra.raw
py -3.14 -u -B high.py 95 96 > high.raw
py -3.14 -B summary.py scan.raw extra.raw high.raw
~~~

The private prime generator is optional for replay. Insert `public_replay.py` immediately before each script name in the first three commands to use the public independent sieve instead. Production checked every generated prime through 2,100,000 against that sieve. The adapter changes the prime source and identifying header. It does not change the pair search. The production runs used the private generator.

Large raw transcripts are represented by their SHA-256 hashes and compact records (scan.log, extra.log, high.log). The reducer checks every printed common divisor and its two inputs before counting it. It strips progress, repeated witnesses, metadata and record delimiters for storage. Compare domain fields except times and COMPLETE fields through their final digest. See check.log for totals. Timing, free memory and raw transcript hashes can vary. H=0 denotes the positive and negative control on small inputs. Each COMPLETE row gives H, residue, rectangle size, candidate count, powerful count, primitive count, hash of the sorted candidate indices and elapsed seconds. No raw transcript is needed to regenerate the computation.
