# Device checks for (2,4,6)

The archived runs used an NVIDIA GeForce RTX 3050 Laptop GPU, Python 3.14 on Windows, CUDA 12 NVRTC, NumPy and PrimeLabCUDA 2.0.0. Each run required the CUDA backend with fallback disabled. The ordinary reference sieve reproduced the entire prime array. The public replay selects this reference sieve before building the same tables and running the same device code. It requires no access to the private prime package.

Set ROOT to the repository root. On Linux, the following checks reproduce the intervals and verify the archived input counts, byte digests, controls and reported records. Run in this directory.

~~~sh
python3 -B windows5.py "$ROOT/new18/direct" >combined
head -n182 combined | cmp - even1.txt
tail -n146 combined | cmp - even2.txt
python3 -B windows5.py "$ROOT/new18/direct" extend | cmp - extension.txt
python3 -B windows5.py "$ROOT/new18/direct" last | cmp - last.txt
python3 -B check.py | cmp - totals.log
cmp sums.txt ../sum/grid.txt
python3 -B ../sum/check_sum.py sums.log | cmp - ../sum/totals.log
~~~

Each difference row gives the case, hundredth-bit index, upper and lower ratio cut numerators over 65536 and half-open intervals for the two bases. The intervals for the sums are generated as described in ../sum. The four difference files partition the pure cases. The last file adds 25 strips under the improved local reading at seven. No device test assumes that an input pair is primitive before it is generated. The splitting test in the differences only guarantees completeness for primitive outputs.

To repeat the full GPU computation run the following commands at a Windows command prompt with CUDA_PATH set. Keep the archived logs for comparison.

~~~bat
py -3.14 -B public.py even1.txt > replay1.log
py -3.14 -B public.py even2.txt > replay2.log
py -3.14 -B public.py extension.txt > replay3.log
py -3.14 -B public.py last.txt > replay4.log
py -3.14 -B public.py sums.txt > replay5.log
~~~

Compare the box rows through their two digests, omitting elapsed time. The first digest covers both ordered little-endian input vectors. The second covers sorted indices of positions returned to the host. A zero index for the height denotes a positive control. The empty odd-sum box has no eligible second base. Device assertions detect a zero or out-of-range difference, an unexpected residue in a sum, a counter overflow risk or an incomplete transfer. The input reconstructions do not repeat the device tests.
