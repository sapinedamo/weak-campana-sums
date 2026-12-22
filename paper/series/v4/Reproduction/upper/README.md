# Upper interval at (2,5,5)

Work in a fresh copy of this directory on 64-bit Linux with GCC, OpenMP, GMP (C++ bindings) and Python 3.11 or later. ROOT is the checkout containing new17/large and new18/five. Keep assertions enabled. The archived settings favoured AVX-512. The preferred vector width option may be omitted.

The theorem uses the original 3,190 ordered pairs from M and the four mesh bounds in the local directory. It does not rely on the improved list for even C. The separate signed tests in ../output cover divisibility of J by 3 or 5. The windows here cover heights from 149 inclusive to 149.212 exclusive when gcd(J,15) = 1.

~~~sh
python3 -B check.py
python3 -B windows.py "$ROOT/new18/five" 150 212 > top.txt
python3 -B windows.py "$ROOT/new18/five" 100 150 > middle.txt
python3 -B windows.py "$ROOT/new18/five" 50 100 > lower.txt
python3 -B windows.py "$ROOT/new18/five" 0 50 > base.txt
sha256sum -c windows.sha256
g++ -O3 -std=c++17 independent.cpp -o count
g++ -O3 -std=c++17 -march=native -mprefer-vector-width=512 -fopenmp upper.cpp -o upper -lgmpxx -lgmp
for run in base lower middle top
do
  ./count < "$run.txt" > fresh.control
  cmp fresh.control "$run.control"
  OMP_NUM_THREADS=3 ./upper < "$run.txt" > fresh.out 2>fresh.err
  cmp fresh.out "$run.out"
  cmp fresh.err "$run.err"
done
~~~

The input columns give the even side, X, Y, lower endpoint offset in thousandths from 149, u0, u1, v0 and v1. The u interval is half open. Both bounds for the magnitude of the signed multiplier are included. Each output row gives the side, X, Y, number of windows, progression count, position count, survivors through 83 and 251, and exact squares. Pair counts are local to a file and may not be added as distinct pairs. The control uses a separate residue calculation and groups the u counts before counting signed magnitudes. The exact square predicate uses GMP. The included scan.cpp is identical to the one in ../output.

The check.py script compares archived counts and totals. It does not perform the full search. The cross-check ../audit_windows.py validates window coverage and directed integer endpoints after the input files are regenerated.

## Higher orders at three

These two further searches use the improved dyadic list for even C and the original list for even A. The input is the file newremaining.csv regenerated in ../local. The scripts use all 42 eighth-bit slices ending at 149.25. Their conclusions concern 144.06 ≤ h < 149 after the main exclusion. Thus the signed position totals overlap the upper-interval searches and must not be added as disjoint counts.

~~~sh
for run in nine order
do
  python3 -B "$run.py" "$ROOT/new18/five" ../local/newremaining.csv > "$run.txt"
  ./count < "$run.txt" > fresh.control
  cmp fresh.control "$run.control"
  OMP_NUM_THREADS=4 ./upper < "$run.txt" > fresh.out 2>fresh.err
  cmp fresh.out "$run.out"
  cmp fresh.err "$run.err"
done
sha256sum -c extra.sha256
python3 -B check.py nine order
~~~

The archived nine run partitions the pairs into two batches, separating Y = 117649 or X = 257298363 from the other seven pairs. The order run separates the two rows with even C and X below 180000. The tables retain the order of their input windows. Each batch uses the same upper.cpp and the totals are sums over the disjoint batches within each run. A single invocation per file reproduces the same rows and totals.

## Independent direct CUDA calculation

The two rows (X,Y) = (257298363,3125) and (2187,117649) were also run on the GPU. Extract these rows with the following command and copy two.txt and direct.py to a Windows x64 CUDA 12 machine as described in ../difference. The extract is also included for convenience.

~~~sh
awk '$3==117649 || $2==257298363' nine.txt > fresh.two
cmp fresh.two two.txt
~~~

~~~bat
py -3.14 -u -B direct.py > fresh.direct
~~~

Compare the pair lines with direct.log, ignoring the elapsed time. This test computes each signed progression on the device by direct modular powers and a table of quadratic residues. It uses neither the CPU word masks nor the periodic shifts. Both cases have X divisible by 3 and even C. The progression step is 12 for Y divisible by five and 60 otherwise. In these two cases 3, 5 and 7 are the only primes in 5XY. The script asserts that it is running exactly the specified pairs. It checks all counts through primes 83 and 251.
