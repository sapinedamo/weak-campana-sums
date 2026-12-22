# Evidence for the fifth edition of Paper II

Run the commands in a fresh copy. Set ROOT to the absolute path of the repository and start in this directory. Use 64-bit Linux, Python 3.11 or newer with NumPy and SymPy, GCC with OpenMP, GMP and its C++ bindings. The device programs have a separate Windows environment. Keep assertions enabled. The numerical checks do not establish the hypotheses that project arithmetic witnesses into the search domains.

## Signed two-column comparison

~~~sh
python3 -B witt/signed_witt_v5.py | cmp - witt/signed_witt_v5.log
~~~

The proof in Section 18 deals with the hypotheses, weighted degrees, relation multipliers and simultaneous nonvanishing. The script checks the parameters and cost. The specialization is not a Lean theorem. The earlier combined formalization and the two-slot calculation in V3 are credited in the manuscript.

## The four orientations at (2,4,6)

* [Odd cases](odd/README.md) contains the two independent enumerations, enclosures and mesh checks. [Odd sum](sum/README.md) gives the windows, counts, device input digests and the final recount for both odd orientations.
* [Even differences](even/README.md) gives the CPU searches of the exceptional factor at five and the two extra local calculations.
* [CUDA programs](gpu/README.md) gives the pure even differences and the odd sum, including a public replay without PrimeLabCUDA.
* To repeat the odd difference, run the following commands. The implementation is the V3 square-slice code, with revised inputs. The verifier also runs on the archived transcript. Its independent count uses congruence classes modulo 54. The last line of the C++ transcript is a summary.

~~~sh
cd odd_diff
g++ -O3 -march=native -std=c++17 -fopenmp square_slice.cpp -o slice
OMP_NUM_THREADS=4 ./slice 72261091719 72386419204 8237724 8254027 >fresh.log
cmp fresh.log slice.log
python3 -B verify.py "$ROOT/new18/direct" | cmp - audit.log
cd ..
~~~

## The remaining signed outputs at (2,5,5)

The one-profile argument is independent of the search on the larger list. Run the following commands to check its cost and compare it with the earlier lists.

~~~sh
python3 -B five/single_profile.py "$ROOT" | cmp - five/single_profile.log
python3 -B five/order_six.py "$ROOT" | cmp - five/order_six.log
~~~

See [signed searches](search/README.md) for the full replay. The inputs are connected to the [fourth edition](../../v4/Reproduction/README.md). The data at the old upper endpoint and the signed output exclusions retain their original hypotheses.

The six-paper archive contains the input files needed here, including the original arithmetic helpers under new17 and new18. Historical material omitted from the archive can be found in the full repository.
