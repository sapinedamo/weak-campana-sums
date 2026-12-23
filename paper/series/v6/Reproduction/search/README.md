# Signed square searches at heights from 144.06 through 148.75 (upper endpoint excluded)

Use a scratch copy of this folder on Linux x86-64 with GCC, OpenMP, GMP, Python 3.10 or later. Set ROOT to the absolute path of the project root. The input source and kernels are the fifth-edition ones. The interval generator selects Y greater than one and removes all excluded orders in X at three. It uses exactly the same nine profiles and outward rounding as the previous search. The first interval starts at 144 for coverage. The reduction to this domain applies only from 144.06 onwards.

~~~sh
set -e
prev="$ROOT/paper/series/v5/Reproduction/search"
for x in upper.cpp scan.cpp independent.cpp newremaining.csv
do
  cmp "$prev/$x" "$x"
done
python3 -B other.py "$ROOT/new18/five" 1152 1190 > all.windows
python3 -B select.py < all.windows
python3 -B prime_cases.py < all.windows
python3 -B verify.py "$ROOT/new18/five" | cmp - audit6.log
g++ -O3 -std=c++17 independent.cpp -o count
g++ -O3 -std=c++17 -march=native -mprefer-vector-width=512 -fopenmp upper.cpp -o upper -lgmpxx -lgmp
export OMP_NUM_THREADS=4
for k in tail mixed multiple higher
do
   ./count <"$k.txt" >control.new
   cmp control.new "$k.control"
   ./upper <"$k.txt" >result.new 2>totals.new
   cmp result.new "$k.out"
   cmp totals.new "$k.err"
done
python3 -B check.py | cmp - totals.log
~~~

The four files are disjoint by ordered parity and coefficient pair. After the large Y test, mixed selects X outside sixth powers when neither coefficient has a factor of three. The multiple file selects the remaining composite supports of X with both exceptional factors nontrivial. The higher file removes the remaining single-prime X with exponent different from six when Y exceeds one. The interval test verifies all endpoints and skipped windows separately. The control counts signed positions without the modular bit masks. It does not replay those masks.

Each result row contains the even side, X, Y, number of nonempty height intervals, number of signed progressions, positions, survivors through 83, survivors through 251 and exact squares. Logs with extension err contain only the original aggregate counters on standard error. Coefficient pairs are necessary conditions and may have no admissible bases.

After a successful check, run `python3 -B remaining.py` to export the upper-interval list `residual.csv`. Its first column names the even input. A blank fourth column means that X is not a prime sixth power. The list omits the further conditional tests for order five at three. Neither signs nor possible bases are counted in its rows.
