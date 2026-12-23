# Product comparison and spacing with common factors

Run these commands at the repository root. Python 3.11 or later with the standard library suffices for the arithmetic. Keep assertions enabled. The search uses a C++17 compiler supporting OpenMP and unsigned 128-bit integers.

```sh
set -eu
proof=paper/series/v13/Reproduction/product
search=paper/series/v3/Reproduction/II/spacing
tmp=$(mktemp -d)
python3 "$proof/weighted.py" "$search/spacing_parallel.cpp" > "$tmp/weighted.log"
diff -u "$proof/weighted.log" "$tmp/weighted.log"
python3 "$search/spacing_count.py" > "$tmp/spacing_count.log"
diff -u "$proof/spacing_count.log" "$tmp/spacing_count.log"
g++ -O3 -std=c++17 -fopenmp "$search/spacing_parallel.cpp" -o "$tmp/spacing"
OMP_NUM_THREADS=2 "$tmp/spacing" > "$tmp/spacing_parallel.log"
diff -u "$proof/spacing_parallel.log" "$tmp/spacing_parallel.log"
```

The first check extends `paper/series/Reproduction/II/product_rates.py`. It enumerates the frequency patterns for both profiles and checks the claimed pointwise pivot improvement on every affine piece, including the mixed orders 121 and 21. The minimum and maximum operations insert their exact rational crossings. After subdivision, checking both endpoints proves the inequality throughout each piece. Each integral uses outward rational intervals for logarithms. Only the printed decimal approximations use floating point.

The same check accounts for short orders caused by cancellation. At the prime two, if the order of the transformed numerator is between three and five, the reduced entry has two fewer orders. The derivative valuation is at least −1/2. The check charges the two extra orders separately and restores the saving in the global estimate. The largest short-order charge in either row is below 8.815, within the allowance of 9.10.

The last part of `weighted.py` checks all 208 hard-coded integer thresholds by cubing each threshold and its predecessor. The two independent enumerations then reproduce the following counts.

| Pair | Upper limit on the larger input, exclusive | Second entries | Signed tests | Hits |
| --- | ---: | ---: | ---: | ---: |
| (4, 6) | 2^109 | 7,398,974 | 1,022,325,117 | 0 |
| (5, 5) | 2^91 | 4,521,865 | 750,916,747 | 0 |

The Python count verifies coverage. The C++ search tests fullness. The analytic comparison and the local valuation estimates are mathematical inputs to the arithmetic checks. These programs neither establish the spectral theorem nor test the two open signatures.
