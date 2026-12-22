# Independent audit of the difference search

The scan starts from the earlier R15 endpoint file. This makes the device domains independent of the additional local descent and analytic projection in this directory. The audit covers the generator in `new17/lower/domain.py` and the two source generators in `scan.py` and `fast.py`. Reproduce the two checks from the repository root.

```sh
python3 -B new17/seven/partner_audit.py
OPENBLAS_NUM_THREADS=1 python3 -B new17/seven/kernel_audit.py
```

The first command uses the standard library. The second additionally uses NumPy and a C++17 compiler supporting unsigned 128-bit arithmetic. The script checks the reviewed source hashes before extracting the deterministic device-source generators. The CPU translation serializes block and lane indices, supplies integer implementations of the CUDA intrinsics and uses sequential counters for the two queues. It checks arithmetic on controls. Device scheduling, hardware execution and the results of the full runs require separate evidence.

## All 66 packet digests agree

| Input family | Groups | Progressions | Positions |
|---|---:|---:|---:|
| W = w = 1 | 26 | 2,216,528 | 2,980,192,233,663 |
| W = 1, w > 1 | 22 | 1,547,136 | 270,537,328,701 |
| W > 1 | 18 | 1,140,206 | 46,981,398,312 |
| Total | 66 | 4,903,870 | 3,297,710,960,676 |

The independent generator in `partner_audit.py` shares the R15 scalar formula library. It computes the bit indices by exact powers, builds all admissible products by adding one prime at a time to a dictionary, inverts each upper inequality separately and enumerates the residue classes by gcd tests. The 44,132 R15 inputs passing the sign and size conditions give 221,853 intervals. There are 729 possible multipliers at the common 3.5-bit allowance, with a maximum actual allowance of 2.685923 bits. The largest progression contains 2,231,679 positions. The computed step, number of records, number of positions and SHA-256 of all packed bytes match `new17/lower/packets.log` group by group. The complete results are in `partner_audit.log`.

### Bounds and prices

- The two hard-coded cutoffs are exactly the ceilings of 2 raised to 116.835 and 118.427, as verified by integer thousandth powers. The separate restriction when three divides C uses the smaller cutoff.
- For i = floor(128 c), the reciprocal inequalities are tested at (j + 1)/128, the favourable end of the interval for u. The Gaussian lower bound gives j at least floor((54953 i − 1560274 · 128)/1000000). The direct inequalities use the lower ends i/128 and k/128. The term in log w has positive sign on the left, so a lower index for that term is safe.
- The profile I correction subtracts 0.021841 from the constant, cancels the old slope in u with upward rounding, then charges 0.0363439 (i + k)/128 with downward rounding. The additional 0.189 applies only to W = 1 and three dividing x. The audit verifies that the corrected margin decreases across the grid.
- For W > 1, the prior bounds a < 117.15 and c < 110.25 give W < 2 raised to 118. At three the costs use all eight order classes in Theorem bt15:cut, including the drop from order six to seven. At other primes the exceptional price applies if p divides the full exponent. The Gaussian price 0.04114 log₂ W uses the entire prime powers. The increasing stopping bound from order ten onward is valid at every prime above three.
- If h is the first failing direct index then A is strictly below 2 raised to (i + 1 + h)/128 and at least 2 raised to (i + j)/128. The upper index is also capped at 16320. The independent audit verifies the first integer base on both sides of each endpoint by integer inequalities, including the possibility of equality at the lower end. It checks A > C and that A fits in 128 bits throughout.

### Masks, indexing and power tests

The packed row is exactly 40 little-endian bytes. Each progression has the indicated residue modulo 18 or 450. Padding by 256 strides stays within the unsigned 32-bit base range. The scan adds at most 200,000 rows per batch, and the position budget before padding is at most 2 raised to 28 for the ordinary kernel and 2 raised to 27 for the masked kernel. Thus the padded size stays below 2 raised to 32 in both. Aggregate counts use 64 bits.

The masked search is restricted to W = 1. At each prime from seven through 127 the mask removes square divisors of x, common prime divisors of x and C, and exact first orders of J. Its two disjoint queues consist of live positions without and with at least one square divisor of J among these primes. The first queue has no such prime divisor of J, so stripping only two, three and five suffices there. The second queue uses the complete strip. Each mask row has 138,796 entries per C. The largest pure packet has 1,524 distinct C values, so 28 times that count fits the grid height. The largest fourth-power residue computation is a square of an integer below 127 squared and fits unsigned 32-bit arithmetic.

After the small primes are stripped, a powerful remainder R can be written b²d³. Its smaller factor r among b and d satisfies r⁵ ≤ R < 2 raised to 128. Thus the complete list ends at 50,859,008 before sieving. It contains 5,789,596 surviving positive integers including one, with maximum 50,859,007. For the d branch the quadratic character of R equals that of d. For the b branch the cubic character of R equals that of b². The device requires divisibility by r and the host verifies the complete square or cube identity. Extra candidates are permitted throughout these filters.

For each generated source the CPU checks in `partner_checks.cpp` compare 40,000 character and divisibility evaluations and 60,000 prime stripping results with direct integer computations. They check 24,003 constructed powers and 12,000 exact first-order rejections with independently built rough tables. The ordinary kernel recovered all 18 planted values at each stride, including a 128-bit multiplier at stride 18. For the fast kernel the direct classification of all 4,034 controlled positions matched the shuffled queue construction. Exactly 1,973 positions entered the first queue and 68 the second. All 18 planted values were recovered. The full transcript is in `kernel_audit.log`.
