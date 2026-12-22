# Independent CPU audit of reflected fourth powers

Run `python3 audit.py` in this directory with assertions enabled. The program uses integer and rational arithmetic and imports no generator, projection or CUDA code. It checks the **search domain**, including all seven ordered row hashes. It does not repeat the GPU search for powerful outputs.

| Floor of log₂ C | Inputs | Progressions | Positions |
|---:|---:|---:|---:|
| 100 | 370 | 44,696 | 20,696,001,032 |
| 101 | 404 | 48,440 | 23,405,232,850 |
| 102 | 452 | 54,144 | 26,957,580,634 |
| 103 | 499 | 60,088 | 30,152,622,565 |
| 104 | 544 | 65,256 | 28,618,726,254 |
| 105 | 473 | 56,448 | 16,206,324,156 |
| 106 | 321 | 38,576 | 3,502,158,326 |
| **Total** | **3,063** | **367,648** | **149,538,645,817** |

## Coverage

The unsigned searches use `low` for 81 ≤ log₂ C < 85 and `middle` for 85 ≤ log₂ C < 93. Use `middle.py 93` and `sweep.py 93` to include the last bin. The reflected search reuses the sum case there, adds `reflected.py` for 93 ≤ log₂ C < 100 and then uses these progressions below the signed upper caps. This last conclusion assumes rule S and the upper endpoint exclusions.

In the low and middle generators every admissible A factors as W x⁴, where W contains all prime powers of orders at least five. Each such prime costs at least 0.315650 log₂ p in the direct budget. This bounds the prime list. The high-order break uses the uniform rate 0.129850 from order ten on, except at three where the loop continues to the height cutoff. The asserted failures at 105 and 116 bits respectively bound both A and W. The middle code rounds log₂ w down to an eight-bit multiple, enlarging the permitted Gaussian allowance. Its high endpoint uses the first failing eighth-bit bin. The inverse fourth-power thresholds include the lower endpoint and exclude the upper one.

## High signed domain

The R15 conditional column partitions into 1,397 values below 85 bits, 3,224 from 85 through less than 93, 2,594 from 93 through less than 100, and 3,388 at or above 100. The signed upper endpoint cuts remove 325 from the last group. The remaining flags give W = w = 1. Independently sieving squarefree y ≡ 3 modulo 4 with 7 ∤ y gives exactly the same C = y⁷ as the R15 input sliced at 100 bits and the two caps 106.657 and 105.125 bits, the latter for 3 | C. The check regenerates both integer thresholds by direct power comparisons. It uses the R15 seventh-order charge at three and the R14 profile II constants, including a conservative 0.189 bits at 3 | x from the 0.189300079 figure in `../../new14/seven/retune.log`.

For i = floor(128 log₂ C) and k = floor(128 log₂(A/C)), the audit scans the feasible bins linearly using the prescribed outward rounding. The reciprocal dihedral bound already forces k ≥ 1280, so the reciprocal Gaussian bound is redundant. At the first failing bin h, x is below 2^((i+h+1)/512). The additional one allows for rounding C down. The audit computes integer thresholds by binary search on 512th powers. It obtains the allowed classes by combining moduli 2, 9 and 25 separately, checks them against all 50,625 residue pairs, and counts each progression by subtracting floor quotients.

## Arithmetic checks

After stripping primes through 127 a powerful remainder has the form a²b³. At least one of a and b is below the fifth root of the strict output bound. Its primes exceed 127. The quadratic characters match b and the cubic characters match a², so at least one bucket contains a divisor, including 1. The host verifies the full square or cube identity and coprimality. The CPU audit counts the three cofactor lists independently, tests the character identities on every nonzero residue pair at the selected primes, and checks the two-limb division test at limb boundaries. For every high progression it verifies the output bound and checks 32-bit indexing through the last padded thread. These checks leave compilation and execution of the CUDA kernels as separate assumptions.
