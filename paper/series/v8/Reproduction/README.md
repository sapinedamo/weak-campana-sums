# Reproducing the calculations

Paths in the manuscripts start at the repository root. The first article has no numerical premise.

## Checks for the eighth edition

From this directory with Python 3.10 or later, assertions enabled, GCC and a POSIX shell, run

~~~sh
set -eu
for p in III/order_density III/signed_orders progress/transfer
do
    python3 -B "$p.py" > "$p.replay"
    cmp "$p.replay" "$p.log"
done
g++ -std=c++17 -O3 fourth/fourth_check.cpp -o fourth_check
./fourth_check > fourth.replay
cmp fourth.replay fourth/fourth_check.log
python3 -B ../../v6/Reproduction/witt/signed_witt_v6.py > witt.replay
cmp witt.replay ../../v6/Reproduction/witt/signed_witt_v6.log
~~~

- [order_density.py](III/order_density.py) uses integer products to verify the two numerical inequalities in the order-counting theorem. The exponent 1700 specifies the loss in the coefficient.
- [signed_orders.py](III/signed_orders.py) verifies the estimates for two cube-full summands. Its height comparisons go in the lower-bound direction.
- [transfer.py](progress/transfer.py) checks both relative profiles, including the unstable case and the separate step-five estimate. It does not search through progressions.
- The [independent CPU traversal](fourth/fourth_check.cpp) uses unsigned 128-bit integers. It solves every progression by an order-eight root and tests divisibility by the prime square. It is sufficient to reproduce the fourth-power test with no GPU.

The recorded [CUDA run](fourth/fourth_cuda.log) used [fourth_cuda.py](fourth/fourth_cuda.py) on Windows with 64-bit Python, NumPy, CUDA 12 NVRTC and an RTX 3050 Laptop GPU. The prime provider reported CUDA wheel version 2.0.0 and no fallback. The script compares all 295947 primes with an independent sieve before filtering for residue 1 modulo 8. To run without the original provider, use Python on [public.py](fourth/public.py) in the same directory. This substitutes that independent prime list and keeps the marking kernel. The program targets compute capability 8.6 and requires CUDA_PATH. Compare the mask digest and parity lines. Device, script checksum and timing fields can vary. The kernel marks exact simple divisors. The host performs all stripping and exact root tests. The archived run uses a contiguous flattened table with three 32-bit words per row. An earlier partial upload was stopped and supplied no result.

| Parity | Tested | Unmarked | Unmarked with odd factors removed | Exceptions |
| --- | ---: | ---: | ---: | ---: |
| Even | 67108863 | 13553561 | 317720 | 0 |
| Odd | 67108863 | 13556610 | 317881 | 0 |

Both traversals give all four counts for each parity on the half-open interval from 2 to 2^27.

## Earlier calculations retained with their original paths

| Article | Calculations | Location |
| --- | --- | --- |
| II | Signed Witt check, exceptional differences and residual factors | [Arithmetic and search logs](../../v6/Reproduction/), [previous refinements](../../v5/Reproduction/), [orientation data](../../../../new18/) |
| III | Cube-full neighbours, degree profiles and odd parts of fourth powers plus one | [Unit gaps](../../../../unit-gap/), [profiles](../../v2/Reproduction/III/), [two finite tests](../../v6/Reproduction/ferm/) |
| IV | Progression profiles, Pell cases, steps through 24 | [Earlier checks](../../Reproduction/Progressions/), [even and odd steps](../../v6/Reproduction/progress/), [odd endpoints](../../v6/Reproduction/oddsteps/) |
| V | Signed powers, ten finite boxes and dihedral bounds | [Signed search](../../Reproduction/V/), [integer and rational checks](../../v7/Reproduction/cyclic/) |
| VI | Bounds for two slopes | [Rational arithmetic](../../Reproduction/Progressions/earlier/gains.py) |

The articles distinguish previously archived runs from the checks in this edition. The earlier computations have not all been rerun. The [dependency inventory](../DEPENDENCIES.md) lists missing coverage and analytic premises.
