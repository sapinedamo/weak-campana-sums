# Computational record for the sixth edition

Work in a scratch copy. Set ROOT to the absolute directory containing paper, new17 and new18. Use Python 3.11 or later with assertions enabled unless a subdirectory states a different version. Programs that import the earlier numerical libraries use NumPy and SymPy. CPU searches use GNU C++17 on x86-64 Linux, OpenMP and GMP. Each directory with a long search has its own instructions, parameter files and logs. In particular the logged counts and the time required to obtain them have different roles.

| Paper | Record | Scope |
| --- | --- | --- |
| I | [Prior material](../../v2/Reproduction/) | The fixed-scale residual bound is proved analytically. No numerical step is required for that bound. |
| II | [Even differences](four/), [ternary charges](five/), [Witt parameters](witt/), [signed squares](search/) | The even test uses the existing [split kernel](../../v5/Reproduction/gpu/) with new input. The new exceptional CPU program replaces the old sign convention. |
| III | [Fourth powers](ferm/) | Two traversals test the odd part of x⁴ + 1 for 2 ≤ x < 2²¹. |
| IV | [Progressions](progress/), [large odd endpoints](oddsteps/) | Both directories are needed. The complementary domains are counted again in a different order. |
| V | [CUDA verification](gpu/) | Full signed fifth-power run. The host-prime driver is available for replay. |
| VI | [Earlier calculations](../../v2/Reproduction/) | The moving-set corollary follows by a height and degree argument. |

From this directory the short independent checks for the new Paper II constants are

~~~sh
set -e
python3 -B witt/signed_witt_v6.py | cmp - witt/signed_witt_v6.log
python3 -B five/ternary.py "$ROOT" | cmp - five/ternary.log
python3 -B five/classify.py "$ROOT" | cmp - five/classify.log
(cd search && python3 -B check.py | cmp - totals.log)
(cd four && python3 -B audit.py "$ROOT" cpu | cmp - cpu-audit.log)
(cd four && python3 -B audit.py "$ROOT" gpu | cmp - gpu-audit.log)
~~~

The two GPU computations used the NVIDIA GeForce RTX 3050 Laptop GPU on ManuPC with PrimeLabCUDA 2.0.0 for the prime stream. The reference lists were compared on the host. Public replay can use the reference stream. The four large signed searches for (2,5,5) ran on the CPU. Agreement on the sizes of the arithmetic domains does not independently verify every prime mask.

Earlier programs remain in [V5](../../v5/Reproduction/), [V4](../../v4/Reproduction/), [V3](../../v3/Reproduction/) and [V2](../../v2/Reproduction/). In the V5 even-difference calculations only the pure-power tests are used for the new proof. Read the hypotheses of each theorem before applying any finite calculation to an unbounded problem.
