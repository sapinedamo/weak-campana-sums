# Higher orders in a short difference

The setting is the unsigned comparison of R15, Theorem sf15:four and Corollary sf15:ratio. The proof in `section.tex` treats odd, coprime, five-full inputs with a powerful difference and larger input less than six times the smaller one. The input range comes from R15. This calculation carries both orientations of the split of the higher orders.

## Reproduce

Use GNU C++17, GMP, OpenMP and Python 3.10 or later on a 64-bit Linux host. Keep assertions enabled. Run `./replay.sh` from this directory to compile in a temporary folder, repeat all searches, check the recovered hits and compare the outputs to the archive. Set `OMP_NUM_THREADS` to change the default of four. The exhaustive phase can take several minutes on a multicore CPU. For a short check of the recorded data use `python3 -B verify.py`. Its option `--bounds-only` checks only the numerical rounding, table sizes and integer ranges.

| File | Larger input height | Method |
| --- | --- | --- |
| `lower.log` | [90,94) | `lower.cpp` |
| `middle.log` | [94,99) | `lower.cpp` |
| `top.log` | [99,103) | `three.cpp` |
| `two.log` | [103,105) at two higher orders | `two.cpp` |
| `one.log` | [105,106) at one higher order | `one.cpp` |
| `recover.log` | [90,103) | `recover.cpp` |

The programs adapt R15's `four.cpp` and `recover.cpp`. The first two height blocks cache the residues of both inputs and use an early divisibility test for squares of small primes. The three upper blocks increase the sizes of the character tables. All searches have stride one. The optional final argument of `lower.cpp` starts the loop at a selected split index to permit parallel runs. The replay script covers all four indices.

## Log columns

The count after `score` records visits within the first score cutoff. The count after `joined` uses the exact ratio, further score cutoffs and common small prime tests. The count after `tested` records the power tests after the last conditions at three and five. The final two counts record powerful differences and those with coprime inputs. The recovery code independently enumerates possible inputs sharing a large prime. It checks every positive hit using the unpacked character test. The Python script tests those same integers by direct division and verifies the GCD. Recovery checks the positive hits only. Exhaustion of the coprime range depends on the main searches.
