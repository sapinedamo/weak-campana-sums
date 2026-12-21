# Dyadic orders ten and eleven, profile III under averaged reflection

Run from this directory with Python 3 (assertions enabled), GNU C++17 with GNU unsigned 128-bit integers, GMP and OpenMP. All tests use the CPU.

```bash
python3 -B direct.py
python3 -B reflect.py
python3 -B budget.py > local.txt
cmp local.txt ranges.txt
python3 -B audit.py > local-audit.log
cmp local-audit.log audit.log
g++ -std=c++17 -O3 -march=native -fopenmp run.cpp -lgmp -o run
OMP_NUM_THREADS=3 ./run <ranges.txt >local-run.log
cmp local-run.log run.log
python3 -B verify.py
```

The two analytic checks use the integral formulas in the earlier manuscript sections cited in the proof. All branching comparisons use rational bounds. The printed decimals are for inspection. The input ledger has four types of rows.

- P gives the sign bit, eighth-bit indices for the two inputs and a strict upper cost in thousandths.
- C gives an eighth-bit index and its inclusive integer lower endpoint in two unsigned 64-bit limbs, high first.
- A gives the dyadic order, sign bit (1 for the sum), eighth-bit index, multiplier, criterion at three (0 for no factor, 1 for divisible, 2 for either), strict lower ratio in thousandths and the two inclusive limits for x.
- L gives an odd prime and 128 times its binary logarithm rounded down.

The audit constructs odd six-full numbers in an independent order as d times a sixth power with all prime orders of d between seven and eleven. It recounts the exact oriented domain. The C++ test uses an increasing-prime recursion. All outputs of the character tests are checked by exact arithmetic. The audit checks counts and does not repeat the powerfulness test.

The main ledger starts with the rough-list size and trial-division check, followed by the number of six-full integers and jobs. The detail rows specify order, sign, interval, multiplier, ternary criterion, x count, C count, oriented positions, powerful outputs and primitive powerful outputs.
