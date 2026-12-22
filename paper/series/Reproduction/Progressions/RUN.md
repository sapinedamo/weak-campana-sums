# Additional progression checks

These are finite CPU tests. The statement for unrestricted heights depends on Theorems 34.9 and 34.10 of the R18.1 exploratory manuscript, including Hypothesis 34.1.

Use the recorded parameters only. Keep assertions enabled and run from this directory with GCC on a 64-bit Linux platform.

```bash
g++ -O3 -march=native -std=c++17 -fopenmp better.cpp -o better
export OMP_NUM_THREADS=4
./better 6 67 8192
./better 7 69 8192
./better 10 76 16384
python3 pell.py
```

Compare with d6better.log, d7better.log, d10better.log and pell.log, ignoring elapsed times. The final argument B is the cutoff on the maximal squarefree coefficient for the cubic congruence filter. Use B at most 16384 for the 128-bit check on the final Hensel root. The short branch requires the prime table to extend past 2048, as in all three runs. These are dedicated checks, not a general-purpose search for arbitrary parameters. The two counters after the visit count record survivors of the first and second neighbour tests on b at most 2048. For larger b they count survivors after testing the first 20 and first 80 odd primes not dividing the step.

The supplemental Pell tests in pell.py are necessary for step seven. The final three checks in pell.py compare the power bounds for each step using exact integers.
