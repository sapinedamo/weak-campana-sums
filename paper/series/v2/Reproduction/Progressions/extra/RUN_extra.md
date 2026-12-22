# Two further progression checks

The files here extend the finite CPU tests at steps 6, 7 and 10. An implication for all heights uses the comparison hypothesis and the earlier finite checks of R18.1, Theorems 34.9 and 34.10. The code uses unsigned 128-bit arithmetic and OpenMP. Use the recorded arguments, GCC on a 64-bit Linux platform and keep assertions enabled.

```bash
g++ -O3 -march=native -std=c++17 -fopenmp eleven.cpp -o eleven
g++ -O3 -march=native -std=c++17 -fopenmp twelve.cpp -o twelve
export OMP_NUM_THREADS=4
./eleven 11 77 16384
./twelve 12 67 8192
./twelve 3 67 8192
python3 bounds.py
```

Compare the outputs with eleven.log, twelve-odd.log, twelve-even.log and bounds.log after ignoring elapsed times. The arguments give the reduced common difference, the strict power-of-two exponent bound for the reduced centre and the cutoff for the cubic congruence test. The third run tests step 12 after dividing each term by four. The conditions at two are then automatic once the factor four is restored. Its log uses the reduced difference 3. The Python script checks power bounds and elementary exceptional cases.

Each tested count includes repeated visits to a centre. The next two counters count survivors after each neighbouring term for coefficients up to 2048. For larger coefficients these counters record survivors after the tests at 20 and 80 odd primes. The final hits counter follows exact testing.
