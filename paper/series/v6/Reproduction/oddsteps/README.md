# Large odd endpoint coefficients

From this directory use GNU C++17 with OpenMP on 64-bit Linux and assertions enabled.

~~~sh
OMP_NUM_THREADS=3 bash run.sh > fresh
cut -d' ' -f1-10 fresh > fields
cut -d' ' -f1-10 ends.log | cmp - fields
(cd ../progress && python3 -B odd_count.py ../oddsteps/ends.log)
~~~

The columns are step, height exponent, lower coefficient cutoff, inclusive upper coefficient bound, number of squarefree coefficients, number of odd multipliers before congruence tests, admitted visits, survivors of the first 80 primes, successful opposite endpoints, successful progressions and wall time in seconds. Use the first ten fields for comparison. The positive control is in the bounded-coefficient program. The independent count reverses the two loops and checks the size of each domain.
