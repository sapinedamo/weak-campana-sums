# Fourth powers plus one

The program fourth.cpp tests x from 2 to 2^21 - 1. The second program uses the four roots modulo each eligible prime and marks whole progressions. The first uses a sieve and unsigned 128-bit arithmetic. The second uses trial division and GMP. Use GNU C++17, Linux x86-64, and GMP with C++ headers. Keep assertions on.

~~~sh
g++ -O3 -std=c++17 fourth.cpp -o fourth
g++ -O3 -std=c++17 sieve.cpp -lgmpxx -lgmp -o sieve
./fourth | cmp - fourth.log
./sieve | cmp - sieve.log
tail -2 fourth.log | cmp - sieve.log
~~~

A hit would be an input with powerful odd part. The finite statement needs no spectral assumption.
