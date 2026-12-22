# Odd inputs in the two orientations with A greater than C

Run `sh verify.sh /absolute/path/to/repository` with Python 3.10 or newer,
a 64-bit C++17 compiler and the GMP development files. Assertions must
be enabled. A fresh temporary directory holds the compiled programs.

The rational enclosure routines are imported from `new17/six/core.py`.
The four functions on the ratio mesh are read from
`new18/odd/mesh.txt` and checked by `new18/odd/validate.py`.
The two C++ programs adapt the two independent traversal methods in
`new18/odd/projection.cpp` and `new18/odd/recount.cpp`.

In `charge.txt`, rows beginning with 3 contain the order, the old
derivative charge and the improved one in millionths of a bit.
Rows beginning with 5 give the lower order threshold, a zero placeholder
and the rate for primes at least five in millionths. The threshold
1000000 represents the case of a prime dividing the order.

The six columns in `cut.log` are the sign index (0 for a difference),
the reciprocal and direct charges, the ratio numerator on the grid of
denominator 65536, and the two strict bounds on binary logarithms in
thousandths. In `odd.log`, refinement 0 retains the former derivative
bound and 1 adds the new ternary bound. Columns after the total count
the inputs allowing exceptional A, inputs divisible by 3, and the
partition of the latter into orders 6, 7 and above 7.

These are upper counts under the comparisons in Paper II. The tests
do not certify existence of an integer partner.
