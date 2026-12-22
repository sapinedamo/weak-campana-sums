# CPU check in the highest interval

The extra replay for `(H,r,s)=(105,3,0)` uses `domains.cpp` and the CPU character algorithm from the previous checks of the reversed difference. Set `REV` to the V3 `Reproduction/II/reverse` directory containing `band.cpp` and `shape.cpp`. Run in the directory containing `list.txt` and `forced.txt` from the projection. The source hashes for `band.cpp` and `shape.cpp` are the following SHA-256 strings.

~~~text
a2aae78e79cf0abd19ef80d8f3418b8533f506ed8c64b31cf8d9654ff0536a3f  band.cpp
73e387b88a8d612c2437849dcef77d581874a9e4a5edbb5132b9bd3dd7849f63  shape.cpp
~~~

~~~sh
g++ -O3 -std=c++17 -march=native -DTOP=104 -I"$REV" sample.cpp -lgmp -lcrypto -o sample
./sample > fresh.sample
cmp fresh.sample sample.log
~~~

The V3 main routine is included in the `old` namespace and never called. A compiler may warn about an implicit return in that unused function. The replay calls its initialization, arithmetic controls and candidate tests directly. This check covers one complete group in the projected domain. It takes every C in `list.txt` outside `forced.txt` satisfying `2^105 <= C < 2^106` and `C mod 4 = 3`, so all are nonsquares. It uses the same directed charge thresholds as `domains.cpp`. Every retained A satisfies `A mod 4 = 3` and `10000 A < T C` with `T <= 10000`. Thus `z = floor(C/4)-floor(A/4) = (C-A)/4` is a positive integer below `2^104`. Since `4` divides the difference, powerfulness is equivalent to powerfulness of the odd part of z. The small-factor table need only include factors with fifth power below `2^104`. The formulas use unsigned 128-bit products and shifts, with exponent 104 also used by the arithmetic controls.

Independent residue masks built over all 367 integers reject common factors at odd primes through 47 and order one at those primes, as in the GPU run. Additional masks reject order one at the primes between 53 and 83, and at 97, 103, 109 and 127. In particular, at these extra primes a common factor alone is allowed. A binary search restricts each row to `10000 A < T C`. The computation of powerfulness uses the translated characters of the V3 CPU algorithm and arbitrary-precision exact roots. The CPU character tables retain factors divisible by 3. The screen has already checked order one at 3, and character primes in the CPU tables start at 5. The GPU removes every prime through 127 before its character test. It does not use the device tables.

The last row gives `H r s number_C number_A rectangle cut tested powerful primitive SHA256`. The column `tested` follows all the masks and the row-specific cut. It differs from the device prefilter count, which precedes the cut and uses fewer primes. The SHA-256 digest is over the Python representation of the list of powerful triples `(A,C,gcd(A,C))`, in order of the A row then ascending C. Compare the two counts and the digest against the powerful and primitive counts and the second digest on the corresponding COMPLETE line of the CUDA log.

In this group the 46,875,889 rows gave 17,203,451,263 positions. The strict row cut left 15,867,758,678 positions and the CPU residue tests left 5,869,877,755. The CPU and CUDA tests identified the same single nonprimitive pair and no primitive pair. The common digest of the list of powerful triples is `c2a4ed0558bec2999b066f7e20860fe8cd8cc1455f5f01b8a228ce39c65b67de`.

The positive control from this group is

~~~text
A = 7^4 · 89^5 · 127^7
C = 11^7 · 89^6 · 127^6
C - A = 2^2 · 3^3 · 89^5 · 127^6 · 4007^2
gcd(A,C) = 89^5 · 127^6
~~~

The following stand-alone check verifies the digest by direct powers. This also explains why the pair passes the screen against common primes up to 47 and fails the final coprimality test.

~~~python
from hashlib import sha256
from math import gcd
A = 7**4 * 89**5 * 127**7
C = 11**7 * 89**6 * 127**6
g = gcd(A,C)
assert g == 89**5 * 127**6
assert C-A == 4*27*g*4007**2
print(sha256(repr([(A,C,g)]).encode()).hexdigest())
~~~
