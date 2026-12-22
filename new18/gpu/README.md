# Descending sixth-power bands for C−A

The [proof](section.tex) handles nonsquare A without S. The [square calculation](../reverse/section.tex) is separate. Both are needed for the strict endpoint c < 106. The lower band [86,87) uses the signed assumptions of the projection.

| Range of c | y | (q,x) | Positions | Returned | Powerful | Primitive powerful |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| [108,108.861) | 8,334 | 43,585,537 | 363,241,865,358 | 295,918 | 2,156 | 0 |
| [107,108) | 8,696 | 37,507,792 | 326,167,759,232 | 292,459 | 2,236 | 0 |
| [106,107) | 7,744 | 31,503,704 | 243,964,683,776 | 245,635 | 1,941 | 0 |

The SHA-256 input digest uses the concatenation of the ordered y, q and x arrays, in little-endian words of 4, 8 and 4 bytes respectively. The host limits q by the charges on prime powers. The independent CPU reconstruction enumerates squarefree radicals. Both enforce the 1/4 bound from the R17 ratio test.

## Reproduction

On a little-endian 64-bit host with C++17, GMP, OpenSSL development libraries, Python and SymPy run the following commands from this directory.

~~~sh
g++ -O3 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=undefined recount.cpp -lgmp -lcrypto -o /tmp/r18-recount
/tmp/r18-recount | diff recount.log -
python3 -B check.py | diff check.log -
~~~

The checker compares the ordered domains, verifies all 6,333 powerful values by an independent factorization, and tests the gcd of each. The controls include a primitive powerful return. This record check does not replay the kernel.

For a full replay use Windows x64, Python 3.14, NumPy, CUDA 12 NVRTC and the external PrimeLabCUDA2 version 2.0.0 package in the home directory. The job requires CUDA, disallows fallback and compares all 155,805 primes through 2,100,000 with an independent sieve. On the tested NVIDIA GeForce RTX 3050 Laptop GPU it used 1,396.791 seconds including initialization and host work. Run from a disposable copy in cmd.exe.

~~~bat
py -3.14 -u sweep.py > replay.log 2>&1
~~~

Compare the domain and COMPLETE records, omitting elapsed times, and run check.py on the replay in place of the disposable sweep.log. The original transcript SHA-256 with CRLF line endings is db2e0191994fa0cb9c86b896e8bae0ee280d57afcf640ddf82f57e60e6cb2c42. Keep the source with LF endings to match its recorded digest.
