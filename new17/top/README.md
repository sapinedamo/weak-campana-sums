# Nonsquare inputs in the upper band at (2,4,6)

The [proof](section.tex) uses the R13 shape and direct inequalities, the R14 height reduction and the [separate treatment of squares](../paired/README.md). It requires no averaged reflection. Here $C>A$ and $108.861\le\log_2 C<109.50$.

Write $C=y^6$, $A=qx^4$ with fourth-power-free q and $b=\mathrm{rad}(q)$. The case $q=b^2$ belongs to the square calculation. The two implementations use products of prime powers and enumeration by the radical respectively. They both widen the lower comparison endpoint to 870/8 and use all odd squarefree y prime to six from 289560 through 311743.

| Domain | Count |
| --- | ---: |
| y | 6,745 |
| Products before testing the fourth-power bases | 1,159,931 |
| Nonempty progressions | 2,145,197 |
| Ordered pairs (q,x) | 48,560,673 |
| Positions in the product with y | 327,541,739,385 |

The input hash covers the concatenation of little-endian y, q and x arrays using 4, 8 and 4 bytes per entry. The device script checks it before launching the main kernel. The independent enumeration uses a 64-bit product to evaluate $b^2$.

## Reproduction

On Linux, from this directory, use a little-endian 64-bit host with GNU C++17, GMP, OpenSSL development files, Python and SymPy. Keep assertions enabled.

~~~sh
g++ -O3 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=undefined recount.cpp -lgmp -lcrypto -o /tmp/recount17
/tmp/recount17 > /tmp/recount17.log
diff -u recount.log /tmp/recount17.log
python3 -B check.py
~~~

The checker validates the two domains against each other, the arithmetic endpoints, the controls, every powerful return by factorization and the absence of a coprime return. The prime control uses 155,805 primes through 2,100,000. The device predicate is the R14 two-word test on a new input domain.

For full device replay use the same Windows CUDA environment as the [difference at seven](../lower/README.md). In a disposable checkout run the following commands from this directory in PowerShell 7. This overwrites only the disposable copy of the original transcript.

~~~powershell
python -B -u top.py | Set-Content -Encoding ascii top.log
if ($LASTEXITCODE -ne 0) { throw "Upper band search failed" }
python -B check.py
~~~

The file [top.log](top.log) records the exact hits, together with the control and device identifiers. Timing, memory and metadata vary. Reconcile arithmetic counts and digests using the checker.
