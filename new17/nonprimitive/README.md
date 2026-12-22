# Independent check of nonprimitive pure differences

This single-threaded CPU calculation covers the nonprimitive part of the R17
difference packets with $W=w=1$, tags 93 through 118. Each packet uses
$A=x^4$, $C=y^7$, $J=A-C>0$. Its original row count, number of positions
and SHA-256 digest must match the ledger in [packets.log](../lower/packets.log).

## Result

| Quantity | Count |
| --- | ---: |
| Distinct seventh-power bases | 18,907 |
| Original step-450 progressions | 2,216,528 |
| Original positions | 2,980,192,233,663 |
| Intervals indexed by a possible common prime | 18,766 |
| Odd candidate positions before exclusions | 8,542,968,128 |
| Positions after local masks and duplicate removal | 1,662,495,164 |
| Powerful nonprimitive differences | 20 |

[nonprimitive.csv](nonprimitive.csv) gives the exact hits. Both the row in
the original packet and its step-450 offset start at zero. The queue column
records whether any prime from 7 through 127 divides the difference.
Eight hits use the plain queue and twelve require stripping.
The last four columns give the residual difference after stripping primes
through 127, a character order, a witness factor and its GPU table key.

| Tag | 93 | 94 | 96 | 97 | 98 | 99 | 100 | 101 | 110 | Other |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Hits | 1 | 1 | 3 | 4 | 3 | 2 | 4 | 1 | 1 | 0 |

Every hit has $x=ap^2$, $y=bp$, $\gcd(A,C)=p^7$ and $J=p^7T$, where
$T=pa^4-b^7$ is powerful. These are observed properties, checked after
the search. Seventeen hits have $a=b=1$ and $T=p-1$. The table lists the other three.

| Tag | $p$ | $a$ | $b$ | $T$ |
| --- | ---: | ---: | ---: | ---: |
| 96 | 2,909 | 7 | 5 | $2628^2$ |
| 97 | 4,987 | 7 | 3 | $3460^2$ |
| 110 | 3,389 | 65 | 17 | $3\cdot141522^2$ |

In tag 110, row 81,918 and offset 52,026 give $x=746545865$,
$y=57613$ and $J=2^2\cdot3^3\cdot103^2\cdot229^2\cdot3389^7$.
After small-prime stripping, $229^2p^7=(229p^2)^2p^3$. The factor $p$
has the same quadratic characters as this residual at all 24 GPU primes
and divides the residual. The verifier checks this witness directly.

All 20 hits fail coprimality. Each also has a square factor in $x$ above
the local sieve limit. Requiring global squarefreeness at entry would miss
these GPU controls.

## Coverage and exactness

The original masks exclude $q^2\mid x$, simultaneous divisibility of
$x,y$ by $q$, and exact order one in $J$, for each odd prime
$q\le127$. The bounds include the tighter upper endpoint when $3\mid x$.
The CPU search chooses the least common prime $p>127$, writes $x=pz$,
and removes duplicate positions if a smaller common prime was possible.
For a squarefree $y$,

$$
J=p^4 K,\qquad K=z^4-p^3(y/p)^7.
$$

If $p\mid K$, then $p\mid z$ and $v_p(K)=3$. Hence $J$ is powerful
exactly when $K$ is powerful. Every generated interval checks
$0<K<2^{100}$ at its endpoints. The segmented sieve in [cross.cpp](cross.cpp)
uses the unique lift of each unit fourth root from $q$ to $q^2$.
[mask_audit.cpp](mask_audit.cpp) separately counts survivors by evaluating
$x^4-C$ over full residue periods without root lifting.

The powerful predicate from [run7.cpp](../six/run7.cpp) strips primes through
127 and rejects exact first powers. A powerful remainder has the form
$u^2v^3$ with $\min(u,v)<2^{20}$. Character tables narrow the lookup
among all 119,684 eligible smaller factors including 1. Exact divisibility
and integer root tests decide the result. The run includes 8,000 positive
and 8,000 negative controls. Python factors every reported difference and
locates it in its original packet. This check concerns only the nonprimitive
part of the pure difference search.

## Reproduction

Use Python 3 with NumPy and SymPy, GCC with 128-bit integers, and GMP.
Run these commands in this directory with assertions enabled. The first
command regenerates the temporary input file `domains.csv`.

```sh
python3 -B domains.py > domains.log
g++ -O3 -march=native -std=c++17 cross.cpp -lgmp -o scan
./scan < domains.csv > hits.log
g++ -O3 -march=native -std=c++17 mask_audit.cpp -o mask-audit
./mask-audit < domains.csv > masks.log
python3 -B verify.py
```

The verifier rebuilds the input, checks both count logs for all tags and
compares the validated CSV byte by byte. Use `--emit` to regenerate the CSV.
Add `--gpu-log ../lower/pure.log` to compare all packet digests and the
per-tag GPU counts of powerful hits minus primitive hits. The GPU digest
of raw sieve returns also includes false positives and cannot identify a
specific exact hit on its own.
