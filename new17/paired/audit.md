# Independent checks on the paired factors

The tests use odd cube-full $1<N<320000^3$, $N=ty^3$, and odd $x$ with $\gcd(x,N)=1$ and $x^2<N$. Since the gcd of $L=N-x^2$ and $R=N+x^2$ is two, the odd parts of both must be powerful. The factor at two in the product automatically has order at least two.

## Reproduction

From the repository root use Python 3.10 or newer, NumPy and a C++17 compiler with OpenMP and unsigned 128-bit support. Assertions must remain enabled. The programs use the logs and both C++ sources in this directory.

    OPENBLAS_NUM_THREADS=1 python3 -B new17/paired/audit.py --counts-only
    OPENBLAS_NUM_THREADS=1 python3 -B new17/paired/audit.py --controls-only

The two transcripts are in audit.log and direct.log. Running without arguments performs both checks. The first regenerates the candidate and invertible-root counts for all inputs. The second compares the exact lists of accepted bases at both factor tests on a set of controls. Only the original scans enumerate the final representations on the whole interval.

## Input and residue counts

| Family | Eligible N | Half-residues | Candidates | Invertible roots |
|---|---:|---:|---:|---:|
| Pure cube | 159,999 | 12,799,920,000 | 2,892,969,387 | 2,541,857,583 |
| Other cube-full | 259,368 | 7,248,511,218 | 4,603,400,815 | 3,584,576,190 |

All 64 block counts agree. The independent calculation enumerates $N=z^3a^4b^5$ with odd coprime squarefree $a,b$, taking $y=zab$ and $t=ab^2$. This description is unique by the prime exponents modulo three.

Write $L=d s^2$, $d=\delta v$, $\delta=1,2$, $v$ odd squarefree. The condition on $L$ is $v\mid s$. The following strict bounds suffice.

| $N\bmod 8$ | $\delta$ | Necessary bound | Further restriction |
|---|---:|---|---|
| 1 | 1 | $16v^3<N$ | $4\mid s$ |
| 1 | 2 | $8v^3<N$ | $2\mid s$ |
| 3 or 7 | 2 | $2v^3<N$ | $2v\equiv N-1\bmod 8$ |
| 5 | 1 | $4v^3<N$ | $s\equiv2\bmod4$ |

The checker counts by $v$, independently of the scan over the smaller representatives of roots modulo $y$. For each prime $p\mid y$ with $p\nmid v$, the number of roots of $-\delta v$ modulo the full prime power of $y$ is two or zero according to its quadratic character. For $p\mid v$, the number is one if $p$ divides $y$ exactly once and zero otherwise. Indeed $v$ is squarefree and a square cannot have exact order one modulo $p^2$.

Let $m=\gcd(v,y)$. Enumerate the divisors $m$ formed from the primes of order one in $y$. Write $v=mu$, with $u$ odd, squarefree and coprime to $y$. For each remaining prime, intersect the quadratic character sets in the variable $u$. The weight of a surviving $u$ is $2^{\omega(y)-\omega(m)-1}$, from the Chinese remainder theorem and pairing opposite roots. If every prime is in $m$, only the zero root occurs and its weight in the scanned half is zero. The invertible-root count is the contribution from $m=1$. The checker applies the table by truncating the bit sets, including the extra class modulo four when required.

## Lifts and Euclidean recovery

The inverse of $2r$ modulo $y$ is valid at every lifting stage. Given a root $w$ modulo $M$, set $n=\gcd(y,N/M)$. Each new base $M$ is a multiple of $y$, so $n\mid M$ and $w\equiv r\bmod n$. The next root has the form $w+Mh$. The linear congruence modulo $n$ fixes a unique digit $h$. The formulas for the first two digits give the exact divisions by $y$ used in both sources. The extra factors of $t$ require at most two more stages.

After replacing the root by its smaller sign, write $ws-kN=\pm x$. The fraction $k/s$ is reduced. Since $N-2xs=(x-s)^2+(d-1)s^2>0$ by oddness of $N$, this fraction occurs among the convergents of $w/N$, as shown in the paper. The remainder and denominator recurrences start at $w,1$. Skipping remainders above the integer square root of $N$ and stopping when the denominator exceeds that root cannot omit a representation. The final test checks all intervening pairs.

The bounds $N<2^{55}$ and $d\le640000$ keep the two initial lifting products in unsigned 64 bits. The square of a lifted root and the product $d s^2$ use unsigned 128-bit arithmetic. Subsequent Euclidean denominators are at most $N$. The even factors are below $2^{56}$. Once odd primes through 4096 have been stripped, any powerful remainder below $2^{60}$ must be a square or a cube. Otherwise its two nontrivial factors in a representation $a^2b^3$ would have bases exceeding 4096.

## Direct representation controls

| Family | Inputs | Direct trials | Bases passing L | Bases passing both |
|---|---:|---:|---:|---:|
| Small pure | 500 | 3,178,114 | 622 | 0 |
| Small mixed | 660 | 4,398,251 | 487 | 0 |
| Large pure | 12 | 4,421,036,526 | 18 | 0 |
| Large mixed | 12 | 4,421,190,893 | 3 | 0 |

The checker verifies both C++ source hashes. It compiles temporary copies of the scan functions with a record operation at each successful factor test. The sorted lists of $x$ agree exactly with the independent calculations.

For every $N\le1001^3$ the reference calculation visits every odd $x$ below $\sqrt N$. It uses a set of all admissible even values generated as $\delta d^3 h^2$ with $d$ odd. The 24 large controls include all four odd residue classes modulo eight and one- and two-stage extra lifts. They are selected by maximizing $N$ in each class specified in the script. For each control the reference calculation exhausts $L=\delta d^3h^2<N$ with odd $d$, permitting repeated representations. It tests $N-L$ by an odd-square residue table, an integer-corrected square root and a gcd. After deduplication it tests $R$ separately by enumerating odd cubic divisors with square quotient in the odd part. These reference calculations do not use modular root lifting or continued fractions.

## Separate upper square domain

The command below gives the initial domain of squares.cpp with its unrestricted arguments. The transcript upper-domain.log records the counts by interval in $k$. For the independent masks, proof of the reductions and full log comparison, see [squares-audit.md](squares-audit.md).

    OPENBLAS_NUM_THREADS=1 python3 -B new17/paired/audit.py --upper-square-domain

Write $N=y^3$, $T=k^3u^2$, with $k$ odd squarefree, $k>1$, and $u$ odd. The integer endpoint tests give 6,745 eligible $y$ values. If three divides $k$, the residue test on $T$ is automatic. Otherwise $k^3\equiv\pm1\bmod9$ and $T$ must be divisible by three or congruent to $\pm1\bmod9$. This leaves $u\equiv1,3,9,15,17\bmod18$. Count each progression to $\lfloor\sqrt{(N-1)/k^3}\rfloor$. For shorter progressions one can sum in the other direction, counting all $N>T$ by bisection. This gives 39,260,441 rows and 250,851,837,672 pairs before the masks. The independent count of odd powerful numbers below $311744^3$ is 139,619,639.

Since $N,T$ are odd, exactly one of $N\pm T$ has dyadic order one. Call it $V$. Then $V/2$ is odd and below $311744^3$. If the odd part is powerful, $V/2$ has a representation $d^3z^2$ with odd squarefree $d$ and odd $z$. The residue table indexed by $(V\mathbin{\mathrm{div}}4)\bmod 2^{33}$ contains this value because the stored key is $\lfloor d^3z^2/2\rfloor\bmod 2^{33}$. A collision merely permits an additional value to reach the exact tests.
