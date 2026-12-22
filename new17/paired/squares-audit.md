# Upper square search at (2,4,6)

The checked interval is $108.861\le\log_2 C<109.50$ for the odd difference $C-A>0$. The prior shape theorem in the paper gives $C=y^6$ with $y$ squarefree and coprime to six. The square case considered here assumes $A=T^2$ and $A$ fourth-full. The paired search in this directory covers the fourth-power subcase.

## Running the verifier

Run the following commands from the repository root with assertions enabled. The Python domain and log checks use the standard library. Rebuilding the independent mask reference also requires a C++17 compiler and approximately 256 MiB for one bitmap.

| Purpose | Command |
|---|---|
| Check the domain without reading the main transcript | `python3 -B new17/paired/squares_check.py --domain-only` |
| Recompute every independent mask count | `python3 -B new17/paired/squares_check.py --domain-only --rebuild-masks` |
| Check completed blocks while the search runs | `python3 -B new17/paired/squares_check.py --check-prefix` |
| Validate the complete transcript | `python3 -B new17/paired/squares_check.py` |

The default command requires the header and all nine blocks in squares.log. It checks the reviewed source hash, interval endpoints, all three independent counts in each block and the cardinality of the residue table. It checks that the remaining stage counts decrease weakly and that the recorded primitive count is zero. The final divisibility tests still depend on the main run. A prefix check reports the number of available blocks.

## Input bounds and parity

Integer comparisons at the four adjacent bases give the exact odd range $289561\le y\le311743$. Every prime of $T$ has order at least two. Consequently $T=k^3u^2$ with $k,u$ odd, $k$ squarefree, obtained uniquely by placing primes with odd exponents in $k$. A common prime of $k$ and $u$ is allowed. The value $k=1$ gives a fourth power of $u$ in $A$ and is covered by the preceding theorem. For $k>1$, the inequality $T<N=y^3$ implies $k<311744$ and the inclusive limit on $u$ is $\lfloor\sqrt{(N-1)/k^3}\rfloor$.

Since $\gcd(N,T)=1$, the two even factors $N-T$ and $N+T$ have gcd two. The product is powerful if and only if both odd parts are powerful. This equivalence supplies the following reductions.

1. The unit cube $N$ is $1$ or $-1$ modulo nine. If $3\mid T$ neither factor is divisible by three. Otherwise exactly one is divisible by three and must also be divisible by nine. Hence $T\equiv\pm1\bmod9$ in the unit case. When $3\mid k$ every odd $u$ is eligible. When $3\nmid k$ the eligible odd classes of $u$ modulo 18 are **1, 3, 9, 15 and 17**. In particular all three odd multiples of three remain. The checker derives these sets by testing the gcd of $T^2-1$ with nine and also checks each pair of factors over all unit cube classes.
2. At each prime $5\le p\le43$, a common divisor of $N,T$ precludes primitivity. An exact first order in either factor precludes powerfulness. In terms of $a=T\bmod p^2$ and $b=N\bmod p^2$, equality modulo $p$ requires equality modulo $p^2$, and the corresponding negative congruence requires $a+b\equiv0\bmod p^2$. The independent masks reverse the order of $N$, form the forbidden lifts of $\pm b$ and take a union. For $p\mid b$ they forbid all multiples of $p$. The verifier checks every resulting bit against the two gcd tests and the common-prime test. This reconstruction uses no acceptance masks from squares.cpp.
3. The bit at value two in $N$ and $T$ determines which factor has exact dyadic order one. Different bits give $V=N-T$ and equal bits give $V=N+T$. In either case $V/2$ is odd and below $311744^3$. A powerful $V/2$ has the form $d^3z^2$ with odd squarefree $d$ and odd $z$. Thus its key $\lfloor V/4\rfloor\bmod 2^{33}$ must occur among the keys $\lfloor d^3z^2/2\rfloor\bmod2^{33}$. This is a necessary membership test. Possible collisions only add work for the exact factor checks.
4. The independent bitmap calculation partitions the odd values by $d\bmod8$, since $d^3 z^2\equiv d\bmod8$. Each part needs only 31 index bits after the bottom three bits of the product have been removed. These disjoint parts give **139,324,666 distinct keys** from 139,619,639 odd powerful numbers.
5. For each odd prime through 4096, multiplying by its inverse modulo $2^{64}$ gives its exact quotient if and only if the resulting unsigned word is at most $\lfloor(2^{64}-1)/p\rfloor$. This follows by multiplying the bound back by $p$, with no wraparound on a successful division. The first-order rejection therefore precedes full stripping. The residual integer is below $2^{60}$ and has no prime factor at most 4096. In a powerful decomposition $b^2d^3$, both bases cannot exceed 4096 because $4096^5=2^{60}$. Thus a square or a cube is necessary and sufficient. Integer inequalities correct both root estimates. The remaining factor is exactly $2N-V$, and the final gcd check uses $\gcd(N,T)=1$.

All $N,T$ are below $311744^3<2^{55}$. Their two factors fit below $2^{56}$. The setup and endpoint loops only form products within the bounds established by the integer roots. The largest index of the underlying squarefree sieve is 311743. The 100,000-wide jobs are half-open with odd starts, so consecutive jobs partition the eligible odd bases. The terminal bits in the main masks are zero outside the 6,745 valid entries. The prefix of inputs at or below $T$ is removed before the final tests.

## Independent counts

The Python pass sums the five or nine residue classes over the admissible $N$ for short lists of $k$, and counts $N>T$ by bisection for shorter lists of $u$. A second implementation counts by traversing $T$ and decreasing the number of larger $N$ in a reversed array. The two programs agree on the rows and pairs in every block. The independent mask pass then counts the complement of the forbidden bits. The files squares_domain.log and squares_masks.log record these calculations.

| Half-open interval for $k$ | Rows | Pairs before masks | Pairs after masks |
|---|---:|---:|---:|
| [3, 5) | 16,748,780 | 107,017,169,452 | 23,361,836,797 |
| [5, 7) | 4,324,517 | 27,631,714,334 | 7,177,810,634 |
| [7, 11) | 2,610,632 | 16,680,757,788 | 4,147,689,709 |
| [11, 21) | 5,128,433 | 32,768,389,791 | 7,926,108,759 |
| [21, 51) | 3,702,835 | 23,659,458,487 | 5,624,820,858 |
| [51, 201) | 3,441,255 | 21,988,063,127 | 5,168,958,220 |
| [201, 1001) | 1,856,219 | 11,860,398,888 | 2,785,767,801 |
| [1001, 10001) | 1,020,161 | 6,518,703,982 | 1,530,956,482 |
| [10001, 311744) | 427,609 | 2,727,181,823 | 591,372,317 |
| Total | 39,260,441 | 250,851,837,672 | 58,315,321,577 |

The [completed search](squares.log) agrees in all nine blocks. Of 946,123,562 table hits, 9,810 pass the first exact test and 210 pass both. None is primitive. The independent mask rebuild checks candidate coverage. Repeating the exact tests requires replaying squares.cpp.
