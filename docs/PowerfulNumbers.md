# Powerful numbers, Erdős problems and the two open signatures

[Project overview](../README.md) · [R18 manuscript](../paper/Weak_Campana_Sums_R18.pdf) · [Proof index](../new18/audit/results.tsv) · [Dependencies](../new18/audit/matrix.tsv)

## Six-paper edition

[Paper II](../paper/series/II_Reflection.pdf), Sections 15–17, gives the common-factor gap, the joint witness restrictions and the two exact-power implications. [Paper III](../paper/series/III_Gaps.pdf) distinguishes the complete 88-bit CPU test from the comparison at arbitrary heights. [Paper IV](../paper/series/IV_Progressions.pdf) extends the earlier conditional bound $d\ge6$ below to $d\ge13$ with the stated additional inputs. [Paper V](../paper/series/V_Powers.pdf) distinguishes the equal-power search from the larger full-number searches. See the [complete series](../paper/series/README.md) for the omitted cases and the [review](../paper/series/Audit/README.md) for the remaining assumptions.

## Cumulative manuscript

The question is how much of a prime factorization an additive relation can force. For $N>1$ write $\mu(N)$ for the smallest positive exponent in its prime factorization, and put $\mu(1)=+\infty$. An $r$-full integer has $\mu(N)\ge r$. A **simple prime divisor** has exponent one. A positive integer is powerful exactly when it has no simple prime divisor.

**Reading the results.** The two proposed exclusions are open. This note distinguishes what their exclusion would imply from results already stated in the draft. A reference to an R18 result carries its comparison, local and computational hypotheses. The page numbers refer to the cumulative R18 PDF. Independent review is pending.

## The exact power cases

The two open signatures are conditions on **all** prime orders. Exact powers are a useful special case. The following deductions refer to the indicated R18 results and their hypotheses.

| Coprime positive inputs | What the draft covers | R18 source |
| --- | --- | --- |
| $a^5,b^5$ with $a>b$ | Neither sign gives a powerful value. The finite test covers $a<2^{24}$. The extension to every height uses the comparison and local estimates specified in the theorem, without averaged reflection S. | Theorem 120.1, p. 496. Use a negative second base for the difference. |
| $a^m,b^m$ with $m\ge6$ and $a>b$ | Both inputs are sixth-full, so each sign gives a simple prime. | Theorem 56.4, p. 270, under the rational comparison and local rules. |
| $a^4,b^6$ | The sum is excluded. So is the difference with $b^6>a^4$. The other direction requires odd bases and a nonsquare output. | Corollaries 172.1, 161.2 and 73.5, pp. 648, 619 and 346, with their local and finite checks and S where used. |

**Putting the exact powers together.** Order the exponents $4\le r\le s$ and suppose $r+s\ge10$. The table treats $(4,6)$, $(5,5)$ and equal exponents from six onwards. For $r=4$ and $s\ge7$, apply Corollary 163.4 with S. For $r\ge5$ and $s\ge6$, apply Theorem 68.7 with its real quadratic input. Thus the combined R18 arguments cover all sums in this range and all positive differences except the orientation $a^4-b^6>0$. The proof for arbitrary full integers still needs both open exclusions.

**Why the fifth-full case remains open.** Under the separate exclusion of $(2,5,6)$ in Theorem 68.7, each input of any $(2,5,5)$ witness has a prime of exponent exactly five. If that input were a perfect power of exponent $e>1$, then $e$ would divide five, forcing $e=5$. Theorem 120.1 rules out having two such inputs. At least one input must therefore have an exponent five and another exponent at least six that is not divisible by five. For instance $2^5\cdot3^6$ illustrates the factorization pattern alone.

**Why the mixed case is directional.** For $A=a^4$, $C=b^6$, the only surviving sum row in Corollary 172.1 has both inputs odd. But two odd squares sum to 2 modulo 4. For $C>A$, Corollary 161.2 excludes a fourth power $A$ against a square $C$ in the difference. For $A>C$, the positive dyadic orders permitted by Corollary 172.1 are five in $A$ or seven in $C$. Both contradict the indicated powers. Finally Corollary 73.5 excludes simultaneous squares $A,J$. Thus a powerful $a^4-b^6>0$ would have to be nonsquare. With these assumptions the narrower exact-power question concerns only that orientation.

## Why five would be sharp

Take coprime positive integers $a>b$. If $(2,5,5)$ is empty, each of the integers

$$
a^m+b^m,\qquad a^m-b^m
$$

has a simple prime divisor for every integer $m\ge5$. Indeed, each input is fifth-full. A powerful result for either sign would be a witness. The prime may depend on the sign.

As the previous section explains, R18 obtains this exact-power conclusion under its own inputs. The proposed exclusion at five would give the same guarantee for arbitrary fifth-full inputs. The next examples show that even the exact-power version cannot start earlier.

Both identities below have coprime bases.

$$
1322049209^4+427511122^4=17^3\cdot73993169^2\cdot338837713^2,
$$

$$
10113607^4-4319999^4=6\cdot41056761311940^2.
$$

Both outputs are powerful. In the second identity the integer being squared is divisible by six. See [Elkies and Goel on fourth-power sums](https://doi.org/10.1007/s40993-022-00415-9) and [Pineda Montoya, Proposition 5.4](https://hexagonmath.org/pdf/2612.03045v2#page=67) for the examples and their context.

**Mixed exponents.** For coprime positive $a,b$ and integers $r,s\ge4$ with $r+s\ge10$, order the two exponents. If the smaller is four, the larger is at least six. Otherwise both are at least five. The two proposed exclusions would therefore give a simple prime in each positive sum or absolute difference of $a^r$ and $b^s$. This covers every placement in a primitive generalized Fermat equation with a third exponent at least two. At total nine, $3^4-2^5=7^2$ and $11^4+3^5=122^2$ show why the threshold is sharp for both signs.

**A consequence for quotients.** If $a-b$ is powerful, a simple prime of $a^m-b^m$ cannot divide $a-b$. It therefore occurs once in the integer quotient $(a^m-b^m)/(a-b)$. The same argument applies to $(a^m+b^m)/(a+b)$ when $m$ is odd and $a+b$ is powerful. These follow under the same assumptions as the equal-power result for $m\ge5$.

## Products with a variable step

Let $x>d>0$ be coprime integers. The elementary identities

$$
(x-d)x(x+d)=x(x^2-d^2),\qquad \gcd(x,x^2-d^2)=1
$$

show that the product is powerful exactly when both $x$ and $x^2-d^2$ are powerful.

* If $d$ is cube-full, a powerful product would make $x^2$ fourth-full and $d^2$ sixth-full. Their difference would be powerful. This is the $(2,4,6)$ case with $A=x^2$ and $C=d^2$.
* If $d$ is powerful and $x$ is cube-full, the same argument applies with $A=d^2$ and $C=x^2$.

Consequently, excluding $(2,4,6)$ would force a simple prime in the product in either case. In particular, under this proposed exclusion, if the step and product were both powerful, the centre and the step would each have to contain a prime of exponent exactly two. Coprimality matters. Take $x=432$ and $d=216$. The terms $216,432,648$ are all cube-full, as is the step.

**What R18 already gives.** In the two cases above, $A$ and $C$ are squares. Their orders at two must be even. In Corollary 172.1 (p. 648), the difference rows have dyadic orders $(0,0),(5,0)$ or $(0,7)$ under the stated assumptions including S. Only $(0,0)$ is possible for two squares. Thus $x,d$ must both be odd. One of $x-d,x+d$ is then 2 modulo 4, so the three terms cannot all be individually powerful.

The two square-input cases above have $h=2\log_2 x$. Substituting this into the two odd difference rows of Corollary 172.1 gives the following necessary bounds for a powerful product.

| Additional condition | Which input is larger | Necessary range for the centre |
| --- | --- | --- |
| Cube-full step $d$ | $A=x^2>C=d^2$ | $41.5\le\log_2 x<72.1575$ |
| Cube-full centre $x$ and powerful step $d$ | $C=x^2>A=d^2$ | $43.5\le\log_2 x<53$ |

When $x,d$ are odd the endpoints share a factor of two. Their product can absorb an exponent one at two. For example, the outer terms 2 and 4 have powerful product 8, although 2 is not powerful. This example illustrates the shared factor only. Full exclusion of $(2,4,6)$ would also handle the product condition in the two rows above.

## What if a witness exists?

Assume the R18 exclusions of $(2,4,7)$ by Corollary 163.4 (p. 624, including S) and of $(2,5,6)$ by Theorem 68.7 (p. 322, using the separate real quadratic comparison over $\mathbb{Q}(\sqrt{5})$).

| If a witness exists for | Its two input minima must be | Reason |
| --- | --- | --- |
| $(2,4,6)$ | $(4,6)$ | Raising the first minimum gives $(2,5,6)$. Raising the second gives $(2,4,7)$. |
| $(2,5,5)$ | $(5,5)$ | Raising either minimum gives $(2,5,6)$ after ordering. |

A triple witnessing both would have two entries of minimum order at least five and one of order at least six. All three are powerful. Ordering the three minima would therefore give a witness for $(2,5,6)$, a contradiction. This argument allows different assignments of the three entries.

Under those two R18 exclusions, any witnesses would add exactly their own cells to the proposed list of nonempty signatures. Raising either threshold takes us into an excluded region. Lowering a threshold gives a cell already witnessed. A single example would disprove the proposed bound nine in Proposition 88.2 (p. 388). It would be consistent with finiteness.

## Consecutive integers

### The unit and neighbours of fourth-full integers

Theorem 64.3 (p. 304) excludes $(2,4,8)$ under its rational comparison, local rules and finite checks. It permits the unit and does not use averaged reflection S. Taking the eight-full input equal to 1 gives a simple prime divisor in each of $X-1$ and $X+1$ for every fourth-full $X>1$.

This deduction already covers arbitrary perfect powers $X=a^m$ with $a\ge2$ and $m\ge4$. No hypothesis on the two open cells is needed.

### Problem 366 and the order of the two integers

[Erdős problem 366](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/366.lean) asks whether a positive powerful $n$ can have a cube-full successor $X=n+1$. The unit argument above reduces a hypothetical example to $\mu(X)=3$. The triple $(n,X,1)$ has thresholds $(2,3,\ell)$ for arbitrary $\ell$. An existence classification that allows all placements cannot distinguish the order of the neighbours.

**R18.1 update.** The [new unit-gap section](../paper/Weak_Campana_Sums_R18_1.pdf) derives the required comparisons from ASH Theorem 3.3 and from Theorem 10.2 with Lemma 10.3. Both feed an independently reproduced finite check below $2^{88}$. See the [consolidated status](../README.md#erdos-366-unit-gap-classification). General gap estimates retain their stated inputs. The underlying ASH preprint is used as stated and is not independently certified here.

Theorem K (p. 9) summarizes two separate arguments. Either route, with its stated hypotheses and finite tests, gives the complete list for cube-full $X>1$ and powerful $B$ at distance one.

| Route | Reduction and finite input | Conclusion in R18 |
| --- | --- | --- |
| Degree 24 | Theorem 32.1 bounds $\log_2 X$ by 87.4, and by 83 for noncubes. Proposition 32.4 improves the noncube bound to 82. Lemma 27.2 and the integer calculation of Proposition 26.6 treat the two ranges. | Corollary 32.5, p. 126 |
| Relative degree 48 | Under Hypothesis 34.1 over $\mathbb{Q}(\sqrt{3})$, Theorem 34.5 gives $\max(X,B)<2^{81}$ for a unit gap. Lemma 27.2 covers $1<X<2^{84}$. | Corollary 34.6, p. 140 |

The two resulting pairs $(X,B)$ are $(8,9)$ and $(12167,12168)$. Here $12167=23^3$ and $12168=2^3\cdot3^2\cdot13^2$. In each pair the powerful number is the **successor**. The question asks for a powerful **predecessor**. Under either route the answer is negative. In particular, two consecutive integers cannot both be cube-full, and every other consecutive pair of powerful numbers must have a prime of exponent two in each member.

Lemma 27.2 (p. 98) reports a finite check of 1,238,588,366 cube-full inputs in both directions. That check alone has a height limit. The paragraph following Corollary 34.6 explicitly retains Hypothesis 34.1 as an input. Accepting averaged reflection S does not supply either specialization by itself. R18.1 instead supplies each instance directly from the cited ASH results, with a common finite search.

For related work see [Jain's search](https://doi.org/10.5281/zenodo.25139770), [DeLise's conditional classification](https://hexagonmath.org/2612.03010v1) and [the relative gap argument by justin](https://hexagonmath.org/2612.02830v1).

### Problem 137 at length three and problem 364

[Problem 137](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/137.lean) asks about powerful products of consecutive integers. At length three, write the product as $x(x^2-1)$ with $x>1$. Its two factors are coprime. If the product were powerful, $x$ would be powerful and $x^2$ would be fourth-full with a powerful predecessor. Theorem 64.3 rules this out under its own inputs. The argument uses only the unit case, and there is no need to assume that $x-1$ and $x+1$ are separately powerful.

In fact, if $x>1$ is powerful, the simple prime of $x^2-1$ given by Theorem 64.3 must be odd. For even $x$ the difference is odd, and for odd $x$ it is divisible by eight. This prime divides exactly one of the neighbours, to order one.

The product of three individually powerful integers is powerful, so the same argument excludes three consecutive powerful integers ([problem 364](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/364.lean)). The [OpenAI treatment of Erdős–Mollin–Walsh](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/The-Erdos-Mollin-Walsh-conjecture-and-gaps-in-powerful-progressions-December-14-2026/paper.pdf) gives a separate proof and treats common difference two. The three-factor argument here leaves longer products outside its scope.

### Problem 936 and Fermat numbers

For the powers-of-two variants of [problem 936](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/936.lean), Theorem 64.3 treats all $m\ge4$. The smaller cases are explicit.

| $m$ | $2^m-1$ | $2^m+1$ |
| --- | --- | --- |
| 1 | **1** | 3 |
| 2 | 3 | 5 |
| 3 | 7 | **9** |

Bold entries are powerful. This establishes the conditional classification for $m\ge1$. The factorial variants of problem 936 require other arguments.

In particular, every Fermat number $F_j=2^{2^j}+1$ would have a simple prime divisor. The first two values are 3 and 5. All later exponents are at least four. If $p$ occurs once in $F_j$, then $2^{2^j}$ is congruent to $-1$ modulo $p$, so the multiplicative order of 2 modulo $p$ is $2^{j+1}$. It occurs once in $2^{2^{j+1}}-1$ since it is odd and does not divide $2^{2^j}-1$. Raising $2^{2^{j+1}}$ to the exponent $(p-1)/2^{j+1}$ preserves that first order by the binomial theorem. Hence $p^2$ does not divide $2^{p-1}-1$. The orders distinguish the primes for different $j$, giving infinitely many non-Wieferich primes to base two under the same inputs.

For earlier results with different inputs see [Simple prime divisors of power sums, binary recurrences and consecutive products](https://hexagonmath.org/2612.03045v2), Theorems A and B, and the [companion Lean development](https://github.com/sapinedamo/fermat-powerful-lean/tree/c5134e25f55f7126758e1202abe565fbb38c3ac3). These references do not certify the full R18 manuscript.

## Related results in the manuscript

These estimates and extensions have their own proofs. They are useful even while the two minimal cases remain open.

| R18 result | Scope and inputs |
| --- | --- |
| **Variable gap** · Theorem 34.5, p. 139 | Under Hypothesis 34.1, a cube-full $X$ and powerful $B$ with positive distance $K$ satisfy $\max(X,B)<2^{81}K^{32.12}$, even with a common factor. |
| **Powerful progressions** · Theorems 34.9 and 34.10, pp. 145–146 | Under Hypothesis 34.1 and the indicated finite checks, if $x-d,x,x+d$ are powerful and $x>d>0$, then $x<2^{34}d^{12.409}$ and $d\ge6$. The excluded steps include $2^i$ for $0\le i\le13$ and $3^i$ for $0\le i\le12$. |
| **Orders in the step** · Theorem 50.3, p. 228 | Under the cyclic comparison and local and finite arguments, suppose $x,d$ are coprime, $x>d>0$, the endpoints are powerful and every prime at least five dividing $x$ occurs at least three times. Some prime $p\ge5$ has $1\le v_p(d)\le5$ and $p$ does not divide $v_p(d)$. |
| **Spacing with common factors** · Theorem 105.4, p. 439 | For distinct inputs with maximum $M$, the distance exceeds $M^{1/17}$ for a fourth-full and a sixth-full input, and $M^{1/14}$ for two fifth-full inputs. This uses the rational comparison, local estimates and finite tests in Section 105. The difference need not be powerful. |
| **Small exceptional orders** · Theorems 46.1 and 56.5, pp. 212 and 271 | Let $B_6$ consist of integers for which every prime exponent $e>0$ is at least six or is divisible by its prime. The first theorem excludes consecutive members under its cyclic inputs. The second uses the rational comparison to force a simple prime in each positive sum and difference of coprime members. |
| **Finiteness with exceptional primes** · Theorem Y, p. 13 | Under the stated rational comparison and local rules, for three distinct rational markings over the chosen field, the draft gives finiteness over the rationals and imaginary quadratic fields when $1/k+1/\ell<1/2$, even with a fixed finite set of exceptional finite places. This result concerns finiteness for a fixed model. |

The class $B_6$ includes integers dividing their arithmetic derivative. Indeed, $N'/N$ is the sum of $v_p(N)/p$ over its prime divisors. Each denominator is a separate prime, so the sum is integral exactly when every prime divides its own exponent. For instance $2^2\cdot3^3=108$ qualifies, even though its least prime order is two. This illustrates why the manuscript states the exponent conditions explicitly.

[Back to the README](../README.md#powerful-numbers-and-consecutive-integers)
