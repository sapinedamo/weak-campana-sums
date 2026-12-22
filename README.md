# Weak Campana sums and powerful neighbours

[![Revision 17 signature tower and status of all three cases under averaged reflection](docs/campana-signature-status-r17.png)](paper/Campana_Map_R17.pdf)

**Revision 17 · 22 December 2026 · Santiago Pineda Montoya**

[Manuscript](paper/Weak_Campana_Sums_R17.pdf) · [LaTeX](paper/Weak_Campana_Sums_R17.tex) · [Three-page map](paper/Campana_Map_R17.pdf) · [Map source](paper/Campana_Map_R17.tex) · [Interval table](data/intervals_R17.csv) · [Guide to the proofs](new17/audit/README.md) · [Proof index](new17/audit/results.tsv)

## What is settled under S?

**The signature (2,4,7) is closed in the R17 proof framework**, in every placement in the standard integral model. The difference uses the ordinary absolute spectral-height comparison; the sum also uses averaged reflection S, derived in Theorem 148.3 from the cited OpenAI results. We accept those external theorems and S as working inputs. The manuscript's specializations, local estimates and finite-search completeness still require independent mathematical and computational review. The signatures (2,4,6) and (2,5,5) remain open in the same framework.

A weak sum is a triple of pairwise coprime positive integers, one the sum of the other two. A number is *k-full* if each positive prime order is at least k. The unit is allowed. Write A and C for the k-full and ℓ-full entries in (2,k,ℓ). The remaining entry J must be powerful, meaning 2-full. For a sum, the first letter identifies the larger input. For a difference, it is the minuend. At equal thresholds take A > C.

| Signature | R16 with S | R17 with S | Remaining question |
| --- | --- | --- | --- |
| (2,4,7) | 43,796 possible C for A−C | **Excluded** | Independently review the comparison inputs and reproduce the computations. |
| (2,4,6) | C−A below 109.50 bits. Even-input sums possible for A > C. | C−A below **108.861** bits. A sum requires **A > C and both inputs odd**. | Test the odd sum and both orientations of the difference. |
| (2,5,5) | Below 149.223 bits, below 148.389 when 5 divides J | Below **149.218** bits, below **148.263** when 5 divides J | Resolve all remaining sums and the differences with A > 6C. |

## Interval comparison for every iteration

The height is $h=\log_2\max(A,C)$, $m=v_2(A)$ and $n=v_2(C)$. At (2,5,5), the rows with r concern a short difference $A\le6C$, where $r$ is the number of primes $p$ with $v_p(AC)\ge6$. The final row includes every sum and the longer differences. The ranges are necessary conditions. An empty set denotes exclusion under the assumptions of its column. The left endpoint is included and the right endpoint is strict. Bold entries changed in R17.

### With averaged reflection S

<!-- with-S -->

| Signature | Case | R14 | R15 | R16 | R17 |
| --- | --- | --- | --- | --- | --- |
| (2,4,6) | C−A, m=0 | [86,109.50) | [86,109.50) | [86,109.50) | **[86,108.861)** |
| (2,4,6) | C+A, m=0 | ∅ | ∅ | ∅ | ∅ |
| (2,4,6) | C+A, m=5 | ∅ | ∅ | ∅ | ∅ |
| (2,4,6) | A+C, n=0 | [83,128.55) | [83,128) | [83,128) | [83,128) |
| (2,4,6) | A−C, n=0 | [83,144.35) | [83,144.35) | [83,144.35) | [83,144.35) |
| (2,4,6) | A+C, n=7 | [83,109.12) | [83,109.12) | [83,109.12) | **∅** |
| (2,4,6) | A−C, n=7 | [83,121.54) | [83,121.54) | [83,121.54) | [83,121.54) |
| (2,4,7) | A+C | [85,121) | [85,119) | ∅ | ∅ |
| (2,4,7) | A−C | [85,129.125) | [85,128) | [96.550,127.5) | **∅** |
| (2,5,5) | A−C, r=1 | ∅ | ∅ | ∅ | ∅ |
| (2,5,5) | A−C, r=2 | ∅ | ∅ | ∅ | ∅ |
| (2,5,5) | A−C, r=3 | ∅ | ∅ | ∅ | ∅ |
| (2,5,5) | A−C, r=4 | ∅ | ∅ | ∅ | ∅ |
| (2,5,5) | Other cases, including sums | [87,149.225) | [87,149.223) | [87,149.223) | **[87,149.218)** |

<!-- end-with-S -->

### Without averaged reflection S

<!-- without-S -->

| Signature | Case | R14 | R15 | R16 | R17 |
| --- | --- | --- | --- | --- | --- |
| (2,4,6) | C−A, m=0 | [86,109.50) | [86,109.50) | [86,109.50) | **[86,108.861)** |
| (2,4,6) | C+A, m=0 | [86,115.290) | [86,115.290) | [86,115.290) | [86,115.290) |
| (2,4,6) | C+A, m=5 | [86,98.125) | [86,98.125) | [86,98.125) | [86,98.125) |
| (2,4,6) | A+C, n=0 | [83,141.22) | [83,141.22) | [83,141.22) | [83,141.22) |
| (2,4,6) | A−C, n=0 | [83,144.35) | [83,144.35) | [83,144.35) | [83,144.35) |
| (2,4,6) | A+C, n=7 | [83,121.65) | [83,121.65) | [83,121.65) | [83,121.65) |
| (2,4,6) | A−C, n=7 | [83,121.54) | [83,121.54) | [83,121.54) | [83,121.54) |
| (2,4,7) | A+C | [85,129.125) | [85,128) | [94.137,127.5) | [94.137,127.5) |
| (2,4,7) | A−C | [85,129.125) | [85,128) | [96.550,127.5) | **∅** |
| (2,5,5) | A−C, r=1 | [90,106) | [90,106) | [90,105) | [90,105) |
| (2,5,5) | A−C, r=2 | [90,105) | [90,105) | [90,103) | [90,103) |
| (2,5,5) | A−C, r=3 | [90,103) | [90,103) | ∅ | ∅ |
| (2,5,5) | A−C, r=4 | [90,100) | ∅ | ∅ | ∅ |
| (2,5,5) | Other cases, including sums | [87,149.298) | [87,149.296) | [87,149.296) | [87,149.296) |

<!-- end-without-S -->

Page 2 of the manuscript lists both R17 columns. Page 3 displays the signature tower. The [map](paper/Campana_Map_R17.pdf) puts the tower first, the two sets of assumptions on page 2 and a comparison of the remaining intervals on page 3. Teal identifies exclusions using S. The earlier relative route to (2,5,7) also remains available.

## Scope of the averaged rule

R17 **uses S as an established working input**, not as an additional open conjecture. Theorem 148.3 derives it from the filtered volume theorem, local estimates and null-profile results cited there. The derivation uses one common real metric and a common order profile. For a constant nonrational mark P the reflected term is

$$
D_{\mathrm{av}}(a)=\left(1-2\frac{r_1(\mathbb Q(P))}{[\mathbb Q(P):\mathbb Q]}\right)D_+(a).
$$

### What the comparison hypotheses mean

The main external source is OpenAI, [*Absolute spectral height inequalities on the projective line*](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/paper.pdf), 14 December 2026, pinned revision `d8a83e95f2`. The following distinctions are important.

| Input | Exact source or role | Status in the R17 proof framework |
| --- | --- | --- |
| Ordinary absolute spectral-height comparison | OpenAI Theorems 2.1 and 3.3 (nonrational marks for unrestricted weights); the rational Gaussian/dihedral specializations in R17, including the comparison in the fourfold and dihedral sections | Accepted external theorems; verify their application to each fibre |
| Averaged reflection S | R17 Theorem 148.3 and Corollary 148.4, using OpenAI Theorem 8.4, (6.3), Lemmas 6.18, 9.2, 9.6 and 3.2, together with Davenport's 1937 Möbius estimate | Derived in the manuscript for its stated data; accepted as a working input, not a separate conjecture |
| Local gain estimates | Contact depths, derivative valuations, flag admissibility, exceptional primes (especially 2 and 3), nonrationality of the marks, and explicit Gaussian/dihedral profiles | Mathematical lemmas and specializations in this manuscript; external comparison results do not automatically certify them |
| Finite exhaustion | Directed rounding, candidate-domain completeness, exact arithmetic and the CPU/CUDA searches and controls | Recorded computational evidence; a full independent reproduction is distinct from checking hashes and controls |
| Relative comparison | OpenAI Theorem 10.2 specialized over the real quadratic field of discriminant 5 | Separate input for the relative route to (2,5,6) and its consequences, not an additional input to the (2,4,7) rational route |

In particular, the (2,4,7) difference theorem (163.3) does not use S; the sum theorem (156.1) does, and their combination is Corollary 163.4. No separate unproved global conjecture is explicitly invoked in that rational route beyond accepting the cited comparisons. This is a dependency clarification, not a complete proof audit: the external results, the deduction of S, their applicability, the local arguments and the finite exhaustion still need independent review. The [statement matrix](new17/audit/matrix.tsv) records dependencies and proof locations. The source parser checks document structure only. The historical R17 PDF and tag retain their original wording.

## Why the difference at (2,4,7) changes

The relevant dihedral fibres have no real lines for this difference. The inverse Gaussian test already uses all eight real lines. The reflected rule therefore gives no additional saving here. The calculation instead uses the smaller input C to restrict its possible fourth-full partners.

1. The [analytic refinement at three](new17/seven/README.md) reduces the R16 list of 43,796 possible C to 43,465 and forces a fourth power on 64 additional inputs. These are necessary input conditions.
2. The [device search](new17/lower/README.md) starts from a larger R15 list with the endpoint cuts, independently of this new refinement. It tests 4,903,870 progressions in 66 groups. A second construction reproduces all 66 input digests.
3. The host checks each returned position with exact arithmetic. Coprimality is essential. The [separate CPU calculation](new17/nonprimitive/README.md) reconstructs the nonprimitive powerful differences in the pure family.

For instance, $x=746545865$ and $y=57613$ yield $x^4-y^7=2^2\cdot3^3\cdot103^2\cdot229^2\cdot3389^7$. The gcd of $x^4$ and $y^7$ is $3389^7$. Dividing it out leaves order one at 3389 in the first input.

Write $A=Wx^4$ and $C=wy^7$. The position count precedes the additional device tests. Control positions are excluded.

| Family | Groups | Positions | Returned | Powerful | Primitive |
| --- | ---: | ---: | ---: | ---: | ---: |
| W > 1 | 18 | 46,981,398,312 | 20,480 | 15 | 0 |
| W = 1 and w > 1 | 22 | 270,537,328,701 | 97,293 | 47 | 0 |
| W = w = 1 | 26 | 2,980,192,233,663 | 886,955 | 20 | 0 |
| **Total** | 66 | 3,297,710,960,676 | 1,004,728 | 82 | 0 |

The [original device hashes](new17/device_hashes.py) check the three CUDA transcripts after restoring Windows line endings. The [packet ledger](data/search_247_R17.csv) records the two pure queues and hashes. The [device transcripts](new17/lower) include the two direct controls and the mask controls. A [sequential CPU translation](new17/seven/partner-audit.md) checks the generated kernels on constructed examples.

Without S, [44,094 possible C](data/Campana_247_R17.csv) remain for the **sum** alone. Of these, 23,079 require W = 1. The two sum columns encode the ordinary and reflected flags. A value of 0 excludes an input, 1 requires a fourth power and 2 retains the broader fourth-full case. See the [counts by bit](data/strata_R17.csv).

Raising either threshold preserves an exclusion. Under these assumptions (2,k,ℓ) is excluded whenever k ≥ 4 and ℓ ≥ 7. Consequently at (2,4,6) an odd prime must have order exactly six in C. At (2,5,5) each input must have an order of five or six. The stronger requirement of order five on each input uses the separate relative result at (2,5,6).

## What remains at (2,4,6)

For a larger fourth-full term the [even-input sum searches](new17/six/README.md) cover both dyadic possibilities under S. The difference retains $(m,n)=(0,0),(5,0),(0,7)$.

| Sum A+C | Initial positions | Tested after filters | Powerful | Primitive |
| --- | ---: | ---: | ---: | ---: |
| m = 5 | 3,750,179,236 | 1,374,882,465 | 2 | 0 |
| n = 7 and h ≥ 106 | 28,278,744,823 | 8,249,682,854 | 0 | 0 |
| n = 7 and h < 106 | 250,279,210,803 | 72,319,163,708 | 0 | 0 |

For C > A the reflected sum is excluded. The difference admits two separate reductions without S.

- If C is a square and A a fourth power, the factorization $N^2-x^4=(N-x^2)(N+x^2)$ leads to a lift and continued-fraction search. Among 419,367 odd cube-full inputs, 420,254 pairs pass the left-factor test and none pass both. The [independent checks](new17/paired/audit.md) include 1,184 exact comparisons of accepted-base lists.
- Throughout $108.861\le h<109.50$, the earlier shape theorem forces $C=y^6$. The [other squares](new17/paired/squares-audit.md) give 250,851,837,672 pairs before prime masks. The [nonsquare search](new17/top/README.md) gives 327,541,739,385 positions with 6,745 values of y. Neither yields a primitive pair.

The [first count](new17/six/post_counts.log) and the [independent count](new17/six/post_audit_cases.log) give the following upper bounds on distinct C in each row after the order-six test and the final height cuts. The same C may occur in multiple rows. A count of C does not count solutions or compatible partners.

| Orientation | Dyadic orders (m,n) | Possible C | Among them, square C |
| --- | --- | ---: | ---: |
| A−C | (0,0) | 6,889,490 | 4,420,012 |
| A+C | (0,0) | 744,892 | 183,597 |
| A−C | (5,0) | 298,686 | 182,894 |
| A−C | (0,7) | 253,390 | 0 |
| C−A | (0,0) | 165,738 | 112,005 |

In the last row the square entries require A to be different from a fourth power. For $106\le h<108.861$ the additional shape calculation forces $C=y^6$ with y squarefree and coprime to six, leaving 24,774 possible C in that band. Two ratio searches cover 18,712,447,285 positions and force **4A < C** there without S. This restriction on fourth powers applies only when C is larger.

## What remains at (2,5,5)

At $h\ge144.06$ the earlier comparisons imply that J is an odd square with squarefree root. Write $A=Xu^5$ and $C=Yv^5$, retaining the full contribution of 5 and of orders at least six in X,Y. Reducing exponents modulo five gives the coefficient pairs. The two counts measure different sets because several full factors may give the same coefficient.

| Even input | R16 coefficient pairs | R17 before search | R17 after search | Remaining full pairs | Necessary product bound |
| --- | ---: | ---: | ---: | ---: | --- |
| C | 20,230 | 16,920 | 2,844 | 3,866 | XY < 2⁶⁴ |
| A | 5,447 | 1,722 | 551 | 658 | XY < 2⁵⁴ |

The [signed square sieve](new17/large/README.md) covers 204,391,873,736,951 positions in the tested ranges of the two parities. The final integer test checks 17 values and finds zero squares. The [remaining list](new17/large/remaining.csv.gz) still needs the multipliers u and v. The argument also leaves the lower heights in the table open.

## Reproduce the evidence

~~~bash
git clone --branch R17 https://github.com/sapinedamo/weak-campana-sums.git
cd weak-campana-sums
bash verify17.sh extended
~~~

Use a little-endian 64-bit host with Python 3.12, NumPy, SymPy, GNU C++17, OpenMP, GMP with its C++ interface and OpenSSL development files. Leave assertions enabled. The script sets single-threaded BLAS. Some checks require several minutes.

| Command | Coverage |
| --- | --- |
| `bash verify.sh integrity` | Check the SHA-256 manifest. |
| `bash verify17.sh` | Check the snapshot, prior records, R17 transcripts, interval tables, proof index, factor lists and arithmetic controls. |
| `bash verify17.sh domains` | Reconstruct the difference packets twice, compare CPU kernel controls, rebuild the upper-band domain and repeat the independent checks described in the script. |
| `bash verify17.sh extended` | Run both the record checks and the domain checks. |
| `bash verify.sh rebuild` | Rebuild the R15 projections and input domains. |
| `bash verify16.sh extended` | Include the additional R16 pure and upper-end checks. |

The record checks do not rerun every search. Follow the separate instructions for [CPU at six](new17/six/README.md), [paired factors](new17/paired/README.md), [CUDA at six](new17/top/README.md), [CUDA at seven](new17/lower/README.md), [CPU controls at seven](new17/seven/README.md) and [the fifth-order signed search](new17/large/README.md). Both new CUDA searches use an NVIDIA GeForce RTX 3050 6 GB Laptop GPU. A full device replay requires Windows x64, CUDA 12 NVRTC and the external PrimeLabCUDA2 version 2.0.0 package. The CPU checks of the supplied results require no GPU.

From `paper/`, compile the two standalone R17 sources using pdfLaTeX with Latin Modern, TikZ and the packages in their preambles. Repeat until the references stabilize. The source fragments in `new17` are embedded in the full paper. Run `python3 scripts/intervals17.py` to check both R17 sources against the tables. Its `--emit` option updates the CSV and both README tables.

### Earlier revisions

[R16 evidence and changes](docs/R16.md) · [R15 README and snapshot](https://github.com/sapinedamo/weak-campana-sums/tree/2681e60268c149de70bcd6cb822292d94b751ea0) · [R14 notes](docs/R14.md) · [Git history](https://github.com/sapinedamo/weak-campana-sums/commits/main/)

R17 integrates the R16 mathematics into the manuscript. The earlier sections record intermediate bounds and their assumptions. For the current conclusions use the front table and the section *Remaining cases in R17*. Older historical references to independent supplements describe their original archives.
