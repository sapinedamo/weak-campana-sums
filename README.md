# Weak Campana sums and powerful neighbours

[![Revision 18 signature tower and status of all three cases under averaged reflection](docs/campana-signature-status-r18.png)](paper/Campana_Map_R18.pdf)

**Revision 18 · 22 December 2026 · Santiago Pineda Montoya**

[Manuscript](paper/Weak_Campana_Sums_R18.pdf) · [LaTeX](paper/Weak_Campana_Sums_R18.tex) · [Three-page map](paper/Campana_Map_R18.pdf) · [Map source](paper/Campana_Map_R18.tex) · [Interval table](data/intervals_R18.csv) · [Guide to the proofs](new18/audit/README.md) · [Proof index](new18/audit/results.tsv)

## What is settled under S?

**(2,4,7) is excluded in all placements. The signatures (2,4,6) and (2,5,5) remain open.** R18 takes the cited OpenAI results and averaged reflection S as working inputs. The local arguments and finite searches in this research draft remain subject to independent review. The [dependency table](#what-the-comparison-hypotheses-mean) identifies which results are used.

A weak sum is a triple of pairwise coprime positive integers, one the sum of the other two. A number is *k-full* if each positive prime order is at least k. The unit is allowed. Write A and C for the k-full and ℓ-full entries in (2,k,ℓ). The remaining entry J must be powerful, meaning 2-full. For a sum, the first letter identifies the larger input. For a difference, it is the minuend. At equal thresholds take A > C.

| Signature | R17 with S | R18 with S | Remaining question |
| --- | --- | --- | --- |
| (2,4,7) | Excluded | **Excluded** | Independently check the comparison arguments and the exhaustive search. |
| (2,4,6) | C−A in [86,108.861). Sum below 128. | C−A in **[87,106)**. Sum below **127.48**. A−C below **144.315**. | Find or exclude a compatible partner in each of five remaining branches. |
| (2,5,5) | Below 149.218, or 148.263 if 5 divides J | Below **149.212**, or **148.242** if 5 divides J | Resolve the sums and the differences with A > 6C. |

## Interval comparison for every iteration

The height is $h=\log_2\max(A,C)$, $m=v_2(A)$ and $n=v_2(C)$. At (2,5,5), the rows with r concern a short difference $A\le6C$, where $r$ is the number of primes $p$ with $v_p(AC)\ge6$. The final row includes every sum and the longer differences. The ranges are necessary conditions. An empty set denotes exclusion under the assumptions of its column. The left endpoint is included and the right endpoint is strict. Bold entries changed in R18.

### With averaged reflection S

<!-- with-S -->

| Signature | Case | R14 | R15 | R16 | R17 | R18 |
| --- | --- | --- | --- | --- | --- | --- |
| (2,4,6) | C−A, m=0 | [86,109.50) | [86,109.50) | [86,109.50) | [86,108.861) | **[87,106)** |
| (2,4,6) | C+A, m=0 | ∅ | ∅ | ∅ | ∅ | ∅ |
| (2,4,6) | C+A, m=5 | ∅ | ∅ | ∅ | ∅ | ∅ |
| (2,4,6) | A+C, n=0 | [83,128.55) | [83,128) | [83,128) | [83,128) | **[83,127.48)** |
| (2,4,6) | A−C, n=0 | [83,144.35) | [83,144.35) | [83,144.35) | [83,144.35) | **[83,144.315)** |
| (2,4,6) | A+C, n=7 | [83,109.12) | [83,109.12) | [83,109.12) | ∅ | ∅ |
| (2,4,6) | A−C, n=7 | [83,121.54) | [83,121.54) | [83,121.54) | [83,121.54) | **[83,121)** |
| (2,4,7) | A+C | [85,121) | [85,119) | ∅ | ∅ | ∅ |
| (2,4,7) | A−C | [85,129.125) | [85,128) | [96.550,127.5) | ∅ | ∅ |
| (2,5,5) | A−C, r=1 | ∅ | ∅ | ∅ | ∅ | ∅ |
| (2,5,5) | A−C, r=2 | ∅ | ∅ | ∅ | ∅ | ∅ |
| (2,5,5) | A−C, r=3 | ∅ | ∅ | ∅ | ∅ | ∅ |
| (2,5,5) | A−C, r=4 | ∅ | ∅ | ∅ | ∅ | ∅ |
| (2,5,5) | Other cases, including sums | [87,149.225) | [87,149.223) | [87,149.223) | [87,149.218) | **[87,149.212)** |

<!-- end-with-S -->

### Without averaged reflection S

<!-- without-S -->

| Signature | Case | R14 | R15 | R16 | R17 | R18 |
| --- | --- | --- | --- | --- | --- | --- |
| (2,4,6) | C−A, m=0 | [86,109.50) | [86,109.50) | [86,109.50) | [86,108.861) | **[86,106)** |
| (2,4,6) | C+A, m=0 | [86,115.290) | [86,115.290) | [86,115.290) | [86,115.290) | [86,115.290) |
| (2,4,6) | C+A, m=5 | [86,98.125) | [86,98.125) | [86,98.125) | [86,98.125) | [86,98.125) |
| (2,4,6) | A+C, n=0 | [83,141.22) | [83,141.22) | [83,141.22) | [83,141.22) | [83,141.22) |
| (2,4,6) | A−C, n=0 | [83,144.35) | [83,144.35) | [83,144.35) | [83,144.35) | **[83,144.315)** |
| (2,4,6) | A+C, n=7 | [83,121.65) | [83,121.65) | [83,121.65) | [83,121.65) | [83,121.65) |
| (2,4,6) | A−C, n=7 | [83,121.54) | [83,121.54) | [83,121.54) | [83,121.54) | **[83,121)** |
| (2,4,7) | A+C | [85,129.125) | [85,128) | [94.137,127.5) | [94.137,127.5) | [94.137,127.5) |
| (2,4,7) | A−C | [85,129.125) | [85,128) | [96.550,127.5) | ∅ | ∅ |
| (2,5,5) | A−C, r=1 | [90,106) | [90,106) | [90,105) | [90,105) | [90,105) |
| (2,5,5) | A−C, r=2 | [90,105) | [90,105) | [90,103) | [90,103) | [90,103) |
| (2,5,5) | A−C, r=3 | [90,103) | [90,103) | ∅ | ∅ | ∅ |
| (2,5,5) | A−C, r=4 | [90,100) | ∅ | ∅ | ∅ | ∅ |
| (2,5,5) | Other cases, including sums | [87,149.298) | [87,149.296) | [87,149.296) | [87,149.296) | [87,149.296) |

<!-- end-without-S -->

Page 2 of the manuscript lists both R18 columns. Page 3 displays the signature tower. The [map](paper/Campana_Map_R18.pdf) puts the tower first, the two sets of assumptions on page 2 and a comparison of the remaining intervals on page 3. Teal identifies exclusions using S. The earlier relative route to (2,5,7) also remains available.

## What remains at (2,4,6)

The five rows distinguish the orientation and dyadic orders. The [projection for A > C](new18/odd/section.tex) combines four comparisons. The [opposite orientation](new18/reverse/section.tex) splits the ratio interval separately for each C. The limits are strict.

| J | (m,n) | R17 count of C | R18 count of C | Removed | R18 h | R18 upper limit on log₂ C |
| --- | --- | ---: | ---: | ---: | --- | ---: |
| C−A | (0,0) | 165,738 | 126,178 | 39,560 | [87,106) | 106 |
| A+C | (0,0) | 744,892 | 645,896 | 98,996 | [83,127.48) | 117.50 |
| A−C | (0,0) | 6,889,490 | 6,458,261 | 431,229 | [83,144.315) | 137.872 |
| A−C | (5,0) | 298,686 | 270,354 | 28,332 | [83,114) | 110.906 |
| A−C | (0,7) | 253,390 | 232,474 | 20,916 | [83,121) | 113.917 |
| **Sum of row counts** | | **8,352,196** | **7,733,163** | **619,033** | | |

A value of C may appear in several rows. These counts are upper bounds within each row. Each entry still needs a compatible coprime partner. For C−A, the projection removes 8,063 inputs. The lower and forced fourth-power checks together remove another 6,723 distinct inputs. The last 24,774 removals cover every remaining C at height at least 106. Among the 126,178 remaining inputs, 80,681 are squares.

### R18 search evidence

| Branch and domain | Processor | Positions before internal filters | Primitive powerful |
| --- | --- | ---: | ---: |
| [C−A, 86 ≤ c < 87](new18/reverse/README.md) | CPU | 17,430,284,156 | 0 |
| [C−A, forced fourth powers](new18/reverse/README.md) | CPU | 10,864,827,731 | 0 |
| [C−A, square A, 106 ≤ c < 108.861](new18/reverse/README.md) | CPU | 491,927,633,238 | 0 |
| [C−A, nonsquare A, same heights](new18/gpu/README.md) | CUDA | 933,374,308,366 | 0 |
| [A+C, odd upper band](new18/odd/README.md) | CPU | 7,583,341,187 | 0 |
| [A−C, m = 5 and a ≥ 114](new18/direct/README.md) | CUDA | 89,100,195,991 | 0 |
| [A−C, n = 7 and a ≥ 121](new18/direct/README.md) | CUDA | 96,794,815,839 | 0 |

The two CUDA jobs processed **1,119,269,320,196 positions**, excluding controls. For nonsquare A, 6,333 powerful differences survived. Independent factorization and gcd checks showed that all were nonprimitive. For the two even-input rows, 68,726 device returns led to zero powerful differences. All ordered input digests were reproduced on the CPU. These figures measure the indicated search domains. They do not estimate the probability of a solution in a remaining interval.

## What remains at (2,5,5)

At height at least 144.06, J is an odd square with squarefree root. Write A = Xu⁵ and C = Yv⁵, retaining the full contribution of 5 and all orders at least six in X,Y. A second Witt digit strengthens the reciprocal inequality to give log₂(A/C) > 16.217. Nine local profiles refine the [ordered exceptional pairs](new18/five/refined.csv.gz). Signed square tests then exclude the top product ranges. The [remaining pairs](new18/five/remaining.csv.gz) still require compatible squarefree multipliers u,v.

| Even input | R17 ordered pairs | R18 after inequalities | R18 after search | Coefficient pairs | Necessary product bound |
| --- | ---: | ---: | ---: | ---: | --- |
| C | 3,866 | 2,964 | 2,750 | 2,229 | $XY<2^{63}$ |
| A | 658 | 489 | 440 | 393 | $XY<2^{52}$ |

The signed searches processed **26,020,566,520,877** values. The final integer square test rejected the one surviving value. Altogether the ordered list fell from **4,524 to 3,190** entries.

When 5 divides J in this height range, at most **276** coefficient pairs remain for even C and **49** for even A by the fifth-power residue classes modulo 25.

[Corollary 171.6](new18/five/section.tex) restricts the joint branch $3\mid A$ and $5\mid J$ from 144.06 bits. Either $Y=1$ or $X=1$ and $Y=7^e$ for $6\le e\le9$. For even A the latter requires $e=6$. If $2\mid A$ and $3^6\mid A$ as well, only three values of X remain with Y = 1.

$$
X \in \{3^7\cdot 11^6,\ 3^8\cdot13^6,\ 3^7\cdot23^6\}.
$$

The [branch check](new18/five/branch.log) records the residue and height restrictions. These are three exceptional factors, each admitting a range of multipliers.

Reducing the exceptional exponents modulo five can identify several ordered pairs. The two columns therefore count different objects. The [proof and numerical certificates](new18/five/README.md) apply to both signs. Below 144.06 bits the high-height restrictions on the exceptional factors need not hold.

## Scope of the averaged rule

R18 **accepts S** on the stated data. Theorem 148.3 derives it from the filtered volume theorem, local estimates and null-profile results cited there. The derivation uses one common real metric and a common order profile. For a constant nonrational mark P the reflected term is

$$
D_{\mathrm{av}}(a)=\left(1-2\frac{r_1(\mathbb Q(P))}{[\mathbb Q(P):\mathbb Q]}\right)D_+(a).
$$

### What the comparison hypotheses mean

The main external source is OpenAI, [*Absolute spectral height inequalities on the projective line*](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/paper.pdf), 14 December 2026, pinned revision `d8a83e95f2`. The following distinctions are important.

| Input | Exact source or role | Status in the R18 proof framework |
| --- | --- | --- |
| Ordinary absolute spectral-height comparison | OpenAI Theorems 2.1 and 3.3 (nonrational marks for unrestricted weights); the rational Gaussian/dihedral specializations in R17, including the comparison in the fourfold and dihedral sections | Accepted external theorems; verify their application to each fibre |
| Averaged reflection S | R17 Theorem 148.3 and Corollary 148.4, using OpenAI Theorem 8.4, (6.3), Lemmas 6.18, 9.2, 9.6 and 3.2, together with Davenport's 1937 Möbius estimate | Derived in the manuscript for its stated data; accepted as a working input, not a separate conjecture |
| Local gain estimates | Contact depths, derivative valuations, flag admissibility, exceptional primes (especially 2 and 3), nonrationality of the marks, and explicit Gaussian/dihedral profiles | Mathematical lemmas and specializations in this manuscript; external comparison results do not automatically certify them |
| Finite exhaustion | Directed rounding, candidate-domain completeness, exact arithmetic and the CPU/CUDA searches and controls | Recorded computational evidence; a full independent reproduction is distinct from checking hashes and controls |
| Relative comparison | OpenAI Theorem 10.2 specialized over the real quadratic field of discriminant 5 | Separate input for the relative route to (2,5,6) and its consequences, not an additional input to the (2,4,7) rational route |

In particular, the (2,4,7) difference theorem (163.3) does not use S; the sum theorem (156.1) does, and their combination is Corollary 163.4. No separate unproved global conjecture is explicitly invoked in that rational route beyond accepting the cited comparisons. Independent review of the deduction of S, applicability, local arguments and finite exhaustion is pending. The [statement matrix](new18/audit/matrix.tsv) records dependencies and proof locations. The source parser checks document structure only. The historical R17 PDF and tag retain their original wording.

## The R17 exclusion at (2,4,7)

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

## Reproduce the evidence

~~~bash
git clone --branch R18 https://github.com/sapinedamo/weak-campana-sums.git
cd weak-campana-sums
bash verify18.sh extended
~~~

Use a little-endian 64-bit host with Python 3.12, NumPy, SymPy, GNU C++17, OpenMP, GMP with its C++ interface and OpenSSL development files. Leave assertions enabled. The script sets single-threaded BLAS. Some checks require several minutes.

| Command | Coverage |
| --- | --- |
| `bash verify18.sh` | Validate the manifest, past evidence, CUDA transcripts, R18 numerical records, proof index, map and interval tables. |
| `bash verify18.sh domains` | Reconstruct the R18 domains, comparison meshes, input digests and projections. |
| `bash verify18.sh extended` | Run both R18 checks. |
| `bash verify.sh integrity` | Check the SHA-256 manifest. |
| `bash verify17.sh` | Check the snapshot, prior records, R17 transcripts, interval tables, proof index, factor lists and arithmetic controls. |
| `bash verify17.sh domains` | Reconstruct the difference packets twice, compare CPU kernel controls, rebuild the upper-band domain and repeat the independent checks described in the script. |
| `bash verify17.sh extended` | Run both the record checks and the domain checks. |
| `bash verify.sh rebuild` | Rebuild the R15 projections and input domains. |
| `bash verify16.sh extended` | Include the additional R16 pure and upper-end checks. |

For full replays see the component guides for [even differences](new18/direct/README.md), [odd sums and projections](new18/odd/README.md), [larger six-full inputs](new18/reverse/README.md), [nonsquare GPU inputs](new18/gpu/README.md) and [five-full entries](new18/five/README.md). Record verification uses the CPU. The two GPU searches used a GeForce RTX 3050 Laptop GPU with 6 GB, Windows x64, Python 3.14 and CUDA 12 NVRTC. The nonsquare job also uses the external PrimeLabCUDA2 package, version 2.0.0. Full replays of the long searches are separate.

From the paper directory, run pdfLaTeX on each R18 source with Latin Modern and TikZ. Repeat until references stabilize. The source fragments under `new18` are embedded in the flat paper. Run `python3 scripts/intervals18.py` to reconcile both sources with the interval tables and plots. Its `--emit` option writes the CSV and both README tables.

### Earlier revisions

[R17 evidence and comparison assumptions](docs/R17.md) · [R16 evidence](docs/R16.md) · [R15 snapshot](https://github.com/sapinedamo/weak-campana-sums/tree/2681e60268c149de70bcd6cb822292d94b751ea0) · [R14 notes](docs/R14.md) · [Git history](https://github.com/sapinedamo/weak-campana-sums/commits/main/)

The manuscript is cumulative. Earlier sections retain the bounds and assumptions at each stage. For the current conclusions start with pages 2–3 and Section 172.
