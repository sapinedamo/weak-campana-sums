# Weak Campana sums and powerful neighbours

**R15 · 21 December 2026 · Research manuscript · Santiago Pineda Montoya**

[![R15 Campana signature status map showing known examples, comparison-dependent exclusions, and height bounds for the three open signatures](docs/campana-signature-status-r15.png)](paper/Campana_Map_R15.pdf)

[Paper](paper/Weak_Campana_Sums_R15.pdf) · [Map](paper/Campana_Map_R15.pdf) · [Candidates CSV](data/Campana_247_R15.csv) · [Counts by bit](data/strata.csv) · [Proof index](new15/audit/coverage.md) · [R14 notes](docs/R14.md)

**Three signatures remain open at R15.** The yellow cells mark (2,4,6), (2,4,7) and (2,5,5). Page 2 gives the interval table. Figure 32 is on page 599. Theorem 148.3 on page 583 states the averaged inequality. Corollary 150.5 on page 591 gives the smaller-input counts. Sections 147–153 develop the R15 arguments and summarize their dependencies. Results use the specified arithmetic comparisons, local estimates and finite checks. Independent review of the averaged reflection argument and its external inputs remains outstanding.

## Four questions at a glance

| Question | R14 | R15 | What remains |
| --- | --- | --- | --- |
| Averaged Rule S | Common filtration and a volume hypothesis for the presentations | Fixed auxiliary prime, symmetric local calculation and a deduction from ASH9 for the rational data | Review the application of ASH9 and its hypotheses. The conclusion averages over embeddings. |
| (2,4,7) | 103,728 smaller inputs, 850 multipliers | 77,318 smaller inputs, 428 multipliers. Both signs require 85 ≤ h < 128. The reflected sum requires h < 119. | Determine or exclude a fourth-full partner for each surviving row. |
| (2,4,6) | For A > C, m ≤ 11. The reflected sum with n = 0 had h < 128.55. | Orders 10 and 11 excluded. The reflected sum with n = 0 has h < 128 and c < 118.18. | Treat the odd case and remaining even orders in the intervals below. |
| (2,5,5) | Short differences allowed 1 ≤ r ≤ 4. Other cases had h < 149.298. | The r = 4 branch is excluded without S. Other cases have h < 149.296, or h < 149.223 with S. | Resolve r = 1, 2, 3 without S, and determine the bases for sums and larger ratios. |

## Interval comparison for every iteration

A positive integer is k-full if every positive prime order is at least k. The unit is allowed. For (2,k,ℓ), A is k-full, C is ℓ-full, gcd(A,C) = 1 and the positive sum or difference J is powerful. In a sum the larger input is written first. For equal thresholds choose A > C.

Use **h = log₂ max(A,C)**, **c = log₂ C**, **m = v₂(A)**, **n = v₂(C)** and **r = #{p with vₚ(AC) ≥ 6}**. Intervals include their left endpoint and exclude their right endpoint. ∅ records exclusion under that column's assumptions. The r rows concern A − C with A ≤ 6C. The last row covers every sum and differences with A > 6C.

| Signature | Case | R14 without S | R14 with S | R15 without S | R15 with S |
| --- | --- | ---: | ---: | ---: | ---: |
| (2,4,6) | C−A, m=0 | [86,109.50) | [86,109.50) | [86,109.50) | [86,109.50) |
| (2,4,6) | C+A, m=0 | [86,115.290) | ∅ | [86,115.290) | ∅ |
| (2,4,6) | C+A, m=5 | [86,98.125) | ∅ | [86,98.125) | ∅ |
| (2,4,6) | A+C, n=0 | [83,141.22) | [83,128.55) | [83,141.22) | **[83,128)** |
| (2,4,6) | A−C, n=0 | [83,144.35) | [83,144.35) | [83,144.35) | [83,144.35) |
| (2,4,6) | A+C, n=7 | [83,121.65) | [83,109.12) | [83,121.65) | [83,109.12) |
| (2,4,6) | A−C, n=7 | [83,121.54) | [83,121.54) | [83,121.54) | [83,121.54) |
| (2,4,7) | A+C | [85,129.125) | [85,121) | **[85,128)** | **[85,119)** |
| (2,4,7) | A−C | [85,129.125) | [85,129.125) | **[85,128)** | **[85,128)** |
| (2,5,5) | A−C, r=1 | [90,106) | ∅ | [90,106) | ∅ |
| (2,5,5) | A−C, r=2 | [90,105) | ∅ | [90,105) | ∅ |
| (2,5,5) | A−C, r=3 | [90,103) | ∅ | [90,103) | ∅ |
| (2,5,5) | A−C, r=4 | [90,100) | ∅ | **∅** | ∅ |
| (2,5,5) | Other cases, including sums | [87,149.298) | [87,149.225) | **[87,149.296)** | **[87,149.223)** |

Bold entries mark changes since R14. The [machine-readable comparison](data/intervals.csv) uses identical endpoints. The map omits the empty r = 4 bar while retaining the row on page 2. Bar width measures a height range in bits. It does not measure the number of pairs or the probability of finding a solution.

![R15 height ranges before and after averaged reflection](docs/intervals.png)

### Evolution of comparable upper bounds

| Case | R13 | R14 | R15 |
| --- | ---: | ---: | ---: |
| (2,4,6), C − A, m = 0 | 110.50 | 109.50 | 109.50 |
| (2,4,6), C + A, m = 5 | 102.486 | 98.125 | 98.125 |
| (2,4,6), A + C, n = 0, with S | 128.55 | 128.55 | **128** |
| (2,4,7), A − C, n = 0 | 129.32 | 129.125 | **128** |
| (2,4,7), A + C, n = 0 | 129.35 | 129.125 | **128** |
| (2,4,7), A + C, n = 0, with S | 121.41 | 121 | **119** |
| (2,5,5), other cases | 149.315 | 149.298 | **149.296** |

R13 grouped some cases differently. Its (2,4,6) bound for A + C covered all n. Its short-difference split at five used a ratio. R14 removed n = 7 at (2,4,7) for both signs without S.

## Averaged Rule S

For a fixed nonrational marked line P let d be the degree of its field of definition and r₁ the number of real embeddings. The reflected contribution is

$$D_{\mathrm{av}}(a)=\left(1-2\frac{r_1}{d}\right)D_+(a).$$

Here a denotes the profile. The proof uses rational flags, a common real determinant-one metric and a common order profile. For stable data it gives the global inequality in Section 148. For arbitrary finite-support nonnegative weights it uses the stated truncation and nonrationality of every marked line. A conclusion at each embedding would be stronger.

| Step | Argument | Source |
| --- | --- | --- |
| Local volumes | Integral offsets of any size in the symmetric power and one common evaluated line | [Local calculation](new15/local/section.tex) |
| Auxiliary field | Keep one auxiliary prime fixed. For every B > 0 the exterior cost is bounded by a constant times $(1+\log Y)^{-B}$. | [Carry bounds](new15/local/section.tex) |
| Volume and limit | Check finite admissibility, control the normalized remainder and apply the filtered volume inequality. | [Averaged proof](new15/sign/section.tex) |
| Arithmetic use | Double counting gives 12 real lines out of 24 at six and seven and 8 out of 24 at five, for the specified applications. | [Fibre counts](new15/sign/section.tex) |

The argument uses ASH9, Theorem 8.4 including (8.3), (6.3), Lemmas 6.18, 9.2 and 9.6, and Lemma 3.2 for the unrestricted-weight conclusion. It also uses the Davenport estimate cited in the paper. The bibliography identifies the pinned text. Removing the S column leaves the ordinary arithmetic dependencies in place.

The finite controls cover 29,110 carry subintervals, 104,520 level entries, 300,300 exchanges and 30,012 unordered edges. These check discrete constructions. The volume estimate is an external mathematical input.

## (2,4,7) from both ends

Here A > C, both inputs are odd and 4 divides J. Write C = w y⁷. The squarefree y contains exactly the primes other than seven of order seven in C. Other prime powers remain in w. Use arbitrary-precision integers or text for both columns.

| List | R14 | After order costs | R15 | Type 1 | Type 2 | Distinct w | Upper bound on c | If 3 divides C |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| A − C | 75,985 | 59,437 | 55,325 | 24,683 | 30,642 | 177 | 118.825 | 118.345 |
| A + C | 76,346 | 61,086 | 56,789 | 24,538 | 32,251 | 428 | 118.826 | 118.346 |
| A + C with S | 15,835 | 13,532 | 10,603 | 6,707 | 3,896 | 32 | 107.059 | 106.595 |
| Union of both signs | 103,728 | 83,539 | **77,318** | | | **428** | | |
| Both signs | 48,603 | 36,984 | 34,796 | | | | | |

All upper bounds are strict. Every row now has c ≥ 81. The union fell by 26,410 (25.46%) and the multiplier count by 422 (49.65%). The reflected sum is contained in the ordinary sum. Adding the two ordinary lists would count 34,796 inputs twice.

Read **difference**, **sum** and **sum_with_S** separately. A zero excludes that C in the indicated case. A one requires A = x⁴ with squarefree x. A two allows higher prime orders in A and can also allow a pure fourth power. Each positive flag is a necessary condition. None certifies a solution.

### Upper end

The [projection](new15/seven/section.tex) adds ternary, Gaussian and reciprocal order costs. Two computations of the logarithmic floors give the same intermediate file. The [upper test](new15/corner/section.tex) then splits the height interval into 26 bands. Whenever 3 divides J, 9 must divide it. Sorting by fourth powers modulo 9 removes 179,522,531,621 positions from the device workload.

| Case | Bands | Before mod 9 | GPU positions | Returned to CPU | Powerful |
| --- | ---: | ---: | ---: | ---: | ---: |
| A − C, [128,129.125) | 9 | 237,964,892,702 | 162,136,324,238 | 44,380 | 0 |
| A + C, [128,129.125) | 9 | 246,201,808,114 | 168,159,017,648 | 46,440 | 0 |
| A + C with S, [119,121) | 8 | 92,651,429,386 | 67,000,256,695 | 18,408 | 0 |
| Total | 26 | 576,818,130,202 | **397,295,598,581** | **109,228** | **0** |

[Device log](new15/corner/bands.log) · [Host enumeration](new15/corner/recount.log) · [Reconciliation](new15/corner/check.log)

ManuPC used an NVIDIA GeForce RTX 3050 6 GB Laptop GPU. PrimeLabCUDA2 v2.0.0 generated the prime list with the CUDA backend and fallback disabled. The Python program compared it with a host sieve. A separate NVRTC kernel performed the pair tests. The recorded elapsed time was 965.503 s including controls. Each of the 104 device domains matched an independent host digest. Two 32 × 32 controls recovered all 32 diagonal cases per sign. The counts exclude controls. Positions need not yield distinct J.

### Lower end

The [CPU proof](new15/bottom/section.tex) starts from the R14 list independently of the new projection. For each candidate C below 2⁸¹ it bounds W in A = W x⁴ by the direct and Gaussian budgets. The interval endpoints use integer powers. Bit masks impose squarefreeness and local restrictions, then character and exact root tests check the survivors.

| Sign | Intervals | Length before sieving | Tested | Powerful | Primitive |
| --- | ---: | ---: | ---: | ---: | ---: |
| A − C | 51,166 | 8,586,676,307 | 1,306,375,768 | 0 | 0 |
| A + C | 51,179 | 8,676,423,719 | 1,312,526,633 | 0 | 0 |
| Total | **102,345** | **17,263,100,026** | **2,618,902,401** | **0** | **0** |

[Search rows](new15/bottom/rows.txt) · [34 boxes](new15/bottom/bottom.log) · [Reconciliation](new15/bottom/check.log)

**Next finite task.** In 2⁸¹ ≤ C < 2⁸² there are 685 distinct C, including 553 shared between signs. The difference has 43 forced and 513 other rows. The sum has 35 forced and 647 other rows. Using S reduces the sum to 43 forced and 281 other rows. A stronger test can convert a type 2 row to type 1. The [38 one-bit strata](data/strata.csv) support disjoint scheduling and coverage checks.

## (2,4,6) and (2,5,5)

### Dyadic orders for A > C at six

The remaining orders are m ∈ {0,4,5,6,7,8,9}, n ∈ {0,7}, mn = 0. For C > A, C is odd. The R14 condition on C − A from 109 bits still requires C to be an exact sixth power and excludes a pure fourth power for A.

| m | A − C positions | A + C positions | Powerful | Primitive |
| --- | ---: | ---: | ---: | ---: |
| 10 | 224,852,387 | 424,592,806 | 0 | 0 |
| 11 | 499,045,246 | 822,391,929 | 0 | 0 |

The [two enumerations](new15/six/README.md) agree on 1,054 jobs and 1,970,882,368 oriented positions. The separate A + C refinement for n = 0 uses Rule S and reciprocal profile III.

### Short differences at five

The [five splits](new15/small/four.log) by higher orders in A and C give 3,654,899,333 exact tests. Both powerful hits fail coprimality. Their gcd values are 479⁵ and 2141⁵. A [second enumeration](new15/small/recover.log) recovers the two hits, and [trial division](new15/small/verify.log) checks their factorizations. This removes r = 4 without S. For the remaining cases the extra unsigned profile in Corollary 151.2 gives the following strict caps.

| A/C at most | r = 1 | r = 2 | r = 3 |
| ---: | ---: | ---: | ---: |
| 1.5 | 101.342 | 99.858 | 98.293 |
| 2 | 102.444 | 100.960 | 99.396 |
| 3 | 104.090 | 102.605 | 101.041 |
| 4 | 105.320 | 103.836 | 102.272 |
| 4.5 | 105.839 | 104.354 | 102.790 |
| 5 | 106 | 104.825 | 103 |
| 6 | 106 | 105 | 103 |

### High range at five

From 144.06 bits J must be an odd square. If 5 divides J, the unsigned limit is h < 148.389. For the table, d = log₂(A/C) and Y is the factor left in C after removing exact fifth powers at primes other than five. Each row counts a relaxed list of ordered odd coefficient pairs before finding the bases.

| Conditions | R14 pairs | R15 pairs | d below | Values of Y |
| --- | ---: | ---: | ---: | ---: |
| Even C | 78,731 | 49,006 | 51.312 | 227 |
| Even A | 47,323 | 12,929 | 46.008 | 109 |
| Even C with S | 44,066 | 20,230 | 51.312 | 143 |
| Even A with S | 26,446 | 5,447 | 46.008 | 66 |

[Ordered pairs](new15/large/coefficients.csv.gz) · [Exceptional factors](new15/large/exceptional.csv.gz) · [Three profiles](new15/large/section.tex)

The lists can overlap between parities. A useful next test is to join the smaller factor lists to the coefficient pairs by the common odd part before searching for fifth-power bases.

## Reproduction

The tags **R14** and **R15** preserve the original revision snapshots. Clone the public repository to inspect both revisions and verify the current files.

~~~bash
git clone https://github.com/sapinedamo/weak-campana-sums.git
cd weak-campana-sums
git log --oneline --decorate
git diff --stat R14 R15
bash verify.sh integrity
bash verify.sh records
~~~

The R15 tests use a little-endian 64-bit host with Python 3.12, NumPy, GNU C++17, OpenMP and GMP. Keep assertions enabled. The Linux checks are run from the repository root.

| Command | Scope |
| --- | --- |
| `bash verify.sh integrity` | Validate SHA-256 for the files in the tracked snapshot except the manifest itself. |
| `bash verify.sh records` | Reconcile the recorded CPU and GPU domains and outputs, rerun the Rule S controls and small-difference checks, validate the CSV strata and regenerate the proof index. |
| `bash verify.sh rebuild` | Recompute the projection, partner ranges, upper bands, CPU digests, six-full domains, fifth-order profiles and coefficient tables in a temporary tree, then run the record checks. |
| `bash verify.sh cpu` | Recompile and replay the three exhaustive R15 CPU searches. This costs substantially more time than checking their logs. |
| `bash verify-r14.sh all` | Replay the R14 host checks with the additional dependencies in [R14 notes](docs/R14.md). |

### Device replay on Windows

Use 64-bit Python with NumPy, an NVIDIA device, a CUDA 12 toolkit exposing NVRTC and a matching driver. The original script expects the separate PrimeLabCUDA2 version 2.0.0 installation at `%USERPROFILE%\PrimeLabCUDA2` and a valid `CUDA_PATH`. That package is an external dependency. Keep the delivered LF source bytes so the program digest matches. Run from **new15/corner** in Command Prompt.

~~~bat
python -B -u bands.py > replay.log
python -B check.py replay.log
~~~

The first command launches the 26 bands. To inspect just the first band, append the argument 1 to the program name. The checker requires all 26. The recorded GPU log was normalized from CRLF to LF. Its original Windows SHA-256 was `4caaaf12c9596f972cb6492f98eb208ccd42342291cb0e21150c3fb83a61f5e1`. The final uncompressed candidate SHA-256 is `3c1346e224d848d1f206f542fb47a28ba39c7eeba00636fa73204be93f6795cd`.

### Article, data and proof index

Compile both flat sources from **paper** with Tectonic, the Latin Modern fonts and the accompanying figures. The eight R15 source fragments in **new15** are included verbatim in the paper and require its definitions.

~~~bash
cd paper
tectonic --keep-intermediates Weak_Campana_Sums_R15.tex
tectonic Campana_Map_R15.tex
~~~

The [statement matrix](new15/audit/matrix.tsv) and [result list](new15/audit/results.tsv) index 535 statements and 492 explicit proof blocks with no unresolved pointers in the parser. A matched pointer verifies document structure. The index does not certify a proof or verify external results. The R14 and R15 manuscripts and computational additions are included. Instructions for older runs refer to the corresponding earlier private archives.

## Updating the table

Run `python3 scripts/intervals.py` to extract the comparison from the two flat sources. Run `python3 scripts/strata.py` for the separate one-bit inventory.

For the next revision retain the 14 case definitions, record both columns, add new rows if a class splits, and keep excluded rows for comparison. Regenerate the CSV and the README table from the new sources, distinguish signs from the deduplicated union and retain the device log, host counts, endpoint checks and positive controls. Record any new analytic input alongside its affected rows.

