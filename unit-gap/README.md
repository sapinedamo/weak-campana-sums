# Erdős 366 — unit-gap proof and reproduction (R18.1)

Let a positive integer be powerful if every prime dividing it has exponent at least two, and cube-full if every prime dividing it has exponent at least three. The unit 1 satisfies both divisibility conditions vacuously. The classification concerns cube-full integers $X>1$ with a powerful positive neighbour $B$ at distance one.

## Proof and scope

[Section 174 of the cumulative R18.1 manuscript](../paper/Weak_Campana_Sums_R18_1.pdf), pp. 655–658, proves the two specialized comparisons separately using the stated theorems of the pinned [OpenAI absolute spectral-height preprint (ASH)](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/paper.pdf). The finite classification of Lemma 174.3 covers the common interval required by either comparison. Theorem 174.4 then yields the pairs $(8,9)$ and $(12167,12168)$ in (cube-full, powerful) order. In particular the powerful predecessor requested by Erdős problem 366 does not exist, using ASH as stated.

| Statement | Page | Inputs and role |
| --- | ---: | --- |
| Proposition 174.1 | 655 | ASH Theorem 3.3 and Section 2. Actual rational lattice and simultaneous readings. General bound 87.351 bits. |
| Proposition 174.2 | 656 | ASH Theorem 10.2 and Lemma 10.3. Stable/unstable split. Bound 85 bits without either extra simple-centre gain. |
| Lemma 174.3 | 657 | Exact finite classification for both signs below 88 bits. |
| Theorem 174.4 | 658 | Either analytical bound plus the finite classification suffices. |

There is no additional unit-gap comparison hypothesis, no use of averaged reflection S, and no dependence on either open Campana signature in this deduction. Its external input is ASH as stated. We have not independently established the general spectral-height theorems, and the [OpenAI Lean scope statement](https://github.com/openai/math/blob/main/lean/docs/385.md) does not certify the main spectral-height claims used here. This is an AI-assisted research draft awaiting specialist review. Earlier conditional classifications by DeLise and justin are credited in the manuscript. No priority or fully formalized proof is claimed.

## Audit files

- [Degree-24 deduction](erdos24-audit.md), [exact rational and cube controls](degree24.py), [record](records/degree24.log).
- [Degree-48 deduction](erdos48-audit.md), [rational interval checks](degree48.py), [record](records/degree48.log). The simpler 85-bit bound without either extra gain is included in the final lines of the record.
- [Independent numerical and CPU checks](finite366-audit.md), [cutoffs](cutoffs.py), [record](records/cutoffs.log).
- [Review of the CUDA arithmetic](finite366-frontier.md), [sanitized scalar tests](frontier-audit.cpp), [independent initial sieve](first32.cpp), [scalar test record](records/frontier-audit.log), [independent sieve record](records/first32.log).

The audit notes describe the scopes of separate passes. For example, the degree-24 audit does not itself rerun the noncube search. The combined records below provide the subsequent complete replay.

## Exact finite computation

Every cube-full integer has a unique representation $X=z^3u^4v^5$, where $z,u,v$ are positive integers and $u,v$ are squarefree and coprime to one another. No coprimality condition on $z$ is imposed. For each $u^4v^5<2^h$, the integer cube-root bound on $z$ enumerates all inputs without duplication. The unit is excluded. Both $X-1$ and $X+1$ are tested. Strip primes through the fifth-root cutoff, rejecting an order-one factor. A remaining cofactor has at most four prime factors counted with multiplicity. It is powerful exactly when it is a square or cube (including 1). The integer checks certify root inequalities.

| Strict upper bound on input | Inputs excluding 1 | Signed neighbours | Survivors after first 32 primes | Powerful predecessors | Powerful successors | GPU seconds |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| $2^{84}$ | 1,238,588,366 | 2,477,176,732 | 671,849,814 | 0 | 2 | 59.229 |
| $2^{88}$ | 3,127,300,176 | 6,254,600,352 | 1,697,286,421 | 0 | 2 | 239.082 |

The [84-bit](records/check84.txt) and [88-bit](records/check88.txt) records report completion on ManuPC's NVIDIA GeForce RTX 3050 6GB Laptop GPU, CUDA runtime 12.9, with no CPU fallback and zero root failures. The prime-table [receipt](records/primes.json) records PrimeLabCUDA 2.0.0; the initial sieve counts also match an independent CPU implementation. The CUDA source is [frontier.cu](frontier.cu), SHA-256 `4d26914bf0e43a608271db8dddff68f949160217e406ebffb692eb75537c2ca9`.

### CUDA reproduction

On Windows with CUDA 12.9, an sm_86 device, Visual Studio 2022 C++ tools and PrimeLabCUDA2, run [run.cmd](run.cmd) from this directory (adjust the tool paths if necessary). It generates the prime list through 262144, builds the enumerator and runs both endpoints. A standard independently generated ascending prime list through 262144, one prime per line and no header, can also be supplied as the second argument to the executable. Compare the resulting records with the archived counts above; runtime depends on hardware.

### Independent CPU reproduction

The CPU path uses a separate unsigned-128-bit and GMP product/remainder-tree algorithm. It splits off perfect cubes, checked by exact factorization of $z^3\pm1$ in `degree24.py`. The earlier noncube intervals and subsequent extension give full coverage.

| Noncube interval | Inputs | Powerful neighbours | CPU record |
| --- | ---: | ---: | --- |
| $1<X<2^{83}$ | 769,444,476 | 0 | [audit.log](records/audit.log) |
| $2^{83}\le X<2^{84}$ | 200,708,436 | 0 | [audit.log](records/audit.log) |
| $2^{84}\le X<2^{88}$ | 1,480,732,302 | 0 | [upper.log](records/upper.log) |
| Total below $2^{88}$ | 2,450,885,214 | 0 | Combined |

The remaining 676,414,962 inputs are exact cubes. The cube-specific checker covers every $2\le z<2^{30}$, a superset of the required range. It tests 92,269 candidates for each sign after factoring off the linear factor, and finds exactly $z=2,23$ for the positive sign. See [degree24.log](records/degree24.log). The noncube code was extended from the 84-bit version used for the earlier replay to support 88 bits; the first two rows retain the original execution receipts.

With GCC, OpenMP, GMP, and Python 3.10+:

```sh
g++ -std=c++17 -O3 -march=native -fopenmp audit.cpp -lgmp -o audit
export OMP_NUM_THREADS=8
./audit 83
./audit 84 83
./audit 88 84
python3 controls.py
python3 degree24.py
python3 degree48.py
python3 cutoffs.py
bash hostile.sh frontier.cu
python3 check_records.py
```

Keep assertions enabled. The full CPU replay, including the independent initial sieve, can take several minutes. The record checker verifies consistency of archived counts and exact hits; it does not substitute for rerunning the enumeration. The numerical verifiers certify rational inequalities obtained from the analytic input, not the external theorems themselves.
