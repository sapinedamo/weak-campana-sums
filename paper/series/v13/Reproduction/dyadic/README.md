# Directed rectangles and dyadic orders

The commands below assume the current directory is this folder. Keep Python assertions enabled. All counts exclude positive and negative controls. A position is a pair in a work list before the final masks and coprimality check. Different work lists can overlap.

## Host checks

```sh
root="$(cd ../../../../.. && pwd)"
python3 -B device_check.py
python3 -B compare.py
(cd "$root/new14/biga" && python3 -B check.py && python3 -B audit.py)
```

The first command checks the controls, scripts, historical stream digests for 12-1 and 12-4, cardinalities and absence of recorded primitive hits. The second compares all return and domain digests against both earlier runs. Only timing fields are discarded. The last commands regenerate the older dyadic domains and count the prime-cutoff correction.

## Independent CUDA checks

Use Windows, NumPy, CUDA 12 with NVRTC and a GPU compatible with compute capability 8.6. The recorded computations used PrimeLabCUDA 2.0.0 for the prime list. The portable option below obtains the same list by a direct sieve and leaves both device kernels unchanged. Omit the option to use the recorded prime provider. Every prime list used from the provider is checked by the direct sieve.

```sh
python -B -u early.py --reference-primes
python -B -u short.py --reference-primes
```

The direct method partitions the Cartesian product into tiles with at most 8,192 by 4,096 positions. For a difference equal inputs are omitted. For the two-sign rectangle the lists have opposite parity. The first kernel omits pairs sharing a marked prime and signs giving an output of exact order one at a tested prime. For odd p and an unsigned 32-bit word r, the condition p divides r is equivalent to the low word of r times the inverse of p modulo 2^32 being at most floor((2^32−1)/p). Testing p and its square gives the rejection rule. The three products of squared primes are 225450225, 55190041 and 1106427169. Twice the largest fits in 32 bits. The masks contain only known prime divisors. In the sixth-power list an empty mask postpones the shared-factor test.

The first queue holds two signs for every tile position. The first 25 bits encode the indices and the top bit indicates a difference. The second kernel forms the positive output in two 64-bit words, strips the primes through 127 and rejects simple factors. For a powerful remainder W = a²b³ the smaller of a and b has fifth power at most W. W is below 2^98 for all these tests. The list includes 1 and every possible smaller factor with no prime through 127. In the quadratic table the key for b is the character vector of b, in the cubic table the key for a is the character vector of a². A square or cube cofactor contributes the trivial character on the corresponding list. The device uses divisibility only as a necessary test. The host checks the complementary root exactly and recomputes the gcd. A device return count reaching 500,000 aborts the run. Controls cover both signs, the symmetric mode, a difference-only rectangle and outputs near word boundaries.

| Run | Conditions | Pairs | Powerful after masks | Primitive |
| --- | --- | ---: | ---: | ---: |
| early-nine | 11-11, both signs | 26,865,680,814 | 3 | 0 |
| even-4 through even-12 | 11-10, difference | 53,180,223,257 | 7,771 | 0 |
| 12-1 | Odd lists with the two score tests | 270,883,436,062 | 1,256 | 0 |
| 12-4 | Orders five and zero, either relative size | 253,812,710,718 | 553 | 0 |

The last two streams match the independent builder in `../history` down to the masks and prime list. The direct runs and the historical two-pass searches can have different counts before the final gcd. The older algorithm joins residues once for each qualifying prime square. The direct method processes each ordered position once and uses different masks.

## Renewed dyadic runs with the original programs

Run `grid.py` and `other.py` from `new14/biga` on the original Windows CUDA setup, with the local PrimeLabCUDA 2 provider. The two new transcripts are `n9.log` and `m1213.log`. There are 120 windows from 664 through 783 and 224 windows for orders twelve and thirteen, respectively. The former have 10,267,780,727 positions and 46 powerful outputs. The latter have 2,993,957,223 positions and no powerful outputs. The order-nine search requires the earlier box 11-11 as well.

The prime list through 18,000 omits 2,728 eligible sixth-full entries in the latter calculation. The following host supplement accounts for 40,198,285 further positions. It is required in the combined count of 13,301,936,235. All three runs have zero primitive hits.

```sh
root="$(cd ../../../../.. && pwd)"
tmp="$(mktemp -d)"
(cd "$root/new14/biga" && g++ -O3 -std=c++17 plus.cpp -lgmp -o "$tmp/plus" && python3 -B missing.py | "$tmp/plus") > "$tmp/plus.log"
diff -u plus.log "$tmp/plus.log"
```

## Difference of two exact fifth powers

Run `python -B -u fifth.py --reference-primes` next to `early.py`. This separate check uses only the second kernel, with a sparse list of pairs generated on the host. For coprime r > s, the gcd of r−s with the remaining cyclotomic factor is gcd(r−s,5). Thus no prime other than five can occur exactly once in d = r−s. Sieve d below 794672 by removing exact orders one. For each allowed d use all s from 1 through 794672−d, with r = s+d. A shared prime through 131 permits immediate rejection.

In blocks starting at s0 and d0 the local offsets for s and r are j and j+d−d0, respectively. They fit into 12 and 13 bits. Each queue holds at most 400,000 entries with the difference flag set. The lists of fifth powers have a zero at index zero, which is never requested. The largest possible output is strictly below 2^98. Each return is checked by exact integer division and roots. The value 794672 is the unrestricted base cutoff. The smaller number 794669 printed with the character table is its largest rough element and does not truncate the base list.

The output contains 2,391 admissible differences, 1,254,498,210 positions and 640,094,827 positions after masks. The three powerful outputs among 1,191 returns have gcds 44,521, 181 and 96,721. The host verifier reconstructs the differences as products of a power of five, a square and a cube. It checks all three identities and both workload counts independently. This particular argument requires no result on fifth powers outside these finite ranges.
