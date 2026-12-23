# Even fourth powers and odd sixth powers

Lemma G.14 tests three forward ranges and one reverse range independently of the estimated costs for exceptional odd primes. The bounds are strict. An endpoint for x is the largest integer satisfying x^400 < 2^h, with h equal to 100 times the chosen height cutoff. The sixth-power test uses exponent 600. No rounding of a floating-point root enters.

Run from this folder with Python assertions enabled.

```sh
python3 -B check.py
```

The host check rebuilds the table input of 30,527,668 representations in the order used by the device run, verifies its digest and the two small reference calculations, checks the endpoints by direct powers and derives all 24 position counts. It also validates the reported large-domain hits as described below. To recompute those counts use the following on a Windows CUDA 12 installation with NumPy, NVRTC and a compatible device. The archived build targeted compute capability 8.6.

```sh
python -B -u factors.py
```

The positive odd powerful numbers up to the maximum possible sum are inserted into a table of 2^27 slots, with zero reserved for an empty slot. An atomic insertion advances by one slot on collision and stops on equality. No entry is deleted. Fewer than 2^27 insertions guarantee an empty slot. Each batch is looked up again before continuing. The index calculation uses unsigned arithmetic modulo 2^64, and every lookup compares all bits of the integer. The actual factors fit in 51 bits. An output count beyond the allocation stops the run. The host checks the orientation, both base ranges, the order of x at two, distinct returns in each row and the gcd. The last column of each log line gives elapsed seconds.

| Orientation | Orders on x^4 | Positions before ordering | Both factors powerful | Coprime |
| --- | --- | ---: | ---: | ---: |
| Forward | 4 | 278,072,483,610 | 125 | 0 |
| Forward | 8 | 29,398,483,324 | 36 | 0 |
| Forward | 12 | 8,418,150,804 | 14 | 0 |
| Reverse | 4 through 84 by fours | 19,283,761,640 | 305 | 0 |

These counts are for the factor test. For noncoprime bases a powerful product need not have two powerful factors. This does not affect the exclusion for coprime bases.

The archived run prints the 480 surviving pairs, tagged by order and orientation. The output of a preliminary run without these extra print statements agreed in every row count and return digest. The last step of `check.py` checks every recorded pair by trial division of the two odd factors. Once the next possible prime cubed exceeds the residual integer, that integer has at most two prime factors with multiplicity. At that point being powerful is equivalent to being a square, including 1. This step also verifies the nontrivial gcd and the return digests. The CPU check of returns does not repeat the full GPU traversal.
