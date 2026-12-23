# Signed integer tests in Appendices E and G

A job name joins the run number and its original job number. The two
exceptional labels 9-46 and 9-55 specify the input orders. All bounds for
integer lists are half-open. A height is a base-two logarithm.

| Jobs | Directory | List builder and first pass | CUDA second pass | Scope |
| --- | --- | --- | --- | --- |
| 9-46, 9-55 | `r9` | `box.cpp` | `screen.py` | Complete rectangles below heights 80 and 85 |
| 10-1, 10-2, 10-3 | `r10` | `box.cpp` | `screen_fixed.py` | Both signs to heights 82 and 86 |
| 10-7, 10-8 | `r10/seven` | `box.cpp` | `screen.py` | Fourth-full A below sixth-full C of dyadic order seven |
| 11-1, 11-5, 11-6, 11-8 | `r11` | `box.cpp` | `screen.py` | Four against six by order and parity |
| 11-2, 11-3, 11-7 | `r11` | `box.cpp` | `screen.py` | Short differences below 90 and both signs below 87 at five against five |
| 11-10, 11-11 | `r11` | `extra.cpp` | `extra.py` | Even A below a sixth power, or larger odd A against dyadic order nine |
| 12-1, 12-4 | `r12` | `sweep.cpp` | `upper.py` | Last two absolute-difference tests at five against five |
| 12-3, 12-5, 12-6 | `r12` | `sweep.cpp` | `upper.py` | Fourth-full A of dyadic order five against odd sixth-full C |
| 12-13 | `r12` | `gaps.cpp` | `target.py` | Weighted fourth-full list against the two restricted sixth-power lists |

The control jobs 9-45, 10-0, 11-0 and 12-0 use the same input. They
recover exactly the coprime hits 81 − 32 = 49 and 14641 + 243 = 14884
below height 33 at four against five. The other 22 jobs have zero
primitive hits. Domains and passes overlap. Counts should never be
added to infer a number of distinct integers.

## Running the checks

Use 64-bit little-endian Linux, Python 3.9 or later and GNU C++17 with
unsigned 128-bit integers. The archived builders also require GMP
development headers and OpenMP. The CUDA pass requires a CUDA-capable
device, NumPy and CuPy with NVRTC support. Keep assertions enabled.
Run the commands below from this directory.

```sh
python3 -B r12/short/verify.py | diff r12/short/verify.log -
python3 -B replay.py | diff replay.log -
python3 -B e1_inputs.py | diff e1_inputs.log -
python3 -B replay.py --mode build | diff build.log -
OMP_NUM_THREADS=4 python3 -B replay.py --mode low --controls
OMP_NUM_THREADS=4 python3 -B replay.py --mode low 12-1 12-4
```

The first command evaluates rational enclosures, including the two
Graeffe certificates in the reverse comparison. The second constructs
the control outputs directly as squares times cubes, checks all
residue-table moduli, checks the recorded input dimensions and tests each
archived count against its control or zero-hit condition. These two
commands use only the Python standard library.

The third command compiles `e1_inputs.cpp`. This independent construction
assigns each odd prime exponent by its residue modulo the minimum order.
It forms a power times pairwise coprime squarefree factors. Primes in the
power can also occur in a squarefree factor. In weighted lists it merges
the two contributions to a prime exponent before computing charges.
The fourth command rebuilds the streams by the original prime recursion.
There are 23 distinct input streams and 26 runs including the four
controls. The fresh lower-pass results are in `control_low.log` and
`short_low.log`. All columns in a row are printed for comparison. Only
the passes requested by the command are recomputed.

For a full output replay, use the following commands. The second can
take several hours. To restrict the run append job numbers, for example
`12-1 12-4`. The modes `low` and `gpu` run the corresponding individual
passes. Temporary streams are deleted after verification.

```sh
OMP_NUM_THREADS=4 python3 -B replay.py --mode both --controls
OMP_NUM_THREADS=4 python3 -B replay.py --mode both
```

Each archived folder contains the runnable search programs, the prime
sieve `portable.py`, the prime count and digest in `receipt.json`, the
binary digests and the applicable portions of the run logs. Device
headers and unrelated jobs were omitted. The original low-pass logs
are `low.log`, plus `low2.log` in `r12`. The original CUDA logs are
`gpu.log`, or `run.log` and `run2.log` in `r12`. The first-pass control
of run 12 has been rerun because it was absent from that low-pass log.
The corresponding second-pass control is in `run.log`.
The numbers in `replay.log` are the job name, first-pass candidates,
root tests, first-pass primitive hits, signed matches, trials after
preliminary rejection, device returns, exact powerful returns before
coprimality and second-pass primitive hits. The labels in the last line
identify which tests were performed in the current invocation.
The archived output is evidence from the original searches. A matching
input digest by itself says nothing about output correctness.

## Formats and completeness checks

A stream begins with three unsigned little-endian 64-bit counts for
the two inputs and the prime list. Each input record stores a 128-bit
positive value followed by a 64-bit small-prime mask. A zero mask in an
unmarked list only postpones coprimality to the exact test. The ascending
prime list consists of 32-bit words for 7 and larger primes with fifth
power below the output cutoff. Its hash covers the header, both lists
and every prime. The original and independent builders check strict
ordering. The CUDA hosts construct their own prime-list checks.

The first pass uses the order-one exclusions and necessary square or
cube residues for a remainder stripped through five. The second pass
joins nonzero residues up to sign modulo each prime square. For an odd
modulus m the device multiplies residues by the common unit
2^(-64) modulo m. It chooses the low word u so that x + um is divisible
by 2^64. Its quotient y fits a word since the inputs are below 2^99 and
the moduli in these jobs are below 2^40. The reciprocal
floor(2^64/m) underestimates floor(y/m) by at most one after the
high-word multiplication. A single correction suffices.

After stripping primes through 127, a powerful remainder W can be
written as a square times a cube. The smaller base r then satisfies
r^5 ≤ W. The character lookup is necessary for W/r^3 to be a square
or W/r^2 to be a cube. The lookup includes r = 1. Integer divisibility,
exact roots and the final gcd determine the result. A queue overflow
raises an assertion. Each production job ends with a cumulative prime
count matching the full header and the reported device totals. The
small controls using dense buckets can finish without a final prefix
line. Their raw totals are checked against the exhaustive control.

## Additional first-pass replays

Eight more first-pass jobs were rerun in this edition. The command below compares the full first-pass counts against the archived runs. The other columns are joined from the archived second-pass records. They are not additional CUDA measurements.

```sh
OMP_NUM_THREADS=8 python3 -B replay.py --mode low 11-1 11-5 11-6 11-7 11-8 11-10 11-11 12-13 | diff bands_low.log -
```

Together with the four controls and the two final short-difference jobs this gives fourteen repeated first-pass jobs, ten of them noncontrols. The direct device rechecks of 11-10 (difference), 11-11, 12-1 and 12-4 are described in [the dyadic directory](../dyadic/README.md). They traverse the input pairs without a join on prime squares.
