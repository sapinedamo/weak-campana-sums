# The difference at (2,4,7)

This is the partner search for the larger fourth-full term. It does not assume averaged reflection. The height and shape restrictions use the comparisons and local rules in the manuscript. The other orientation was disposed of earlier. The sum uses the reflected R16 result.

## What the search counts

Write $A=Wx^4$, $C=wy^7$. The three disjoint families below cover the R15 input list with the R16 endpoint cuts. The analytic [ternary refinement](../seven/README.md) is independent of this calculation and is not needed for the exhaustion.

| Input family | Packet identifiers | Stride | Progressions | Positions before the device tests |
| --- | --- | ---: | ---: | ---: |
| W > 1 | 293 through 310 | 18 | 1,140,206 | 46,981,398,312 |
| W = 1 and w > 1 | 193 through 214 | 450 | 1,547,136 | 270,537,328,701 |
| W = w = 1 | 93 through 118 | 450 | 2,216,528 | 2,980,192,233,663 |
| Total | 66 | | 4,903,870 | 3,297,710,960,676 |

Subtract 200, 100 or 0 respectively from an identifier to get the floor of the binary logarithm of C. Each progression has an inclusive lower endpoint and a strict upper endpoint. The identifier 0 is reserved for controls. The [packet table](../../data/search_247_R17.csv) contains the domain and return digests, including both internal queue counts for the pure case. In the direct kernel the queues are unused.

The [coverage proof](section.tex) explains the rounding directions, the inverse estimates and the treatment of the primes 2, 3 and 5. The mask kernel splits work according to whether one of the primes from 7 through 127 divides the difference to order at least two. A lookup using squares and cubes of rough integers is a necessary filter. The host recomputes every returned difference and checks exact divisibility, roots and primitivity. A primitive result requires coprimality of the two inputs. A device return does not imply a solution.

## CPU verification

Use a little-endian 64-bit host and Python 3.10 or newer with NumPy and assertions enabled. Run from the repository root.

~~~sh
python3 -B new17/lower/check.py
python3 -B new17/lower/domain.py > /tmp/domain17
diff -u new17/lower/packets.log /tmp/domain17
python3 -B new17/seven/partner_audit.py
python3 -B new17/seven/kernel_audit.py
~~~

The first command verifies the two recorded transcripts, all packet identifiers and digests, the three controls and the final CSV files. Its optional flag `--emit` writes those CSV files. The input to the domain generator is `new15/corner/final.csv.gz`. The [second construction and sequential kernel controls](../seven/partner-audit.md) require a C++17 compiler with unsigned 128-bit arithmetic. The two generators share the earlier scalar comparison functions.

## Device replay

Use a clean disposable checkout. The following commands replace its local copies of the two recorded transcripts. Retain LF source bytes. The run used Windows x64, 64-bit Python, NumPy, CUDA 12 NVRTC, the NVIDIA driver and a GeForce RTX 3050 6 GB Laptop GPU. Set `CUDA_PATH` to the toolkit. The scripts load the separate PrimeLabCUDA2 version 2.0.0 package from `%USERPROFILE%\PrimeLabCUDA2` for a prime control. It must report CUDA without fallback. Use PowerShell 7 from the repository root.

~~~powershell
Set-Location new17/lower
$packets = @(293..310) + @(193..214)
python -B -u scan.py @packets | Set-Content -Encoding ascii special.log
if ($LASTEXITCODE -ne 0) { throw "Direct scan failed" }
python -B -u fast.py | Set-Content -Encoding ascii pure.log
if ($LASTEXITCODE -ne 0) { throw "Mask scan failed" }
python -B check.py
~~~

The pure schedule puts packet 118 immediately after 100. Each transcript begins with the device and source identity and ends with a FINISHED record. The elapsed times and free memory vary by run. Compare the CSV and check output for deterministic arithmetic results. The snapshot manifest applies to the original transcripts only. The logs retain counts and sorted return hashes. Reproducing the returned positions themselves requires a replay.
