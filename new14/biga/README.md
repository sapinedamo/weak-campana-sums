# Three dyadic orders

Use 64-bit Python 3.12 and NumPy, keeping assertions enabled. Run from this directory. The comparison and the local estimates are assumptions specified in the manuscript.

## Analytic checks and host reconstruction

```bash
python3 -B verify.py
python3 -B check.py
python3 -B audit.py
```

The first file checks the profiles using rational intervals and integer root tests. In the printout, the two rows for each value of M correspond to the difference and sum when m is positive, and the sum and difference when n is positive. The argument only needs the sum rows for positive m. The second file regenerates the two bound tables, input arrays and all 344 recorded window digests using CPU arithmetic. It verifies consistency of the CUDA logs and the small positive controls. The third file verifies the full odd list independently by a sixth-power decomposition and recounts pairs satisfying A > C.

## CUDA passes

The runs used Windows x64, CUDA 12 with NVRTC and the NVIDIA driver, NumPy, and the local PrimeLabCUDA2 2.0.0 provider in the user home directory. Set CUDA_PATH to the CUDA 12 installation. Each script compares the stream of primes through 18000 to trial division and requires a CUDA receipt without fallback. All host and device computations are for these explicit finite regions.

```powershell
python -B -u grid.py
python -B -u other.py
```

Compare the window identifiers and digests, the record digests, and the final totals in grid.log and other.log, allowing timing and memory differences. The device lists alone are incomplete in the general odd six-full region for m = 12, 13. Include the host supplement below. The n = 9 domain needs no supplement because its six-full odd part is below 2^84.

## Host supplement

Use a little-endian host with 128-bit integers, GNU C++17, GMP and Bash.

```bash
set -o pipefail
g++ -O2 -std=c++17 plus.cpp -lgmp -o plus
python3 -B missing.py | ./plus
```

The supplement compares the two generated domains with prime ceilings 18000 and 47000. It tests both signs on every additional pair with A > C using two shorter character tables, division and exact GMP roots. Its rows give m, positions, positions with A > C, and powerful signed outputs. Both signed outputs are tested for each position with A > C. The final line gives the position count and primitive hit count.
