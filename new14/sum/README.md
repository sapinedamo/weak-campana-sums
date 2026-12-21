# The order-five sum with larger odd six-full input

Assume the dihedral comparisons and the local estimates stated in the manuscript. All finite tests use Python 3.12 with assertions enabled. The integer arrays use little-endian order. Run the commands in this directory.

## Bounds and host checks

```bash
python3 -B direct.py
python3 -B bound.py
python3 -B independent.py
python3 -B check.py --cpu
python3 -B cusp.py
g++ -O3 -std=c++17 cusp.cpp -lgmp -o cusp
./cusp < cusp.txt
```

The first program encloses the direct and reciprocal constants. The second gives the four-column table in rates.txt. The third repeats the rational enclosures and regenerates counts with the primes in decreasing order and arithmetic progressions modulo eighteen. It compares against the ledger domain.log. The fourth checks the control outputs by trial division. The last two programs generate and test the separate case of a sixth power multiplied by five, using GNU C++17 with unsigned 128-bit integers and GMP. This case uses only eight bases.

## Large sixth-power domain

NumPy is needed to regenerate arrays. The first command below rebuilds all 35 ordered domains on the CPU, including their digests. The GPU run used Windows x64 with CUDA 12, NVRTC, an RTX 3050 Laptop GPU and the PrimeLabCUDA2 2.0.0 provider in the user's home directory. Set CUDA_PATH to the CUDA installation. The script requires a positive CUDA receipt and compares its list through 750000 element by element with Eratosthenes. The toy inputs are independent of the main grid. Run without additional arguments for the full device pass.

```powershell
python -B -u scan.py --cpu
python -B -u scan.py
```

Compare each window with domain.log and each returned-record count, digest and sample with scan.log. The position counts use entire rectangles, including some pairs of the wrong orientation. Each hash of inputs covers the ordered pairs of unsigned 32-bit x and q, then all sixth powers in ascending order as unsigned 128-bit values. Device batches cover at most one million rows each. The record digest for a window hashes the concatenated hexadecimal digests for each batch. These batch digests hash the Python representation of the sorted list of pairs of integer offsets.

## Verification with the GPU ledger

```bash
python3 -B check.py
python3 -B witnesses.py
python3 -B multiples.py
python3 -B multiples.py --compare
```

The first command checks provenance, totals and orientation or common divisors of every reported powerful value. The next predicts those with multiplier one and y dividing x. The last two enumerate every row with y dividing x directly by writing x as a multiple of y. For each position the remaining small cofactor can be tested by trial division, integer square roots and integer cube roots. The enumeration before the comparison reads the domain code only. It does not read the recorded GPU outputs. Compare it to multiples.log before running the comparison. Numerical agreement on a subset does not independently certify the full device search or the analytic comparison.

The optional command `python3 -B orientation.py` counts exactly the positions with A smaller than C using the high word of each product and an integer comparison on ties. The final host check in check.py constructs an explicit square times cube representation for every reported powerful output.
