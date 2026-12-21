# Seventh orders and odd inputs

The two independent searches for seventh order at two use separate folders. The first is `new14/seven` for a difference and the second is `new14/sevenplus` for a sum. Each directory contains its own data. Execute the following commands from the relevant directory using Python 3.12 and NumPy. Keep assertions enabled.

* `python -B check.py --quick` checks the trial-division control and the stored domain and device ledgers. Dropping `--quick` reruns all 208 domain constructions and the interval calculations.
* From `seven`, `python -B retune.py` verifies both amended profiles for the two odd inputs. These profiles require the local and comparison rules in the manuscript.
* From `sevenplus`, `python -B project.py --emit` reconstructs `projection.csv.gz`. The sorted columns are C, the squarefree product y over primes other than seven of exact order seven, w = C / y^7, the eighth-bit cell i of log2 C and the first admissible cell j for log2(A/C). These are candidate smaller inputs, subject to the hypotheses of the proposition. Searching the remaining fourth-full bases is still open.
* The full device searches run with `python -B -u diff.py` and `python -B -u sum7.py` respectively. Use Windows x64, CUDA 12 NVRTC in CUDA_PATH, the NVIDIA driver and the local PrimeLabCUDA2 2.0.0 provider in the home directory. The provider is external and its prime list is checked against trial division. The device used compute capability 8.6. Compare the counts and digests in each window, ignoring timings. Full search results require these device tests in addition to the CPU checks.

The digest for a window covers little-endian unsigned 32-bit triples (x, q, allowed prefix length) followed by the ordered unsigned 128-bit C array. The returned-record digest covers the Python rendering of the sorted triples (input row, C offset, sign bit). A sign bit of one denotes addition. The initial control window has index -1 and is excluded from the main totals.
