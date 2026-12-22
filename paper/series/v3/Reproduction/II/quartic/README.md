# The odd difference at the upper endpoint

Run `sh run_tiles.sh` on Linux with Python 3, GCC with unsigned 128-bit integers and OpenMP, and GNU sed. Set OMP_NUM_THREADS to change the number of CPU threads. This repeats the three finite checks, the small control, the independent counts by residue class and the rational bounds.

Run `python3 check_slice.py` to check the bounds and the stored counts alone. To include the small control, supply the executable as the first argument. The control compares 259,999 small pairs with an independent enumeration of powerful numbers allowing all cube multipliers. Of these pairs, 139 pass the single-factor test before checking coprimality.

Each line of a tile log records the left endpoint of a block, sign and residue modulo 9 of W, followed by the counts of marked integers, input pairs, pairs passing the four array tests, coprime pairs among these, and pairs having two powerful odd parts. Blocks include 16,000,000 consecutive integers except when shortened at the right endpoint of a tile. Each file has 16 lines. Of the 49,317,261,726 input pairs, 1,246,285 passed the array tests, 1,149,594 of those were coprime and none had two powerful odd parts.

The first tile was run as the first four complete blocks of a wider scan. Each block builds its own arrays. The upper cutoff for the squarefree sieve may be larger in the wider scan, which leaves every entry used in these four blocks unchanged. The replay script computes the four blocks alone.

The computation tests only the specified rectangles. Using it as a global upper bound for the odd difference also requires the two comparisons and the reduction to powers cited in the paper.
