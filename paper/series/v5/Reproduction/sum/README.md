# Covering windows for the odd sum

In this directory, let `ROOT` be the absolute path to the repository.
Python 3.10 or newer with assertions enabled suffices for the following
two checks.

```sh
python3 -B grid.py "$ROOT" >grid.new 2>grid-proof.new
cmp grid.new grid.txt
cmp grid-proof.new grid.log
python3 -B count.py <grid.txt >count.new 2>totals.new
cmp count.new count.txt
cmp totals.new count.log
```

Each window has columns `p h i j x X z Z` with fixed seventh power
`p^7`, lower hundredth-bit index `h`, cut numerators `i,j` over 65536
and integer intervals `[x,X)`, `[z,Z)`. The two bases must be
squarefree and coprime to `6p`. At 11 and 23 the fourth power
must be congruent to `-p^7` modulo nine. The count includes pairs
whose bases have a common factor.

The independent count rows contain `p h number_x number_z positions`.
The 232 rectangles include an empty row at `p=31`, `h=12703`.
The checks establish the covering and the number of positions.
Determining the powerful outputs requires the separate device test.

To check the logged device inputs with NumPy and SymPy, run

```sh
python3 -B digest.py >digest.new
cmp digest.new digest.txt
python3 -B check_sum.py /absolute/path/to/sums.log
```

Keep `sums.py` next to its log. The independent reconstruction uses
odd progressions, prime squares, and explicit residues at nine.
It checks every list size against the squarefree inversion and
computes the SHA-256 digest of the concatenated ordered lists of
little-endian unsigned 32-bit integers. The log validator checks
the source digest, control, list digests, table sizes and any
reported powerful output. It does not reexecute the CUDA filter.

To repeat the projected counts after the odd sum exclusion at 126.75
bits and the odd difference exclusion at 144.290 bits, run `sh post.sh "$ROOT" /absolute/path/to/odd` and compare the
output with `post.log`. This step uses the two C++17 enumerations and
the ternary charges of the odd projection, with GMP development
headers installed. It assumes the two finite tests and the comparisons of Paper II.
