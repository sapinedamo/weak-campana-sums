# Large five-full inputs

Use Python 3.12 with assertions enabled from this directory.

- Run `python3 -B verify.py` to check the chosen scalar estimates, the height and ratio bounds, the order charges and the coefficient budgets. For the six real enclosure integers add the option `--real`. This uses `mesh.py` on 8192 radii for the reverse map and `mesh14.py` on 16384 for the forward map.
- Run `python3 -B count.py` to construct the four relaxed coefficient lists in two orders and compare totals, subtotals and largest products. Only summaries are kept. The rows are unsigned with C even, unsigned with A even, then the corresponding signed bounds.

The assumptions are stated in the unified article. In particular these calculations do not establish the reflection hypothesis or solve the remaining equations for the bases.
