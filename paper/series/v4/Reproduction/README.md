# Reproducing the additions to Paper II

The input manuscript M and its historical computations are pinned at [6d09ecc](https://github.com/sapinedamo/weak-campana-sums/tree/6d09ecc6be2cd8f7e31a5519e29ad70a4b81c2dc). See the [V3 programs](../../v3/Reproduction/II/) for the earlier tests used here. The tests validate statements about specified finite domains. The hypotheses identifying those domains with all remaining witnesses are mathematical inputs.

| Directory | Purpose |
| --- | --- |
| [difference](difference/) | Audit the projection for $C-A$, rebuild the 27 groups, compare complete mask counts, replay CUDA and independently test one of the highest groups on CPU. |
| [output](output/) | Complete the branch with a factor five in $J$ and test the complementary branch with a factor three in $J$. |
| [local](local/) | Check the nine dyadic costs, the reduced factor lists and the height-dependent ratio bounds. |
| [upper](upper/) | Test the upper interval on the original lists, then the two ternary-order branches on the improved lists. Two pairs are also checked directly on CUDA. |

Use a fresh checkout, keep assertions enabled and set ROOT to its absolute path. Compare the supplied checksums before regenerating anything. These short checks verify consistency of the saved records.

~~~sh
(cd difference && python3 -B check.py | diff - totals.log)
(cd local && sha256sum -c checksums.sha256)
(cd upper && python3 -B check.py | diff - totals.log && python3 -B check.py nine order | diff - extra.log)
~~~

For fresh searches, follow the individual instructions in each directory. Regenerate windows.txt and windows3.txt under output, the six named input files under upper, and newremaining.csv under local. The following independent check then verifies the endpoints, including skipped windows, by integer powers.

~~~sh
python3 -B audit_windows.py "$ROOT/new18/five" output upper local > fresh.windows
cmp fresh.windows windows_audit.log
~~~

The first two searches and the four upper intervals use the pre-existing factor lists, even for even C. Only the last two searches use the extra local saving. Their raw domains can overlap the upper tests. Counts of signed positions refer to enlarged search sets and should not be interpreted as distinct primitive solutions or added across overlapping tests. The program names, assumptions and proofs are in Sections 19–23 of the article.
