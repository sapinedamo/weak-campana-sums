# Upper range for two fifth-order inputs

Use Python 3.12 with assertions enabled from this directory. All dependencies are in the standard library or supplied locally.

- Run `python3 -B verify.py` for the rational bounds, the three profiles and the two enumerations of retained coefficient pairs. It compares both decompressed tables with the regenerated data. The four real mesh totals are treated as inputs in this mode.
- Run `python3 -B verify.py --real` to recompute the four mesh totals too. This produced `verify.log`.
- Add `--lists` on a writable working copy to regenerate both compressed tables. The log records SHA-256 hashes of the uncompressed CSV bytes.

The file `coefficients.csv.gz` gives the even input, the coefficients of the two fifth powers and a final indicator equal to one for retained pairs under the additional reflection assumption. The file `exceptional.csv.gz` gives the separate list of odd factors left on the smaller side after removing the powers of exact order five away from five. Its last indicator records the stronger size cutoff under the same assumption.

A coefficient pair can occur in both parity lists. The two compressed tables are necessary-condition lists for heights of at least 144.06 bits under the comparison and local hypotheses in the article. They do not certify solutions. The integer bases of the two fifth powers still have to be determined.
