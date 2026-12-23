# The two queues for the (2,4,7) difference

Run from the repository root with Python 3.9 or later and assertions enabled.

    python3 -B paper/series/v12/Reproduction/queues/check_invariants.py

This verifier reads the existing transcripts and CSV file and compares
the program digests with the archived digests. It neither imports the
search programs nor constructs the partner domain. The output is recorded
in check_invariants.log.

- Each padded block contains eight words of 32 slots. The inverse map
  recovers a progression and a unique index in it, including a final
  partial word. The verifier checks every possible final-block length.
  For each word the two output masks are disjoint. Their accumulated
  counts cannot exceed the padded length, so atomic rank reservations
  from opposite ends cannot overlap. Reading the queues after the first
  kernel has completed avoids dependence on insertion order.
- Write t for a residue modulo p² and v for t⁴ modulo p². At fixed t,
  the only distinctions on c used by the live and strip tests are c=v,
  c≡v modulo p, and c≡0 modulo p. The set {v, v+p, 0, p, 1, 2} modulo p²
  represents all feasible combinations, three for p dividing t and
  four otherwise. The step translates the full residue ring. The check
  covers each t, for all primes from 7 through 127, without using any
  search coordinate.
- The list of eligible rough factors is counted by Legendre's recurrence.
  The test also checks all pairs of unit residues for both character
  encodings, all packed digit positions in use, the limb bounds and
  boundary examples for the inverse division test.

The archive has aggregate counts and digests of returned lists. It does
not provide the raw result list for this verifier. A successful check
validates arithmetic invariants and agreement of the stored records.
The exhaustive conclusion still relies on the recorded runs, the domain
arguments and their mathematical premises.
