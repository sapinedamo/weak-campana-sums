# Three-term progressions of powerful integers

These checks concern the minimum positive step and equality at step 24. They use Python 3.11 or later and a GNU C++17 compiler with OpenMP and unsigned 128-bit integers. Keep assertions enabled. Run from this directory in the repository.

~~~sh
python3 replay.py
OMP_NUM_THREADS=4 python3 replay.py --full
~~~

The first command repeats the rational checks, reconstructs domain counts, verifies coverage against the recorded integer columns, and runs two independent controls. The second also performs every coefficient-pair and complementary search for the minimum and equality. It may take considerably longer. The driver uses temporary executables and leaves the recorded logs unchanged. An optional --root argument locates a separate checkout containing paper/series/v6 and paper/series/v8.

## Analytic certificates

The files bounds.log and extend.log come from bounds.py and extend.py in paper/series/v6/Reproduction/progress. They give the 30 strict height cuts for steps below 24 and two additional cuts at equality. The line structure is step, common divisor, binary cut H, and an upper enclosure in units of 1/100000. For (24,4) the analytic cut is 50 and the actual search uses 64. The transfer.log file records the independent scalar and variable-gap evaluation by paper/series/v8/Reproduction/progress/transfer.py.

The affine.py script checks both dyadic profiles independently of the subdivision into eight bins. It carries exact values and right derivatives of the propagation expressions and stops at each first crossing. In affine.log, claimed and minimum are in units of 1/128. The latter is the minimum of this lower-bound algorithm, not necessarily the actual gain of a local integral. The 63 tests cover 626 closed intervals including singleton cases.

The arithmetic scripts check numerical consequences. The spectral input remains Theorem 10.2 and Lemma 10.3 of the OpenAI preprint cited in the article. The counted Witt computation gives a separate route to fixed-step finiteness and is absent from the minimum argument.

## Finite certificate

The parameter files and the paired searches pairs.cpp and eq.cpp come from paper/series/v6/Reproduction/progress. A row lists d, the common divisor a, the strict binary cut H for the reduced centre, and the coefficient cutoff K. The driver checks that every pair (d,a) with 1 ≤ d ≤ 24, a in {1,4,9} and a dividing d occurs exactly once in the principal search and that all its intervals cover the analytic cut.

- initial.log, even.log and odd.log give the bounded pairs below step 24. The corresponding complementary logs are initial_tail.log, tail.log and ends.log.
- eq.log and eq_tail.log cover the two reduced cases at equality. The retained pair corresponds to 1,25,49. The test control.log finds the same example at a smaller cutoff.
- uniform.log and uniform_tail.log repeat all principal rows with H below 64 at the common cut. The file odd64.log covers the odd complementary ranges through that cut. The corresponding bounded pairs are contained in the larger odd searches.
- audit.log, uniform_audit.log, equality.log and odd_count.log record the independent counts from audit.py, equality.py and odd_count.py. The latter reconstructs the odd domains with the multiplier as the outer variable. The driver compares these counts with the first seven columns of ends.log.
- The large odd endpoint tests use paper/series/v6/Reproduction/oddsteps/ends.cpp. Their log records step, binary cut, coefficient cutoff, largest base, coefficient count, raw count, admitted count, survivors of the initial prime tests, survivors after the opposite endpoint, hits and elapsed seconds. Only the elapsed seconds vary between runs.

The source tail_checked.cpp differs from the earlier tail.cpp in its test at position 2. For a generated upper endpoint, the old test inspected the lower endpoint twice. The corrected branch tests the lower endpoint and then the centre. An omitted test could admit an extra candidate but could never reject a valid progression. The control in control_tail.log uses d=22, a=1, H=16, K=4. The lower term 81 passes and the centre 103 fails when the generated upper endpoint is 125. This is the sole visit to the second test. All production rows use the corrected branch in the full replay.

The independent control direct.cpp lists all 72,767,527 powerful numbers through 2^50 + 23, using only squarefree cubes times squares. The first product beyond the cutoff is at most four times the cutoff, so the integer loops fit in 64 bits. Among 506 pairs whose upper member is below 2^50 and whose distance is at most 24, precisely one extends to a progression. The list uses roughly 0.6 GiB of populated storage. This check overlaps the other searches and should not be added to their totals.
