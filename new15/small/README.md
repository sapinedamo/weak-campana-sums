# Small differences at five, R15

The proof is in section.tex. The argument assumes the unsigned comparisons and finite checks invoked in R14. The ratio refinement separately assumes the unsigned comparison for the displayed new profile.

Use GNU C++17 with OpenMP and GMP, 64-bit GNU/Linux, and Python 3.10 or newer. Run ./replay.sh from this directory. It checks exact agreement with the supplied logs without overwriting them. The slow step is the enumeration in four.cpp, which uses two CPU threads. For the analytic checks alone run python3 -B price.py and python3 -B verify.py --bounds-only. Leave assertions enabled.

## Exhaustive test

four.cpp generates odd five-full inputs paired by their number of orders exceeding five. Scores are integer lower bounds with denominator 6400000. The stride is asserted to be one. The columns labelled score, joined and tested count visits after the group cutoff, after the exact ratio, small common-prime and subsidiary score checks, and after the order conditions on J at three and five, respectively. The preliminary visits need not themselves be eligible pairs. The two last columns count powerful differences, then the subset with coprime inputs. Seeded smoke tests are supplementary. Exhaustion uses no sampling.

The square and cube class tables are indexed by units after removing small factors. A prime dividing the input exactly once rejects it. If the input is z and q is an odd prime, the modular quotient y = z times q inverse modulo 2^128 is exact precisely when y is at most floor((2^128-1)/q). Unsigned wraparound here implements arithmetic modulo 2^128. To reduce a 64-bit integer l at q the reciprocal floor(2^64/q) gives an estimate at most one below the true quotient. Fold the high limb using 2^64 modulo q before the second reduction. The remaining exact roots are checked by GMP.

recover.cpp cross-checks the nonprimitive hits. It factors the odd fifth-power base t below 2^20 and ranges independently over exponents 5 v_p(t) + j_p with 0 <= j_p <= 4. Only pairs sharing a prime above 131 need to be recovered. They are joined by those primes, using the unpacked power test. A hit shared across several primes is reported once at its least such prime. The two programs share some arithmetic and filtering routines. The recovery is a check of the positive hits, not an independent proof of the negative result. verify.py also factors every positive hit by ordinary trial division and checks the splits.

## Rational checks

price.py uses scalar.py and mesh.py adapted from the R14 large-height checks. The integer real certificate uses Q plus w times P in the reverse orientation and the same outward rounding rules as R14. Only the display of the approximate extra constant in prices.log uses floating point. All inequalities use rational or integer arithmetic. The script verify.py checks the order prices, cutoffs, table sizes, high bands and residue restrictions.
