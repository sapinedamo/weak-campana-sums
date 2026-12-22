# Computation guide

Use a separate working copy, GCC with unsigned 128-bit integers, Python 3.11 or later and assertions enabled. GMP and OpenMP are needed for the large CPU runs. These are fixed-parameter tests. The timings and thread counts are machine-dependent. All counts refer to the specified tests. The original GPU runs remain historical evidence.

## Paper I

The matrix examples and local price calculation are in the article. No numerical script contributes to its proofs.

## Paper II

Follow [the spacing instructions](II/README.md). The two searches made 298,511,749 and 188,452,183 candidate tests. No coprimality test was added. The rational checks bound numerical expressions in the transformed-product argument. The corresponding local inequalities require their own justification.

## Paper III

The directory unit-gap is at the root of the repository and of the downloadable package. Use the following commands from unit-gap. The three disjoint runs here use a first partition at 81 bits. The original archive also describes a partition at 83 bits.

~~~sh
g++ -std=c++17 -O3 -march=native -fopenmp audit.cpp -lgmp -o audit
export OMP_NUM_THREADS=6
./audit 81
./audit 84 81
./audit 88 84
python3 controls.py
python3 degree24.py
python3 degree48.py
python3 cutoffs.py
python3 check_records.py
~~~

Run python3 gap_profiles.py from Reproduction/III. It locates unit-gap automatically or accepts its path. The signed tests covered 2,450,885,214 cube-full noncubes below the strict 88-bit cutoff. The cube factorization test checked a larger interval of bases than required. The two positive hits give the ordered pairs (8,9) and (12167,12168). The full output is in III/checks.

For the separate signed-sum application run `python3 sum_orders.py` from [III](III). Its four rational lower margins should agree with [the log](III/checks/sum_orders.log). The program checks the numerical deductions from the imported estimates. The comparison proofs and original finite exclusion remain external inputs.

## Papers IV and VI

From Progressions run the following commands. See [parameters](Progressions/RUN.md) and [the extra ranges](Progressions/extra/RUN_extra.md). The saved logs of the six executable runs and two Python checks were compared after stripping the execution times. The comparison result is in rerun.log.

~~~sh
bash ../rerun.sh
cd earlier
python3 gains.py > gains-replay.log
diff -u gains.log gains-replay.log
g++ -std=c++17 -O3 -fopenmp small.cpp -o small
OMP_NUM_THREADS=4 ./small > small-replay.log
diff -u small.log small-replay.log
~~~

The columns in small.log give the prime, reduced exponent, exclusive binary height, tested centres and hits. The rows are the 28 historical ranges. The rational calculations in gains.py also cover the two clipped integrals used in VI. The source of the relative comparison and the order-two refinement at step five are separate mathematical inputs.

## Paper V

From V run the following commands.

~~~sh
g++ -std=c++17 -O3 check_powers.cpp -o check_powers
./check_powers > replay-new.log
diff -u replay.log replay-new.log
~~~

This checks both signs on 1,830,697 triples with exponent at least six, the two progression tests and the two arithmetic-derivative ranges. It counts the positions in the large signed fifth-power search. That full search and the extended two-pass searches on arbitrary full numbers were not rerun. See the review record for the difference between these premises.

Paper I is symbolic. The programs do not check the general comparison theorems or replace mathematical review.
