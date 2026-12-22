# Even differences in Paper II

The programs use Python 3.10 or later, a C++17 compiler with unsigned 128-bit integers and GNU MP headers and libraries. Keep all assertions enabled. From this directory set ROOT to the repository root, then run the commands below. The Python programs read new18/direct/bounds.py and its dependency new17/six/core.py.

~~~sh
python3 -B five_windows.py "$ROOT/new18/direct" > five_windows.log
python3 -B new_witt.py "$ROOT/new18/direct" > new_witt.log
python3 -B extra_ternary.py "$ROOT/new18/direct" > extra_ternary.log
python3 -B extra_windows.py "$ROOT/new18/direct" > extra_windows.log
g++ -O3 -std=c++17 five_exception.cpp -lgmp -o five_exception
./five_exception < five_windows.txt > five_exception.log
python3 -B five_counts.py five_exception.log > five_counts.log
./five_exception < extra_windows.txt > extra_exception.log
python3 -B five_counts.py extra_exception.log extra_windows.txt > extra_counts.log
~~~

The integer scans address only the exceptional shape C=2^n 5^7 y^6. The two cases in the files are (m,n)=(5,0),(0,7). Each line of five_windows.txt gives the case, lower log height in thousandths, two ratio numerators with denominator 65536 and half-open ranges for x and y. The end of each height strip is 20 thousandths above its start. In extra_windows.txt the width is 10 thousandths. Candidate endpoint approximations are followed by rigorous comparisons before any values are written.

The CPU code adapts the character test in paper/series/v3/Reproduction/II/reverse/shape.cpp to the odd difference A-C below 2^120. It uses a smaller-factor threshold 2^24 and reduces 128-bit values directly for each packed group. Its first two records count the tables and controls. Each strip record gives the case, lower log height in thousandths, numbers of admissible x and y separately, and their product. The two final records give the case, total x count, total pairs, powerful hits and primitive powerful hits. All strip counts are checked independently by Möbius inversion over the allowed residue classes. Neither scan addresses the pure shapes C=2^n y^6.

The directed comparison checks in new_witt.py concern additional analytic bounds at n=7. They use a separate profile and enter only the extension from 118.34 through 118.59, excluding the right endpoint. The scans themselves are elementary finite statements. Deducing exclusions for the Diophantine problem requires the hypotheses on the prior comparisons, local rules and earlier height bounds stated in the paper.
