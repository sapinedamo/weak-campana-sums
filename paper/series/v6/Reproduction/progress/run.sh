#!/usr/bin/env bash
# Run from the directory containing this file. Preserve all reference logs.
set -eu
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-3}"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
python3 -B bounds.py > "$work/bounds.log"
cmp "$work/bounds.log" bounds.log
g++ -std=c++17 -O3 -march=native -fopenmp pairs.cpp -o "$work/pairs"
g++ -std=c++17 -O3 -march=native -fopenmp tail.cpp -o "$work/tail"
for name in control initial even odd uniform; do
    "$work/pairs" < "$name.txt" > "$work/$name.log"
    cmp "$work/$name.log" "$name.log"
done
for name in initial even uniform; do
    ref="${name}_tail.log"
    if [ "$name" = even ]; then ref=tail.log; fi
    "$work/tail" < "$name.txt" > "$work/$ref"
    cmp "$work/$ref" "$ref"
done
"$work/tail" < odd64.txt > "$work/odd64.log"
cmp "$work/odd64.log" odd64.log
python3 -B audit.py > "$work/audit.log"
cmp "$work/audit.log" audit.log
python3 -B audit.py --uniform > "$work/uniform_audit.log"
cmp "$work/uniform_audit.log" uniform_audit.log
python3 -B odd_count.py > "$work/odd_count.log"
cmp "$work/odd_count.log" odd_count.log
printf '%s\n' 'All relative bounds and CPU logs in this directory agree. Check the large odd endpoint scans separately.'

python3 -B extend.py | cmp - extend.log
g++ -std=c++17 -O3 -march=native -fopenmp eq.cpp -o "$work/eq"
"$work/eq" <eq.txt | cmp - eq.log
"$work/tail" <eq.txt | cmp - eq_tail.log
python3 -B equality.py | cmp - equality.log
