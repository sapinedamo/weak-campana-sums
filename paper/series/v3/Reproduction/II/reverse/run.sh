#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=$(printenv OMP_NUM_THREADS || echo 6)
python3 -B projection.py --emit > fresh.projection
cmp fresh.projection projection.log
g++ -O3 -std=c++17 recount.cpp -lcrypto -o recount
./recount 87 94 > fresh.recount
./recount 95 96 > fresh.high
diff -u recount.log fresh.recount
diff -u highcounts.log fresh.high
for i in 87 88 89 90 91; do
  for mode in low tail; do
    if [ "$i" = 87 ] && [ "$mode" = tail ]; then continue; fi
    flag=()
    if [ "$mode" = tail ]; then flag=(-DTAIL); fi
    g++ -O3 -std=c++17 -march=native -fopenmp -DTOP=$((i-1)) "${flag[@]}" band.cpp -lgmp -o band
    ./band "$i" <list.txt >fresh.cpu
    diff <(grep '^total ' "$mode$i.log") <(grep '^total ' fresh.cpu)
  done
done
python3 check.py
