#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"
for name in lower three two one recover
do
    g++ -O3 -std=c++17 -march=native -fopenmp "$name.cpp" -lgmp -o "$tmp/$name"
done
"$tmp/lower" 90 94 3 1 > "$tmp/lower.log"
"$tmp/lower" 94 99 3 1 > "$tmp/middle.log"
"$tmp/three" 99 103 3 1 > "$tmp/top.log"
"$tmp/two" 103 105 2 1 > "$tmp/two.log"
"$tmp/one" 105 106 1 1 > "$tmp/one.log"
"$tmp/recover" > "$tmp/recover.log"
for name in lower middle top two one recover
do
    cmp "$name.log" "$tmp/$name.log"
done
python3 -B verify.py > "$tmp/verify.log"
cmp verify.log "$tmp/verify.log"
echo 'All short-difference results match.'
