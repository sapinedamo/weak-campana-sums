#!/bin/sh
set -eu
cd "$(dirname "$0")"
: "${OMP_NUM_THREADS:=4}"
export OMP_NUM_THREADS
exe=$(mktemp /tmp/q246.XXXXXX)
trap 'rm -f "$exe"' EXIT
g++ -std=c++17 -O3 -fopenmp -march=native square_slice.cpp -o "$exe"
"$exe" 72386419205 72450419204 8248307 8265478 > tile0.log
"$exe" 72450419205 72511964055 8254026 8265478 > tile1.log
"$exe" 72511964056 72574818110 8259272 8265478 > tile2.log
for f in tile0.log tile1.log tile2.log; do
  sed -i '/^total /d' "$f"
done
python3 check_slice.py "$exe"
