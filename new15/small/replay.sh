#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
build="$(mktemp -d)"
trap 'rm -rf "$build"' EXIT
g++ -O3 -std=c++17 -march=native -fopenmp four.cpp -lgmp -o "$build/four"
g++ -O3 -std=c++17 -march=native recover.cpp -lgmp -o "$build/recover"
python3 -B price.py >"$build/prices.log"
diff -u prices.log "$build/prices.log"
OMP_NUM_THREADS=2 "$build/four" 90 100 4 1 | tee "$build/four.log"
diff -u four.log "$build/four.log"
"$build/recover" | tee "$build/recover.log"
diff -u recover.log "$build/recover.log"
python3 -B verify.py | tee "$build/verify.log"
diff -u verify.log "$build/verify.log"
