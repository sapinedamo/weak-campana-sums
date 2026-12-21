#!/usr/bin/env bash
# GNU C++17 on a 64-bit Linux host with GMP, Bash and Python 3.
set -eu
cd "$(dirname "$0")"
root=$(mktemp -d)
trap 'rm -rf "$root"' EXIT
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
for test in edge many bands twist twist43; do
  g++ -std=c++17 -O3 -fopenmp "$test.cpp" -lgmp -o "$root/$test"
  "$root/$test" > "$root/$test.log"
  diff -u "$test.log" "$root/$test.log"
done
python3 verify.py
