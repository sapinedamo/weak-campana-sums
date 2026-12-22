#!/bin/sh
# Syntax: sh post.sh /path/to/repository /path/to/odd
# This check assumes the sum exclusion at 126.75 and the difference at 144.290 bits.
set -eu
root=$(CDPATH= cd -- "${1:?repository root}" && pwd)
odd=$(CDPATH= cd -- "${2:?directory of odd projection sources}" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
cp "$root/new18/odd/mesh.txt" .
python3 -B "$odd/charge.py" "$root" >charge.txt
for p in odd audit
do
    # Replace only the active limits for both odd cases, leaving previous family
    # cutoffs unchanged.
    sed -e 's/144300,127480/144290,126750/g' -e 's/137860,117500/137852,117134/g' "$odd/$p.cpp" >"$p.cpp"
    g++ -std=c++17 -O3 "$p.cpp" -lgmp -o "$p"
    "./$p" <charge.txt >"$p.log"
done
cmp odd.log audit.log
cat odd.log
