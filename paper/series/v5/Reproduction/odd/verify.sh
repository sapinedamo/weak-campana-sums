#!/bin/sh
# Usage: sh verify.sh /path/to/Weak_Campana_repository
set -eu
src=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
root=$(CDPATH= cd -- "${1:?Provide the repository root}" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
python3 -B "$src/charge.py" "$root" >charge.txt
cmp charge.txt "$src/charge.txt"
python3 -B "$src/cut.py" "$root" >cut.log
cmp cut.log "$src/cut.log"
cp "$root/new18/odd/mesh.txt" .
python3 -B "$root/new18/odd/validate.py" >validate.log
cmp validate.log "$root/new18/odd/validate.log"
for program in odd audit
do
    g++ -std=c++17 -O3 "$src/$program.cpp" -lgmp -o "$program"
    "./$program" <charge.txt >"$program.log"
    cmp "$program.log" "$src/odd.log"
done
cat odd.log
