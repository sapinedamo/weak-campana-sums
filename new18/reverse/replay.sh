#!/usr/bin/env bash
# Recheck records, regenerate the search domains, or repeat CPU enumeration.
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
case "${1:-records}" in
    records) python3 -B verify.py; exit ;;
    domains|full) ;;
    *) echo 'Use records, domains or full.' >&2; exit 2 ;;
esac
here=$PWD
old=$PWD/../../new17/six
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
cxx=(g++ -O3 -std=c++17 -fopenmp -march=native)
python3 -B "$here/projection.py" --emit > projection.log
diff -u "$here/projection.log" projection.log
"${cxx[@]}" -DPOST "$old/audit_cases.cpp" -lgmp -o old
./old 4 < "$old/cases.txt" | python3 -B "$here/audit.py" > audit.log
diff -u "$here/audit.log" audit.log
"${cxx[@]}" "$here/recount.cpp" -o recount
./recount 86 < list.txt > recount.log
diff -u "$here/recount.log" recount.log
if [[ $1 == full ]]; then
    for bits in 108 107 106; do
        "${cxx[@]}" -DBITS="$bits" "$here/paired.cpp" -o search
        ./search > "$bits.log"
        diff -u "$here/$bits.log" "$bits.log"
    done
    "${cxx[@]}" -DTOP=85 "$here/test.cpp" -lgmp -o search
    ./search 86 < list.txt > low86.log
    diff -u "$here/low86.log" low86.log
    "${cxx[@]}" -DTOP=104 "$here/test.cpp" -lgmp -o search
    ./search 0 < forced.txt > forced.log
    diff -u "$here/forced.log" forced.log
fi
echo "Reverse-difference $1 checks passed."
