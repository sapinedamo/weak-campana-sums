#!/usr/bin/env bash
# Check recorded evidence, rebuild numerical domains or run both. Each long search has a separate replay.
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2
mode="${1:-records}"
case "$mode" in records|domains|extended) ;; *) echo "Use records, domains or extended." >&2; exit 2 ;; esac
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
compare() {
    local file="$1"
    shift
    "$@" > "$tmp/fresh"
    diff -u "$file" "$tmp/fresh"
    echo "Matched $file"
}
if [[ "$mode" != domains ]]; then
    sha256sum -c --quiet SHA256SUMS
    bash verify17.sh records > "$tmp/r17"
    tail -1 "$tmp/r17"
    python3 scripts/intervals18.py
    python3 new15/audit/ledger.py paper/Weak_Campana_Sums_R18.tex --aux new18/audit/final.aux \
        --output "$tmp/index" --baseline new15/audit/results.tsv --overrides new18/audit/overrides.json \
        --specialized cyclic,degree12 --strict
    for f in results.tsv matrix.tsv coverage.md; do diff -q "$tmp/index/$f" "new18/audit/$f"; done
    python3 new18/device_hashes.py
    compare new18/gpu/check.log python3 new18/gpu/check.py
    compare new18/direct/bounds.log python3 new18/direct/bounds.py
    compare new18/direct/audit.log python3 new18/direct/audit.py
    (cd new18/odd; compare search.log python3 audit.py search.log)
    bash new18/reverse/replay.sh records
    sh new18/five/verify.sh
fi
if [[ "$mode" != records ]]; then
    g++ -O3 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=undefined new18/gpu/recount.cpp -lgmp -lcrypto -o "$tmp/recount"
    compare new18/gpu/recount.log "$tmp/recount"
    compare new18/direct/wide.txt python3 new18/direct/windows.py 11400 12100
    compare new18/direct/domain.log python3 new18/direct/audit.py --domain
    (cd new18/odd
     compare grid.txt python3 grid.py
     compare mesh.txt python3 mesh.py
     compare validate.log python3 validate.py
     for casefile in projection recount; do
       g++ -O3 -std=c++17 "$casefile.cpp" -lgmp -o "$tmp/odd"
       compare "$casefile.log" "$tmp/odd" < ../../new17/six/cases.txt
     done
     g++ -O3 -std=c++17 -fopenmp checks.cpp -lgmp -o "$tmp/oddchecks"
     compare checks.log "$tmp/oddchecks")
    bash new18/reverse/replay.sh domains
    compare new18/five/arch.log python3 new18/five/arch.py
fi
echo "Selected R18 checks passed ($mode)."
