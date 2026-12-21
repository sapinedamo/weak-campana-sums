#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
mode="${1:-records}"
if [[ "$mode" == "integrity" ]]; then sha256sum -c SHA256SUMS; exit; fi
if [[ "$mode" == "cpu" ]]; then
  (cd new15/bottom; g++ -O3 -march=native -fopenmp -std=c++17 bottom.cpp -lgmp -o "$tmp/bottom"
   OMP_NUM_THREADS=3 "$tmp/bottom" < rows.txt > "$tmp/bottom.log"
   python3 check.py "$tmp/bottom.log" > "$tmp/bottom.check"; diff -u check.log "$tmp/bottom.check")
  (cd new15/six; g++ -O3 -march=native -fopenmp -std=c++17 run.cpp -lgmp -o "$tmp/six"
   OMP_NUM_THREADS=3 "$tmp/six" < ranges.txt > "$tmp/six.log"; diff -u run.log "$tmp/six.log")
  bash new15/small/replay.sh
  exit
fi
if [[ "$mode" == "rebuild" ]]; then
  mkdir -p "$tmp/src/new14/corner"
  cp new14/corner/final.csv.gz "$tmp/src/new14/corner/"
  cp -R new15 "$tmp/src/"
  (
    cd "$tmp/src/new15"
    (cd seven; python3 local.py; python3 projection.py --emit > "$tmp/first"; diff -u accelerated.log "$tmp/first")
    (cd bottom; python3 build.py 81 > "$tmp/bounds"; diff -u build.log "$tmp/bounds")
    (cd corner; python3 bounds.py > "$tmp/cuts"; diff -u cuts.txt "$tmp/cuts"
     python3 recount.py > "$tmp/host"; diff -u recount.log "$tmp/host"
     python3 final.py > "$tmp/final"; diff -u final.log "$tmp/final"; python3 check.py)
    (cd six; python3 direct.py; python3 reflect.py; python3 budget.py > "$tmp/ranges"
     diff -u ranges.txt "$tmp/ranges"; python3 audit.py > "$tmp/audit"; diff -u audit.log "$tmp/audit")
    (cd large; python3 verify.py --real)
    (cd small; python3 price.py; python3 verify.py)
  )
elif [[ "$mode" != records ]]; then echo 'Choose records, integrity, rebuild or cpu.' >&2; exit 2; fi
for part in local sign; do
  (cd "new15/$part"; python3 check.py > "$tmp/$part"; diff -u check.log "$tmp/$part")
done
(cd new15/corner; python3 check.py)
(cd new15/bottom; python3 check.py)
(cd new15/six; python3 verify.py)
(cd new15/small; python3 verify.py)
python3 scripts/strata.py > "$tmp/strata"; diff -u data/strata.csv "$tmp/strata"
python3 new15/audit/ledger.py paper/Weak_Campana_Sums_R15.tex --aux new15/audit/final.aux \
 --output "$tmp/index" --overrides new15/audit/overrides.json --specialized cyclic,degree12 --strict
for f in results.tsv matrix.tsv coverage.md; do diff -q "$tmp/index/$f" "new15/audit/$f"; done
echo 'R15 records verified.'
