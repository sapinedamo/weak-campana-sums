#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
if test -e SHA256SUMS_R16; then sha256sum --quiet -c SHA256SUMS_R16; fi
python3 new16/finish.py > "$tmp/gpu"; diff -u new16/gpu.log "$tmp/gpu"
cat "$tmp/gpu"
(cd new16/seven; python3 audit.py > "$tmp/projection"; diff -u audit.log "$tmp/projection")
(cd new16/six; python3 verify.py > "$tmp/six"; diff -u verify.log "$tmp/six"; tail -1 "$tmp/six")
(cd new16/five; python3 check.py)
(cd new16/small; python3 verify.py > "$tmp/small"; diff -u verify.log "$tmp/small"; tail -1 "$tmp/small")
(cd new16/large; python3 verify.py > "$tmp/large"; diff -u verify.log "$tmp/large")
if [[ "${1:-}" == extended ]]; then
 (cd new16/pure; python3 audit.py > "$tmp/pure"; diff -u audit.log "$tmp/pure")
 (cd new16/upper; python3 bounds.py > "$tmp/cuts"; diff -u cuts.txt "$tmp/cuts"; python3 final.py > "$tmp/caps"; diff -u final.log "$tmp/caps")
fi
echo "All selected R16 evidence checks passed."
