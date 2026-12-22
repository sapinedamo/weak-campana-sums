#!/usr/bin/env bash
# Verify recorded R17 evidence. Full native and CUDA replays are in the component notes.
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2
mode="${1:-records}"
case "$mode" in records|domains|extended) ;; *) echo "Use records, domains or extended." >&2; exit 2 ;; esac
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
checklog() {
    local file="$1"
    shift
    "$@" > "$tmp/fresh"
    diff -u "$file" "$tmp/fresh"
    echo "Matched $file"
}
if [[ "$mode" != domains ]]; then
    sha256sum -c --quiet SHA256SUMS
    bash verify.sh records > "$tmp/r15"
    tail -1 "$tmp/r15"
    bash verify16.sh > "$tmp/r16"
    tail -1 "$tmp/r16"

    python3 new17/device_hashes.py
    checklog new17/seven/audit.log python3 new17/seven/audit.py
    checklog new17/lower/check.log python3 new17/lower/check.py
    cat "$tmp/fresh"
    checklog new17/top/check.log python3 new17/top/check.py
    cat "$tmp/fresh"
    python3 new17/paired/squares_check.py
    python3 new17/nonprimitive/verify.py --gpu-log new17/lower/pure.log
    (cd new17/six; sha256sum --quiet -c SHA256SUMS; checklog verify.log python3 verify.py)
    (cd new17/large; python3 focus.py > "$tmp/five"; checklog replay.log python3 replay.py)
    python3 scripts/intervals17.py
    python3 new15/audit/ledger.py paper/Weak_Campana_Sums_R17.tex --aux new17/audit/final.aux \
        --output "$tmp/index" --baseline new15/audit/results.tsv --overrides new17/audit/overrides.json \
        --specialized cyclic,degree12 --strict
    for f in results.tsv matrix.tsv coverage.md; do diff -q "$tmp/index/$f" "new17/audit/$f"; done
fi
if [[ "$mode" != records ]]; then
    checklog new17/lower/packets.log python3 new17/lower/domain.py
    checklog new17/seven/partner_audit.log python3 new17/seven/partner_audit.py
    checklog new17/seven/kernel_audit.log python3 new17/seven/kernel_audit.py
    checklog new17/seven/project.log python3 new17/seven/project.py
    checklog new17/paired/audit.log python3 new17/paired/audit.py --counts-only
    checklog new17/paired/direct.log python3 new17/paired/audit.py --controls-only
    python3 new17/paired/squares_check.py --rebuild-masks
    g++ -O3 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=undefined new17/top/recount.cpp -lgmp -lcrypto -o "$tmp/recount"
    checklog new17/top/recount.log "$tmp/recount"
    (cd new17/large; python3 verify.py --real > "$tmp/meshes"; python3 replay.py --controls > "$tmp/controls"; checklog windows.log python3 replay.py --windows)
fi
echo "Selected R17 checks passed ($mode)."
