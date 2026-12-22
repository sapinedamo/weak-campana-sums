#!/usr/bin/env bash
# Full CPU replay of the R17 (2,4,6) supplement.
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"
export PYTHONDONTWRITEBYTECODE=1
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
build() {
    local source=$1 target=$2
    shift 2
    g++ -std=c++17 -O3 -march=native -fopenmp "$@" "$source.cpp" -lgmp -o "$tmp/$target"
}
python3 -B verify.py >"$tmp/verify.log"
cmp verify.log "$tmp/verify.log"
for name in counts audit_cases; do
    build "$name" "$name"
    "$tmp/$name" < cases.txt > "$tmp/$name.log"
    cmp "$name.log" "$tmp/$name.log"
    build "$name" "post_$name" -DPOST
    "$tmp/post_$name" < cases.txt > "$tmp/post_$name.log"
    cmp "post_$name.log" "$tmp/post_$name.log"
done
python3 -B exports.py "$tmp/post_audit_cases" > "$tmp/exports.log"
cmp exports.log "$tmp/exports.log"
for name in audit audit7 audit_lower; do
    python3 -B "$name.py" >"$tmp/$name.log"
    cmp "$name.log" "$tmp/$name.log"
done
for name in run run7; do
    build "$name" "$name"
    build "$name" control -DCONTROL
    "$tmp/control" >>"$tmp/control.log"
done
cmp control.log "$tmp/control.log"
build run witness -DWITNESS
awk '$1!="A" || (($4==670 || $4==675) && $5==1 && $6==0)' ranges.txt |
    OMP_NUM_THREADS=1 "$tmp/witness" >"$tmp/witness.log" 2>"$tmp/examples.log"
cmp examples.log "$tmp/examples.log"
"$tmp/run" < ranges.txt >"$tmp/scan.log"
"$tmp/run7" < ranges7.txt >"$tmp/scan7.log"
cmp scan.log "$tmp/scan.log"
cmp scan7.log "$tmp/scan7.log"
for cap in 91 95 101 107; do
    case $cap in
        91) src=base ;;
        95) src=fast2 ;;
        *) src=fast3 ;;
    esac
    build "$src" "kernel$cap" "-DTOP=$cap"
    build "$src" control "-DTOP=$cap" -DCONTROL
    "$tmp/control" >> "$tmp/control_lower.log"
done
cmp control_lower.log "$tmp/control_lower.log"
while read -r a b cap; do
    "$tmp/kernel$cap" "$a" "$b" < lower.txt > "$tmp/low$a.log"
    cmp "low$a.log" "$tmp/low$a.log"
done <<'BLOCKS'
664 720 91
720 721 95
721 752 95
752 768 101
768 784 101
784 800 101
800 816 107
816 832 107
832 848 107
BLOCKS
build shape control -DCONTROL
"$tmp/control" >"$tmp/control_shape.log"
cmp control_shape.log "$tmp/control_shape.log"
build shape shape5
build shape shape13 -DCOEFF=13
build shape shapepure -DCOEFF=1
for tag in "" 5 13 pure quarter; do
    if [[ -z $tag ]]; then
        python3 -B audit_shape.py > "$tmp/audit_shape.log"
    else
        python3 -B audit_shape.py "$tag" > "$tmp/audit_shape$tag.log"
    fi
    cmp "audit_shape$tag.log" "$tmp/audit_shape$tag.log"
    source_tag=${tag:-5}
    if [[ $source_tag == quarter ]]; then source_tag=pure; fi
    "$tmp/shape$source_tag" < "shape$tag.txt" > "$tmp/shape$tag.log"
    cmp "shape$tag.log" "$tmp/shape$tag.log"
done
echo "All R17 six-full checks reproduced."
