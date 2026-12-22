#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
d=$(mktemp -d)
export R18_FIVE_OUTPUT="$d"
trap 'rm -rf -- "$d"' EXIT HUP INT TERM
case "${1-}" in
  '' | --full | --real | --windows) ;;
  *) echo "usage: sh verify.sh [--full|--real|--windows]" >&2; exit 2 ;;
esac
for label in reverse forward refine extra branch; do
  python3 "$label.py" > "$d/$label.log"
  cmp "$d/$label.log" "$label.log"
  echo "Verified $label"
done
if [ "${1-}" = --full ] || [ "${1-}" = --real ]; then
  python3 arch.py > "$d/arch.log"
  cmp "$d/arch.log" arch.log
  echo "Verified archimedean integers"
fi
if [ "${1-}" = --full ]; then
  export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
  sh ../../new17/large/buildtail.sh "$d" evenA general
  python3 tail.py A 53 54 "$d/evenA" > "$d/evenA.log"
  cmp "$d/evenA.log" evenA.log
  python3 tail.py A 52 53 "$d/evenA" > "$d/evenA52.log"
  cmp "$d/evenA52.log" evenA52.log
  "${CXX:-g++}" -std=c++17 ${CXXFLAGS:--O3 -march=native -fopenmp} -DEVEN_A -DDENOM=729 ../../new17/large/tail.cpp -lgmpxx -lgmp -o "$d/A729"
  python3 tail.py A 52 53 "$d/A729" 729 > "$d/evenA729.log"
  cmp "$d/evenA729.log" evenA729.log
  python3 tail.py C 63 64 "$d/general" > "$d/evenC.log"
  cmp "$d/evenC.log" evenC.log
  python3 mixed.py > "$d/mixed.log"
  cmp "$d/mixed.log" mixed.log
  echo "Verified signed tails"
fi
if [ "${1-}" = --windows ]; then
  python3 windows.py > "$d/windows.log"
  cmp "$d/windows.log" windows.log
  echo "Verified window digests and signed counts"
fi
python3 collect.py > "$d/collect.log"
cmp "$d/collect.log" collect.log
echo "Verified final projection"
for list in refined remaining; do
  gzip -dc "$d/$list.csv.gz" > "$d/rebuilt.csv"
  gzip -dc "$list.csv.gz" > "$d/stored.csv"
  cmp "$d/rebuilt.csv" "$d/stored.csv"
  echo "Verified $list.csv.gz"
done
