#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
if [[ $# -eq 0 ]]; then set -- all; fi
export PYTHONDONTWRITEBYTECODE=1
function check_folder {
  local directory=$1
  shift
  (
    cd "new14/$directory"
    for file in "$@"; do
      echo "Running $directory/$file"
      if [[ $file == quick ]]; then
        python3 -B check.py --quick
      else
        python3 -B "$file.py"
      fi
    done
  )
}
case "$1" in
  grids) check_folder grid check exact; check_folder signed check ;;
  lower) check_folder lower bounds check ;;
  upper) check_folder biga verify check audit ;;
  sum) check_folder sum bound check ;;
  seven) check_folder seven quick retune; check_folder sevenplus quick ;;
  projection) check_folder sevenplus refine coherent; check_folder corner bounds final check ;;
  five) check_folder small verify; check_folder large verify count ;;
  all) for part in grids lower upper sum seven projection five; do bash verify-r14.sh "$part"; done ;;
  *) echo "Choose all, grids, lower, upper, sum, seven, projection or five"; exit 1 ;;
esac
echo "$1 completed."
