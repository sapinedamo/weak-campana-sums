#!/usr/bin/env bash
set -euo pipefail
sourcefile=$(realpath "${1:-frontier.cu}")
dir=$(cd "$(dirname "$0")" && pwd)
temp=$(mktemp -d)
trap 'rm -rf "$temp"' EXIT
sed '/^#include <cuda_runtime.h>/d; /^int main(/,$d' "$sourcefile" > "$temp/kernel.h"
cp "$dir/cpu-shim.h" "$dir/frontier-audit.cpp" "$temp/"
g++ -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=all "$temp/frontier-audit.cpp" -o "$temp/frontier-audit"
"$temp/frontier-audit"
g++ -std=c++17 -O3 -march=native -fopenmp "$dir/first32.cpp" -lgmp -o "$temp/first32"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-6}"
"$temp/first32" 84
"$temp/first32" 88
