#!/bin/sh
set -eu
cd "$(dirname "$0")"
: "${CXX:=g++}"
: "${CXXFLAGS:=-O3 -march=native -fopenmp}"
case "$($CXX -dumpmachine)" in
 x86_64*) CXXFLAGS="$CXXFLAGS -mprefer-vector-width=512" ;;
esac
dest="${1:-.}"
shift || true
for name in "$@"; do
 case "$name" in
  pure) flag=-DPURE ;;
  general) flag= ;;
  evenA) flag=-DEVEN_A ;;
  den*) flag="-DDENOM=${name#den}" ;;
  *) exit 2 ;;
 esac
 "$CXX" -std=c++17 $CXXFLAGS $flag tail.cpp -lgmpxx -lgmp -o "$dest/$name"
done
