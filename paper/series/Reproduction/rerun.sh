set -eu
export OMP_NUM_THREADS=4
check() {
  expected="$1";shift
  "$@" > "$expected.new" 2>&1
  diff -u <(sed 's/, seconds=.*//' "$expected") <(sed 's/, seconds=.*//' "$expected.new") || exit 1
  echo "PASS $expected"
}
g++ -O3 -march=native -std=c++17 -fopenmp better.cpp -o better
check pell.log python3 pell.py
check d6better.log ./better 6 67 8192
check d7better.log ./better 7 69 8192
cd extra
g++ -O3 -march=native -std=c++17 -fopenmp eleven.cpp -o eleven
g++ -O3 -march=native -std=c++17 -fopenmp twelve.cpp -o twelve
check bounds.log python3 bounds.py
check twelve-odd.log ./twelve 12 67 8192
check twelve-even.log ./twelve 3 67 8192
cd ..
check d10better.log ./better 10 76 16384
cd extra
check eleven.log ./eleven 11 77 16384
