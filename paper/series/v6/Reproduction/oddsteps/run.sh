set -eu
g++ -std=c++17 -O3 -march=native -fopenmp ends.cpp -o ends
for p in "13 75" "15 77" "17 80" "19 82" "21 83" "23 85"; do ./ends $p 131072; done
