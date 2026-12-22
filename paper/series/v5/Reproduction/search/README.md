# Signed searches for (2,5,5)

Set ROOT to the checkout root. Start in a scratch copy of this directory on 64-bit Linux. Keep assertions enabled. The first input file uses the full 2,544-pair list after Corollary 21.8. The next three use v3(X) equal to 8, 7 and 6. The order-six run keeps the original 30 pairs and is independent of the subsequent one-profile calculation. Windows below 144.06 serve only to enlarge a boundary interval. Earlier reductions do not extend the theorem to those heights.

~~~sh
cmp newremaining.csv "$ROOT/paper/series/v4/Reproduction/local/newremaining.csv"
python3 -B windows.py "$ROOT/new18/five" 1190 1192 >upper.txt
for k in 8 7 6
do
  python3 -B windows.py "$ROOT/new18/five" 1152 1190 "$k" >"ord$k.txt"
done
python3 -B verify.py "$ROOT/new18/five" | cmp - audit.log
python3 -B check.py | cmp - totals.log
~~~

The independent endpoint verifier tests integer powers, with a separate prime factorization. The input columns give the even side, X, Y, lower index in eighths of a bit and the four integer bounds. The two u endpoints are half open. Both endpoints for the absolute value of the signed multiplier are admitted. Repeat the full calculation as follows.

~~~sh
g++ -O3 -std=c++17 independent.cpp -o count
g++ -O3 -std=c++17 -march=native -mprefer-vector-width=512 -fopenmp upper.cpp -o upper -lgmpxx -lgmp
export OMP_NUM_THREADS=4
for n in upper ord8 ord7 ord6
do
  ./count <"$n.txt" >fresh.control
  cmp fresh.control "$n.control"
  ./upper <"$n.txt" >fresh.out 2>fresh.err
  cmp fresh.out "$n.out"
  cmp fresh.err "$n.err"
done
python3 -B record.py | cmp - record.log
~~~

Each output gives the even side, X, Y, window count, progression count, signed position count, survivors through 83 and 251 and exact squares. The control file counts up to the signed positions independently of the masks. The record program recompiles with an extra print at the exact square predicate. It repeats every order-six row reaching this predicate and checks the adjacent squares with Python integers.
