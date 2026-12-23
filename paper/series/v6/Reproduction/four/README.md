# Even differences with the fourth-full term larger

The analytic bounds use the comparison and local hypotheses in Paper II. A comparison with former numbers alone does not exclude a range. The prime-power tests also assume the earlier small box and orientation reductions.

Run from this directory, with ROOT the absolute path to the repository. The verifier uses Python 3.10 or later with assertions enabled, NumPy and SymPy, and GCC with C++17, OpenMP and GMP. The reference charge integrator and mesh are in the original repository.

```sh
python3 -B witt.py "$ROOT" >witt.new
cmp witt.new witt.log
python3 -B ternary.py "$ROOT" >ternary.new
cmp ternary.new ternary.log
python3 -B windows.py "$ROOT" >pure.new
cmp pure.new pure.txt
python3 -B families.py "$ROOT" >families.new
cmp families.new families.log
g++ -O3 -std=c++17 project.cpp -lgmp -o project
./project "$ROOT/new18/odd/mesh.txt" >projection.new
cmp projection.new projection.log
```

In each pure window the columns are case, height index h, the two cut numerators and the half-open intervals x,X,y,Y. Case 1 is (5,0), case 2 is (0,7). Each height strip starts at h/100. The exceptional windows have three further columns, the fourth-power tag, prime p and order e on the sixth-power side. Tag 1 uses the multiplier 3^5 with a base prime to 3. Tag 2 requires 3 to divide the base. Tag 3 requires a base prime to 3. In every case the odd part of C is p^e times a sixth power. The pair p=1,e=0 means no extra factor.

## CPU replay

```sh
for k in 1 2
do
    bits=113
    if [ "$k" = 2 ]; then bits=120; fi
    g++ -O3 -march=native -std=c++17 -DTOP=$bits -fopenmp exception.cpp -lgmp -o "exc$k"
    grep "^$k " families.txt | OMP_NUM_THREADS=3 "./exc$k" >"phase$k.new"
    cmp "phase$k.new" "phase$k.log"
done
python3 -B audit.py "$ROOT" cpu >cpu-audit.new
cmp cpu-audit.new cpu-audit.log
```

The CPU test replaces the exceptional ranges of the fifth edition. That version used the offset C minus A where the test needs A minus C. Here every entry uses A plus the negative residue of C, and sampled pairs are also checked through the integer difference. The table of factors retains all collisions. The limits 113 and 120 govern the fifth-power cutoffs. The log columns after the case and h are tag, prime, order, fourth-base count, sixth-base count, positions, positive tests, primitive hits and direct cross-checks. In the independent report the row of three zero descriptors totals one case.

## Device transcript

The unchanged CUDA program is `paper/series/v5/Reproduction/gpu/split5.py`. Use the same PrimeLab environment as in V5 with `pure.txt` as the single argument. The public prime-source variant of V5 can replay the arithmetic without reproducing the original PrimeLab metadata. The following commands check the archived transcript and reconcile the two independent counts.

```sh
python3 -B audit.py "$ROOT" gpu >gpu-audit.new
cmp gpu-audit.new gpu-audit.log
```

The CPU verifier regenerates every ordered input list and its SHA-256 digest, checks the sizes independently by squarefree inversion and factors any reported powerful values. It does not emulate the GPU kernel. A printed hit with a common factor does not satisfy primitivity.

## Projection and manuscript

In each line of `projection.log`, the first number is the case. The remaining entries give the count before the comparisons, the retained count, the retained count allowing a higher odd order on the fourth-full side, the retained count divisible by three, the retained count with zero reverse charge, and the sum of the retained logarithmic indices. Both decompositions must agree on all six entries.
