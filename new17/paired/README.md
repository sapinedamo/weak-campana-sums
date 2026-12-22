# Splitting the difference at (2,4,6)

For odd coprime $N,T$ the two factors $N-T$ and $N+T$ have gcd two. Their product is powerful precisely when both odd parts are powerful. The [proof](section.tex) uses this criterion in two complementary calculations.

| Domain | Generating data | Output | Independent checks |
| --- | --- | --- | --- |
| Pure cubes N and T = x² | [cornacchia.cpp](cornacchia.cpp) | [count.log](count.log) | [Residues and representations](audit.md) |
| Other cube-full N and T = x² | [cubes.cpp](cubes.cpp) | [cubes.log](cubes.log) | [Residues and representations](audit.md) |
| N = y³ and T = k³u² with k > 1 in the upper band | [squares.cpp](squares.cpp) | [squares.log](squares.log) | [Upper band checks](squares-audit.md) |

The first two searches cover all odd cube-full N strictly between 1 and 320000³. They lift congruences and use the Euclidean algorithm to enumerate the representations $N=x^2+dz^2$. The last search uses all eligible y in the band starting at 108.861 bits and a compressed table of odd powerful values. Table collisions can only increase the number of exact checks. The [other upper-band calculation](../top/README.md) handles nonsquares A.

## Native replay

From this directory use GNU C++17 with OpenMP, unsigned 128-bit arithmetic and assertions enabled. The last run needs more than 1 GiB of memory. The checks below compare full deterministic transcripts. Each argument-free executable uses its entire domain.

~~~bash
set -e
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
export OMP_NUM_THREADS=2
for name in cornacchia cubes squares; do
    g++ -O3 -march=native -std=c++17 -fopenmp "$name.cpp" -o "$tmp/$name"
    "$tmp/$name" > "$tmp/$name.log"
done
diff -u count.log "$tmp/cornacchia.log"
diff -u cubes.log "$tmp/cubes.log"
diff -u squares.log "$tmp/squares.log"
~~~

In the first two logs each row gives the base interval, number of half-residues, admissible quadratic data, unit roots, hits on the left factor, hits on both factors and sum of the accepted left bases. The mixed case also reports the number of cube-full inputs. In the third log the columns after the two limits on k count admissible rows, pairs, prime-mask survivors, table hits, exact tests passing for the factor of dyadic order one, pairs passing both tests and primitive pairs.
