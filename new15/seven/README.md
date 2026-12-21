# Odd (2,4,7) projection

Use Python 3.10 or later, with assertions enabled, in this directory.

```
python3 local.py
python3 projection.py --emit
```

The input is the R14 corner/final.csv.gz file, copied here as input.csv.gz. The program checks its uncompressed SHA-256 digest. The output projected.csv.gz has uncompressed SHA-256 digest 50201b631cbf05e750820560f7d5c3f5fbe8615b5227ea1ec716c53f48c97034. The columns are C, w, difference, sum and sum_with_S. Flags are 0 for excluded, 1 for a required fourth power of a squarefree base and 2 when a higher order still passes the necessary conditions. Flag 2 permits a fourth power where the residue allows it.

The printed statistics give the column index, total, forced fourth powers, other rows, distinct w, smallest C, largest C and count divisible by three. The union line gives the unsigned union, distinct w and unsigned intersection. Compare with accelerated.log. The local check prints e, ternary gain, excess at p at least 5 with p not dividing e and Gaussian rate above 1, in millionths. The final line uses the derivative improvement when p divides e.

For a slower check use `python3 projection.py --exact` to obtain both floors directly from 512th powers. This mode produced the same digest and counts in projection.log.
