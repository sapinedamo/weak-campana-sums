# R17 projection for the difference at (2,4,7)

This directory covers the analytic and integer projection **before** the new device searches. It assumes Rule S and the comparison hypotheses in the paper. In this orientation the dihedral fibres have no real lines. The inverse Gaussian comparison already has all eight real lines. The R16 reflected sum remains excluded under S.

## Reproduction

From the repository root, use Python 3.10 or newer with assertions enabled. Only the standard library is needed. The scripts import the checked R14–R16 formulas from sibling directories and read the R16 table in data.

```sh
python3 -B new17/seven/project.py --emit
python3 -B new17/seven/audit.py
```

The first command regenerates projected.csv.gz. Its decompressed CSV has SHA-256
`3c98945b4d7c4593fcf4d2a2703a676750f456b9163a199ea0b2fd643478555c`.
The input CSV has SHA-256
`9b29e7f6a86b4417e7eaed1a3b16609f35d30aa1c25d92a7be0c32150cb14d5a`.
The accompanying project.log and audit.log record the checks.

## Change since R16

| Difference class | R16 | R17 before device checks |
|---|---:|---:|
| All | 43,796 | 43,465 |
| Requires a squarefree fourth-power base | 23,183 | 23,005 |
| May retain higher fourth-full prime orders | 20,613 | 20,460 |
| C divisible by three | 14,171 | 13,861 |
| w equals one and C is one modulo four | 18,873 | 18,770 |
| Ordinary sum, retained for comparison | 44,094 | 44,094 |
| Sum under S | 0 | 0 |

The two sum flags keep the R16 values. A zero difference flag rules out that input. Flag one requires W = 1 and flag two leaves W unrestricted. All positive flags express necessary conditions. The projection eliminates 331 inputs, including 310 multiples of three, and forces W = 1 on 64 additional inputs.

The descent in section.tex uses inversion under local inertia at exact seventh order at three. At the long targets the dyadic and higher prime comparisons are unchanged. The ternary derivative bound rises from 5/2 to 3. The best new ternary charge in the displayed table is 2.082349 bits with its own slope and constant. Each test keeps these quantities together.

- bounds.py encloses all constants with rationals, including the new scalar overlap at ratio five.
- project.py uses a 1/16384 grid, the exact archimedean product and directed integer bounds for all roots and logarithms.
- audit.py checks ordering, unchanged columns, integer maxima and all 395 changed flags. Its independent 60-digit arithmetic checks the archimedean evaluations using the same local costs. The directed computation supplies the proof.

## Independent partner checks

[partner-audit.md](partner-audit.md) records the independent generation of all 66 device packet hashes and the sequential CPU controls for both generated kernels. These checks also document the additional build requirements for the controls.
