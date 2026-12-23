# Averaged reflection and weak Campana sums with a powerful entry

Santiago Pineda Montoya · Research manuscript · 23 December 2026 · Revision 13

[Manuscript](II_Reflection.pdf) · [Main results](Main.tsv) · [Proof index](Audit.tsv) · [Logical dependencies](Dependencies.tsv) · [File digests](SHA256SUMS)

This revision concerns the reflection manuscript alone. It preserves the other five manuscripts in the preceding edition. The two primitive signatures (2,4,6) and (2,5,5) remain open. No upper endpoint has been improved in this revision.

## Scope of the results

| Result | What the argument establishes | What is needed |
| --- | --- | --- |
| Theorems A and K | Averaged reflection for the common profile and a criterion for independent orders | The cited filtered volume and local results, the prescribed compatible metrics and the arithmetic estimates. The uncorrected independent-order statement has a mass condition. |
| Theorem C, Lemmas 15.1 and 15.4 | For distinct full inputs with maximum M the gap exceeds M^(3/50) at (4,6) or M^(3/40) at (5,5), also with common factors | The cited rational spectral theorem and the product argument, followed by 1,773,241,864 finite tests. No input from Proposition E.1. |
| Proposition E.1, first part | The signed primitive boxes below 83 and 87 bits are empty for (4,6) and (5,5), respectively | Computer-assisted. Both passes, including the archived device outcomes, enter the proof. No comparison or reflection is used for these two boxes. |
| Proposition E.1, second part | For a powerful difference of coprime five-full inputs A greater than C, one must have A greater than 6C | The reverse comparison in Proposition E.4, local estimates, the proved common-profile rule and the stated computations. The exact fifth powers in this range are tested directly. The global equal-exponent theorem and its elliptic input are unnecessary for this step. |
| Lemma F.16 and Lemma G.13 | A shorter route to the initial orientation at seven and explicit pre-projection tests at six | Only the relevant sign and orders. The sum uses reflection. The comparison and local requirements at the specified profiles still apply. The order-nine test includes job 11-11. |
| Lemma G.14 | Independent factor test for the three even fourth-power orders and the specified reverse range | Finite integer computation without odd-prime charge cutoffs. It is limited to even fourth powers and odd sixth powers in the stated rectangles. |
| Theorems B, G, H and I and their consequences | Exclusions and reductions on their stated domains | The individual spectral, local, coverage and calculation requirements of Section 2 and the cited results. These statements have not been converted to unconditional classifications. |
| Proposition F | An effective bound from counted Witt, independent of reflection | The cited counted comparison and its stated application. It is not an exclusion of the two open signatures. |

The same fifth-power reference has two uses. The short-difference calculation uses the Gaussian coordinates and local estimates in Section 6. Other results that explicitly invoke Lemma 2.1 still use the equal-power theorem and the elliptic result cited there. The mixed-power corollary of that work is never used to establish its own prerequisites.

## Reproduction

Use a checkout with the older computation directories intact, or the reproduction archive with the same relative paths. Keep assertions enabled. The subsection guides specify the additional compilers, packages and device requirements. At the repository root verify the release files with the following command.

```sh
(cd paper/series/v13 && sha256sum -c SHA256SUMS)
```

| Guide | Checks performed for this revision |
| --- | --- |
| [Historical searches](Reproduction/history/README.md) | Two constructions of 23 distinct input streams, 26 rows including four controls, repeated first passes on four controls and ten noncontrols. The remaining historical outcomes are explicitly identified. |
| [Directed and short differences](Reproduction/dyadic/README.md) | Fresh CUDA traversals of the directed boxes, both final short-difference lists and the exact fifth-power bases. All 344 windows of two earlier dyadic calculations were repeated. The supplementary host computation accounts for a prime cutoff in the latter. |
| [Exact factors](Reproduction/exact/README.md) | Two matching device traversals of 335,172,879,378 positions before the orientation test. All 480 pairs were recovered and both factors and gcds were checked independently. |
| [End intervals](Reproduction/tails/README.md) | Independent domain counts and fresh integer searches for the restricted order-five interval and the order-fifteen case. |
| [Product comparison](Reproduction/product/README.md) | Local choices, 208 integer cutoffs, both spacing runs and their independent counts. |

The [earlier calculations at seven](../v12/Reproduction/seven/README.md), [queue checks](../v12/Reproduction/queues/README.md) and [Witt input checks](../v12/Reproduction/witt/README.md) are unchanged. Input digests check the domains. Only an execution of an output test checks its arithmetic verdict. The work counts of different tests may overlap and should not be added as a count of distinct integers.

## Reading the audit

[Audit.tsv](Audit.tsv) indexes 187 statements. [References.tsv](References.tsv) lists 547 explicit references between indexed statements. [Dependencies.tsv](Dependencies.tsv) adds logical annotations, including the restricted uses of results in companion manuscripts. [Review.tsv](Review.tsv) records proof locations and scope. [Build.tsv](Build.tsv) records PDF checks. The graph check also included the five unchanged manuscripts. No cycle was found among the recorded proof dependencies. This check cannot detect every implicit dependency or establish mathematical correctness. The files contain no formal verification or independent peer-review certificate.
