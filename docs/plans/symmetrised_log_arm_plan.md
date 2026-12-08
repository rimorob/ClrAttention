# Symmetrised-log second CLR as a candidate operator (E. coli, exploratory)

Written before any number of this study exists. EXPLORATORY: E. coli truths are spent, M3D and EcoMAC are one compendium. The variant was found on the TF-to-gene edge truth (`docs/plans/direct_edge_defect_diagnostics_plan.md`, check E1: TF-edge AUPR/base 6.42 on M3D, 6.01 on EcoMAC, 1.10 and 1.08 times local tcaCLR). It has NEVER been scored on co-membership (pooled regulons, complexes), which is what this plan does. No test dataset and no B. subtilis here. Code `analysis/symlog_arm/`, outputs `results/symlog_arm/`.

## The arm
tcaCLR local is unchanged up to P^9. The second CLR then changes: instead of row-z-scoring log P^9 (an asymmetric matrix, because P^9_ij and P^9_ji differ by the stationary mass of i and j), form L_ij = mean of the finite entries of (log P^9_ij, log P^9_ji) (geometric-mean read-out, as recipe-ladder S5a; pairs unreachable both ways get min - 1), row-z-score L over reachable off-diagonal entries without clipping, combine as (z_ij + z_ji)/sqrt(2), as in recipe-ladder S5x. Name: **tcaCLR symmetrised-log**.

## Scoring
Compare tcaCLR symmetrised-log against CLR and tcaCLR local on M3D and EcoMAC:
1. Pooled co-membership AUPR/base: RegulonDB strong/confirmed regulons, all-evidence regulons, complexes (same-operon pairs dropped neutrally).
2. TF-to-gene AUPR/base, both truths, each with and without same-operon TF-target pairs dropped neutrally; per-TF median AUROC (TFs with at least 3 known targets).
3. TF-block bootstrap (1000 resamples, seed 1) of the ratio symmetrised-log / local and symmetrised-log / CLR on TF-to-gene; gene-jackknife as in the existing co-membership scoring if it exists, otherwise none.
4. FliZ (b1921) share of the top-100 TF edges; distinct TFs in the top 100; per-regulon AP/base paired against local by regulon size bin (5-9, 10-29, 30-99, 100 or more genes). Descriptive.
Reuse `analysis/hc_eig_scoring/`, `analysis/direct_edge_defect/`, `analysis/recipe_ladder/01_ladder.R`; reproduction gate first: local and CLR must reproduce the stored cells.

## Predictions (stated now)
- Pooled co-membership: symmetrised-log is within 0.95 to 1.05 times local on every cell.
- TF-to-gene: above local on both compendia and both truths (already seen on strong/confirmed); with same-operon pairs dropped, still above local on both.
- Symmetrised-log lowers FliZ's share of the top 100 below local's 0.53.

## Carry rule (applied by reading)
Carry the arm to the test datasets (K562, yeast, HepG2, Kemmeren; complexes and the truths available there) only if on BOTH compendia: pooled co-membership at least 0.95 x local on all three truths (strong/confirmed, all-evidence, complexes), AND TF-to-gene AUPR/base at least local on both truths (with operon pairs dropped as well as without). A written freeze plan is committed before any test dataset is scored. Otherwise the arm is a diagnostic only. If it carries, it is a candidate replacement for the second step of the registered operator, not an addition.

## Not done
No intervals reported for co-membership unless existing code provides them. Spent truths. The choice of geometric mean over other symmetrisations (max, arithmetic mean of P) is not explored.
