# Held-out battery: overlapping regulators and the effective number of regulator blocks

Label-free. Only spent data were used (six spent truths and the cached scores of the bridging check), plus structure counts of the Arabidopsis truth rule and CollecTRI. No B. subtilis file was opened, no battery truth was scored, and no method was run on a new organism. Code: `analysis/battery_overlap/`; tables: `results/battery_overlap/`. The measures and the rule for choosing among them were fixed in the code headers before any bootstrap or power number was computed (one measure, the size-weighted cluster count, and a chance-corrected design effect were added after the first overlap counts and are marked below). This is an addendum to `heldout_battery_power_addendum.md`, which treated regulator blocks as independent (standard error falling as 1/sqrt(N)). Everything below is a proposal until the PI decides.

## 1. Measures

Two regulators are similar by the Jaccard index of their target sets (targets of the pairs a regulator owns in the evaluation universe). Per truth:
- **Design-effect count**: N^2 / sum of all pairwise Jaccard values (diagonal 1), the count of independent blocks if every pair shared its overlap equally.
- **Eigenvalue count**: (sum of eigenvalues)^2 / sum of squared eigenvalues of the regulator-by-regulator Jaccard matrix.
- **Cluster count** (primary): average-linkage clustering, two clusters merge only while their average Jaccard is at least 0.25; sensitivity cuts 0.10 and 0.50.
- **Families**, where defined (Arabidopsis: 43 transcription-factor families).
- Predicted ratio of standard errors, cluster bootstrap over regulator bootstrap: sqrt(N / effective N).

## 2. Effective N per truth

| Truth | Regulators N | Clusters (J >= 0.25) | Eigenvalue count | Design-effect count | Predicted ratio, clusters (regulator axis) | Share of regulators with a partner at J >= 0.25 |
|---|---|---|---|---|---|---|
| Yeast (DREAM5 network 4) | 114 | 98 | 104 | 59 | 1.08 | 0.26 |
| Kemmeren (same truth) | 114 | 97 | 104 | 60 | 1.08 | 0.27 |
| M3D (RegulonDB strong/confirmed) | 199 | 167 | 171 | 114 | 1.09 | 0.31 |
| EcoMAC (same truth) | 197 | 162 | 171 | 113 | 1.10 | 0.34 |
| K562 (DoRothEA A-B) | 150 | 128 | 127 | 64 | 1.08 | 0.28 |
| HepG2 (DoRothEA A-B) | 179 | 151 | 143 | 59 | 1.09 | 0.33 |
| **Arabidopsis (proposed rule)** | **345** | **132** (74 / 273 at cuts 0.10 / 0.50) | **158** | **51** | **1.62** | **0.83** |
| Arabidopsis (sensitivity rule) | 345 | 151 | 178 | 66 | 1.51 | 0.79 |
| CollecTRI, whole table (at least 5 targets) | 756 | 712 | 515 | 74 | 1.03 | 0.10 |

Arabidopsis has 43 families; 146 regulator pairs have Jaccard at least 0.5 (95% inside one family), and the mean Jaccard is 0.144 within a family against 0.007 between families. The co-membership groups (regulons) of Arabidopsis are the same 345 sets, so the group axis overlaps the same way. Spent group axes keep 0.79 to 0.97 of their N as clusters.
**Not in the repository:** M. tuberculosis (both truths), P. aeruginosa, GEUVADIS (ENCODE GM12878) and mouse embryonic stem cell truth files; no structure was computed. They are treated at the spent range (cluster share 0.79 to 0.97) with stress cases below. The P. aeruginosa truth is dense (base rate 5.3%, median regulon 215 genes, overexpressed factors in one laboratory), the feature that goes with heavy overlap in Arabidopsis, so its overlap is the main unknown. CD4 T cells (CollecTRI as primary) are near the spent range (share 0.94 by clusters, but only an unfiltered table).

## 3. Does the bootstrap standard error follow 1/sqrt(N) or 1/sqrt(effective N)?

Paired bootstrap of the log ratio of Q (TF-to-gene x co-membership) against CLR 2007, same weights and scores as the bridging check, 2,000 draws; plain = regulators and groups resampled one by one, cluster = clusters resampled (`bootstrap_se_plain_vs_cluster.csv`). The plain standard errors reproduce the stored ones to within 3.4%.

| Dataset | Ratio, unit temperature, sign kept | Ratio, local attention + symmetrised-log | Predicted from clusters / eigenvalue / design effect |
|---|---|---|---|
| Yeast | 1.09 | 1.02 | 1.05 / 1.03 / 1.15 |
| Kemmeren | 1.03 | 0.98 | 1.03 / 1.01 / 1.10 |
| M3D | 1.16 | 1.10 | 1.10 / 1.08 / 1.34 |
| EcoMAC | 1.17 | 1.15 | 1.10 / 1.08 / 1.33 |
| K562 | 1.06 | 1.06 | 1.08 / 1.09 / 1.54 |
| HepG2 | 0.87 | 0.89 | 1.09 / 1.12 / 1.74 |

Measured ratio (cluster over plain): median 1.06, range 0.87 to 1.17 (growth/deletion type 1.12 and 1.06 for the two contrasts, pseudobulk type about 1; resampling noise about 3%, cut-to-cut differences up to 0.1). The count by clusters predicts it best (mean absolute log error 0.059), then the eigenvalue count (0.071); the design-effect count is far too pessimistic (0.25; it counts weak background overlap between many pairs as shared information, and a chance-corrected version, 0.23, does not repair it). So on the spent data the standard error is close to the 1/sqrt(N) value (6% above it), but this does not test the effective-N model where it matters: the spent truths overlap little (share with a partner 0.26 to 0.34), and they cannot say what happens at Arabidopsis's 0.83. The between-dataset spread is unchanged (tau 0.060 and 0.087 with plain, 0.062 and 0.101 with cluster standard errors).

## 4. Power with the regulator noise inflated (k = 3 organism, growth/deletion-size advantage, Holm over 2 and fixed sequence)

M. tuberculosis and P. aeruginosa are inflated by the measured ratio (1.12 and 1.06); Arabidopsis enters with the effective N shown. Cells are tau = 0 / spent / 2x spent. Minimum detectable difference (MDD) one-sided 0.05; power for the spent advantage (unit temperature 0.33, local 0.30). First row reproduces the earlier addendum (`power_with_overlap.csv`; 100,000 draws).

| Scenario | MDD unit temperature | MDD local + symmetrised-log | Holm power, unit | Holm power, local | Fixed-sequence power, unit | Fixed-sequence power, local |
|---|---|---|---|---|---|---|
| As published (Arabidopsis 300) | 0.25 / 0.28 / 0.37 | 0.33 / 0.39 / 0.52 | 0.79 / 0.70 / 0.51 | 0.67 / 0.56 / 0.39 | 0.93 / 0.88 / 0.72 | 0.72 / 0.61 / 0.43 |
| **Arabidopsis 132 (clusters, chosen)** | 0.28 / 0.31 / 0.40 | 0.37 / 0.42 / 0.54 | 0.72 / 0.64 / 0.48 | 0.59 / 0.51 / 0.36 | 0.88 / 0.82 / 0.68 | 0.64 / 0.55 / 0.40 |
| Arabidopsis 158 (eigenvalue) | 0.28 / 0.31 / 0.39 | 0.36 / 0.41 / 0.54 | 0.73 / 0.65 / 0.48 | 0.61 / 0.52 / 0.36 | 0.89 / 0.83 / 0.68 | 0.65 / 0.56 / 0.41 |
| Arabidopsis 51 (design effect) | 0.31 / 0.34 / 0.42 | 0.41 / 0.46 / 0.58 | 0.65 / 0.59 / 0.46 | 0.53 / 0.46 / 0.34 | 0.82 / 0.77 / 0.64 | 0.57 / 0.50 / 0.37 |
| **Arabidopsis 43 (families)** | 0.32 / 0.35 / 0.43 | 0.42 / 0.46 / 0.58 | 0.64 / 0.58 / 0.45 | 0.52 / 0.46 / 0.34 | 0.81 / 0.76 / 0.64 | 0.56 / 0.49 / 0.37 |
| P. aeruginosa also heavy | 0.31 / 0.34 / 0.42 | 0.41 / 0.45 / 0.57 | 0.66 / 0.59 / 0.46 | 0.52 / 0.45 / 0.34 | 0.84 / 0.78 / 0.65 | 0.57 / 0.50 / 0.38 |
| All three heavy (share 0.38) | 0.33 / 0.36 / 0.43 | 0.45 / 0.49 / 0.60 | 0.61 / 0.54 / 0.43 | 0.46 / 0.41 / 0.31 | 0.79 / 0.74 / 0.62 | 0.50 / 0.45 / 0.35 |

At k = 2 and spent tau (unit temperature MDD, Holm power, fixed-sequence power): as published 0.70 to 0.75, 0.26 to 0.29, 0.42 to 0.45; Arabidopsis 132 with the other two inflated 0.79, 0.25, 0.40 to 0.41; Arabidopsis as 43 families 0.95 to 0.97, 0.22, 0.35 to 0.36 (pairs containing it). Mammalian stratum (pseudobulk-size advantage): the measured ratio is about 1, so nothing changes (Holm power 0.16 / 0.14 / 0.11 unit temperature; at the largest spent ratio 0.14 / 0.13 / 0.10, MDD 0.32 / 0.35 / 0.42); CollecTRI itself is close to independent.

## 5. What changes

1. **Power.** With overlap at the cluster count, the organism k = 3 unit temperature MDD at the spent tau moves from 0.28 to 0.31 (0.35 as 43 families), Holm power from 0.70 to 0.64 (0.58), fixed-sequence power from 0.88 to 0.82 (0.76); local attention + symmetrised-log 0.56 to 0.51 (0.46) and 0.61 to 0.55 (0.49). Every conclusion of the power addendum stands: Arabidopsis stays decisive and k = 2 gives no battery-level claim.
2. **Default standard error.** Proposal: make the cluster bootstrap the standard error of every dataset (clusters defined by the rule above on the regulators' target sets, fixed at freeze and computed from the truth alone), report the plain bootstrap beside it, and give each dataset's N and its cluster count. It costs nothing where overlap is small (spent median +6%, range -13% to +17%) and is the only defensible choice where it is large. The inclusion floor of 50 blocks (rule 6) would be read on clusters: Arabidopsis 132 passes; the 43 families would not (decision 5 stays open, regulator blocks with clusters are the recommendation).
3. **Bridging check.** Conclusions do not change: with cluster standard errors unit temperature beats CLR 2007 on yeast (one-sided p 0.007 to 0.013), Kemmeren, M3D, EcoMAC and K562 (all below 0.025) and not on HepG2 (0.21 to 0.18); local attention + symmetrised-log is not significant on M3D (0.073 to 0.094), significant elsewhere except HepG2; no sign of a comparison flips at 0.05 (`bridging_tests_plain_vs_cluster.csv`; normal-approximation p, regret and minimum detectable differences were not recomputed).
4. **Caveats.** The effective-N model is calibrated on truths that overlap little and is extrapolated to Arabidopsis (predicted ratio 1.62, but 1.12 at the 0.50 cut and 2.2 at the 0.10 cut: the cut matters); M. tuberculosis, P. aeruginosa and the ChIP-based mammalian truths were not examined; the profile-noise part of the variance is unchanged. The cluster bootstrap at freeze will measure the Arabidopsis ratio directly, so no conclusion rests on the 1.62.
