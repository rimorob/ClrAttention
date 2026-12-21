# Basin reliability probe: is each gene's neighbourhood size from an elbow in its first-CLR scores a reliable per-gene quantity? Truth-free, descriptive

Written before any number of this probe exists. No truth set is read or scored; B. subtilis stays sealed. Nothing is selected, tuned or registered. Code `analysis/basin_probe/`; outputs `results/basin_reliability_probe/`. The experiment of `docs/plans/popularity_dial_plan.md` (another worker) is neither read nor depended on.

## Purpose

The PI proposed using each gene's empirical neighbourhood ("basin") size, read from an elbow in the gene's sorted first-CLR scores, to set a popularity correction. A statistical review judged per-gene elbows probably noise on E. coli: earlier per-row higher-criticism sizes, empirical-null and Rayleigh calibrations were as large on permuted rows as on real ones (`null_softmax_probe_part4_results.md`, `_part5_results.md`), and pilot 3 of `resolution_dial_pilots_plan.md` gave unit-temperature effective partners of 19.9 on permuted M3D against 22.3 observed and 29.0 on permuted EcoMAC against 19.1 observed. This probe tests the reliability of the elbow size before any scoring, with one rule fixed now. If the gate fails, the idea is closed with no scoring; no scoring is done in any case.

## Definitions (one rule)

- **First-CLR scores**: the registered clipped Stouffer score matrix `C = f$clr_scores` from `ad_fit` (mutual information with histogram bins, row z-scores, positive part, (z_ij + z_ji)/sqrt 2); the same candidate scores the registered attention uses. Candidates of gene j: its top positive scores, self excluded, `order(decreasing = TRUE)` ties as in `gt_topmat`; here the cap is 200.
- **b_j (the rule)**. Take the n_j positive candidates among the top 200, sorted descending s_1 >= ... >= s_n. If n_j < 5, b_j is missing (counted). If s_1 = s_n, b_j is missing (counted as "flat"). Otherwise, no smoothing: x_k = (k - 1)/(n - 1), y_k = (s_k - s_n)/(s_1 - s_n) (both axes scaled to the unit square, so the chord from rank 1 to rank n is the line y = 1 - x), gap_k = (1 - x_k) - y_k (positive when the curve is below the chord; the vertical gap and the perpendicular distance have the same argmax because the chord slope is -1). b_j = the smallest k at which gap_k is maximal. If no point lies strictly below the chord (maximal gap <= 0, the curve is concave: no elbow), b_j is missing (counted as "no elbow"). The chord runs from rank 1 to rank n_j, the last positive candidate (equal to rank 200 when n_j = 200). Missing genes are dropped pairwise from every read-out.
- **b2_j (pre-declared alternative; reported only, never used for selection)**: the number of the gene's (up to 200) full-data candidates whose score is strictly larger than q99_j, the 99th percentile (type 7) of the same gene's row of C pooled over the 3 permuted matrices (3 (G - 1) values, self excluded, clipped zeros included).
- **pi_j**: the left Perron vector (stationary distribution) of the one-step lazy operator P = 0.5 I + 0.5 A, computed here by sparse power iteration from the uniform start, `pi <- pi %*% P`, stop when the L1 change of one step is below 1e-12 (maximum 500 000 steps; iterations, final change and convergence are recorded), normalised to sum 1. No teleport. Genes with pi_j <= 1e-12 (at or below the stopping tolerance, so not resolved) are dropped from read-out (c) and counted. A is (i) the **unit-temperature attention**: `gt_make_P(Tm, 1)` on the top-50 positive candidates (global tau = 1, cap 50, row-normalised softmax of the clipped score), and (ii) the **registered local attention**: `gl_make_P(C, keff = 10, cap = 50)`. Both are the project's existing builders.
- **Row maximum**: the largest first-CLR score of gene j (top candidate, `Tm$rowmax`).
- **Effective partners**: exp(entropy) of the gene's unit-temperature attention row (`gt_effv(Tm, 1)`, NA for genes without a positive candidate).

## Arms (per dataset M3D, EcoMAC, K562, HepG2; each recomputes mutual information and first-CLR scores through `ad_fit`)

1. **Full data**: the matrix as loaded (`dp_matrix` for M3D and EcoMAC, with the EcoMAC platform ComBat of the loader; `wl_matrix` for K562 and HepG2).
2. **Two halves of the experiments** (columns), seed 1 for every split:
   - M3D: laboratory blocks (`results/lab_splits/split_assignments.csv`, column `lab`, 39 laboratories) shuffled and assigned greedily to the half with fewer experiments (`ad_bal_split(lab, seed = 1)`, the project's balanced split); the halves are balanced by experiment count, laboratories are never split.
   - EcoMAC: stratified by the platform label (`data/ecomac/array_platform.csv`: Antisense GPL199 844, Genome 2.0 GPL3154 735, no GEO record 619 experiments): `set.seed(1)`, within each platform the experiments are shuffled and alternately assigned to half 1 and half 2 (an odd platform gives its extra experiment to half 1 for the first odd platform in sorted order, to half 2 for the next).
   - K562 and HepG2: random halves of the cells, `set.seed(1)`, `sample(n)` first floor(n/2) to half 1.
   Constant rows in a half get the 1e-9 noise of `ad_fit` (`set.seed(20261220)` before the fit).
3. **Three per-gene permutations** of the full matrix (`ad_permute_genes(X, seed)`, seeds 1, 2, 3, the pilots' function; each gene's values permuted across experiments independently).

## Read-outs

- **(a) Split-half reliability**: Spearman correlation r of b_j between the two halves over genes with b_j present in both (Spearman on log b_j equals Spearman on b_j); Spearman-Brown corrected 2r/(1 + r).
- **(b) Excess over the permuted band**: the band is [5th, 95th percentile] (type 7) of all non-missing permuted b values pooled across genes and across the 3 permutations. (b) = the share of genes with non-missing full-data b_j whose b_j lies strictly outside the band. The null share is about 0.10 by construction (the same pooled values; the share of permuted values outside the band is also reported as a check).
- **(c) Redundancy with pi**: partial Spearman correlation of log b_j with log pi_j given the gene's row maximum (Spearman partial: Pearson partial correlation of the three rank vectors over genes with b_j present and pi_j > 1e-12), full data, for pi of the unit-temperature attention and for pi of the registered local attention. Two numbers per dataset.
- **Descriptive only**: median, 5th, 25th, 75th, 95th percentile of b_j full versus permuted (pooled); numbers of missing genes by cause per arm; Spearman correlation of b_j with the unit-temperature effective partners; for b2: median and spread, Spearman correlation with b_j, share of genes with b2 = 0.

## Gate (pre-declared, applied to each of the four datasets)

PASS on a dataset only if all hold: corrected split-half (a) >= 0.5; (b) >= 0.4; and |partial correlation| (c) >= 0.3 for BOTH the unit-temperature and the registered local attention (a reading fixed now: b is non-redundant with pi only if it is so against both operators; the either-operator reading is also tabulated, as information). A dataset failing any clause fails. If a dataset fails, the idea is closed on that evidence; no truth scoring follows from this probe.

## Predictions (stated now, before any number)

1. Both E. coli compendia (M3D, EcoMAC) fail the gate, with corrected split-half < 0.3 and (b) < 0.2.
2. The human datasets (K562, HepG2) are borderline: corrected split-half between 0.3 and 0.7.
3. The reviewer's falsifier: an E. coli compendium passes all three clauses. That would contradict prediction 1 and the reviewer's reading.

Predictions are scored clause by clause in the report; no number is used to change any rule above.

## Implementation and scheduling

`bp_lib.R` (rule, splits, power iteration, band), `bp_run.R --ds --arm full|half|perm` (one scheduler job per dataset x arm: 12 jobs, low priority, declared memory from a HepG2 smoke run of the full arm, `# cpus` 4), `bp_assemble.R` (read-outs, summary csv, figure, caption; a job `# after:` all twelve). Per-gene b_j csvs per arm; the permuted arm also saves the largest ceil(0.03 G) + 5 values of every gene's permuted row to the cache so q99_j can be formed exactly from the pool (checked against a direct computation on a small synthetic matrix before use). Outputs: `results/basin_reliability_probe/` (b_<ds>_<arm>.csv, summary.csv, basin_probe.png, basin_probe_caption.md).

## Implementation notes (added after the code smoke runs, before any real result; no read-out had been computed)

- Stationary distribution: the pure left Perron vector is not usable. The plain sparse power iteration did not reach 1e-12 in 500 000 steps in the M3D code smoke run (one-step change 6.8e-7 for the unit-temperature operator, 1.4e-10 for the local one), and the limit of repeated squaring from the uniform start (M3D unit-temperature operator, checked in a scratch run) moves all mass onto a few closed classes: 3961 of 4297 genes below 1e-12 after 2^45 steps. The operator is reducible, so the pure Perron vector is non-unique or degenerate and log pi is undefined for most genes. pi is therefore the project's stationary distribution (`rz_stationary`, `gl_stationary`): teleport 1e-3, q <- (1 - 1e-3) q P + 1e-3/G, sparse power iteration from the uniform start, stopped when the L1 change of one step is below 1e-12 (at most 200 000 steps). Every pi_j is at least 1e-3/G, so no gene is dropped for pi. This replaces the "no teleport" clause above. Unit test in `analysis/basin_probe/bp_test.R` (against the dominant eigenvector of the teleport chain).
- "Strictly below the chord" uses a floating-point tolerance of 1e-12 on gap (an exactly linear curve has gaps of order 1e-16).
- The smoke runs wrote logs tagged `_smoke`; they are not results and no rule was changed after seeing them.

## Not done

No truth is read, no AUPR or any score of a truth; no selection of any rule, cap or threshold; b2 is not used for any decision; B. subtilis sealed; no registration.
