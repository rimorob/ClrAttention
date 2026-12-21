# Learning curves: the five arms against the number of expression profiles, on the six spent datasets

Status: written and committed before any subset of this study was scored. Descriptive only: no pass or fail threshold, nothing selected, nothing registered. The truths of all six datasets are spent. Bacillus subtilis is not touched in any way (no file, count or truth of it is read).

## 1. Question

A held-out organism will arrive with a few hundred expression profiles (candidate sizes: about 50, 72, 104, 150, 269, 400, 800, 1500). The bridging check measured the five arms at the full size of each of the six datasets (466 to 2,198 profiles). How do the arms behave when only n profiles are used? Does Q rise with n, which arm is least sensitive to n, does the ordering of the primary arm against the Stouffer-symmetrised-log local arm (A5) or against CLR change at small n, and does it matter whether the profiles come from random draws or from whole laboratories or experiments?

## 2. Arms, truths, universe, metric (identical to the bridging check, docs/plans/bridging_check_plan.md sections 2 and 3)

| id | arm | operator | read-out |
|---|---|---|---|
| A1 | primary candidate | unit temperature (log2 tau = 0), top-50 cap | row z-score of P^9, unclipped, Stouffer (z_ij + z_ji)/sqrt(2) |
| A2 | unit temperature, clipped | as A1 | same z-scores, clipped at 0 |
| A3 | CLR 2007 reference | none | first-stage CLR score |
| A4 | registered local attention | local softmax, effective partners 10, cap 50, 9 steps | registered clipped read-out |
| A5 | local attention, symmetrised-log read-out | as A4 | symmetrised-log read-out |

Hyperparameters (depth 9, 10 effective partners, cap 50, unit temperature) are exactly those fixed before this study; none is re-tuned for n. Truth, gene universe (known regulators x genes with at least one known edge; pooled co-membership pairs of the truth groups) and the code (gl_fit, gt_topmat, gt_make_P, gl_walk, pd_vecs, wl_tca_vec, symlog read-out, pa_ratio) are those of analysis/bridging_check/bc_run.R, copied unchanged into analysis/learning_curves/lc_run.R. The truth is the full-data truth for every subset (the gene set and truth pairs never change; only the profiles do).

Q = (TF-to-gene AUPR / base) x (co-membership AUPR / base), as in the bridging check. Regret of an arm in a replicate = 1 - Q_arm / max over A1..A5 of Q in that replicate.

## 3. Design (fixed now, not to be changed after seeing scores)

Sizes. n in {50, 72, 104, 150, 269, 400, 800, 1500}, each capped: a size is run only if it is strictly below the full size N of the dataset, and the full size N is always added as the last point (one deterministic run, no replicates, identical to the bridging-check scores; this is the reproduction gate).

| dataset | N (profiles) | genes | sizes run below N | random subsets | blocked subsets |
|---|---|---|---|---|---|
| yeast (DREAM5 network 4) | 536 | 5,950 | 50, 72, 104, 150, 269, 400 | yes | by experiment |
| Kemmeren deleteome | 1,283 | 6,169 | 50, 72, 104, 150, 269, 400, 800 | yes | none |
| M3D | 466 | 4,297 | 50, 72, 104, 150, 269, 400 | yes | by experimenter (laboratory) |
| EcoMAC | 2,198 | 4,189 | 50, 72, 104, 150, 269, 400, 800, 1500 | yes | by author (laboratory) |
| K562 | 707 | 5,671 | 50, 72, 104, 150, 269, 400 | yes | none |
| HepG2 | 739 | 9,622 | 50, 72, 104, 150, 269, 400 | yes | none |

Random subsets. R = 10 replicates r = 1..10; for each (dataset, n, r): `set.seed(1000 * r + n)`, then `sort(sample.int(N, n))` (profiles are the columns of the expression matrix of the bridging check, in their stored order).

Blocked subsets (whole laboratories or experiments). Where metadata exist, R = 10 more replicates with the same seeds `1000 * r + n`: `set.seed(seed)`, the blocks are put in random order (`sample` of the block labels, blocks sorted by label first so the draw is reproducible), whole blocks are added in that order until the count reaches n, and the last block is trimmed to exactly n by drawing its profiles at random (`sample`, same stream). A block larger than n alone is therefore a trimmed single block. Metadata that exist and are used:
- M3D: the experimenter field of the experiment description (39 laboratories; as analysis/lab_splits.R; experiments with no experimenter field each form their own block).
- EcoMAC: the Author column of data/ecomac/samples.tsv (112 author strings, one of them empty, which is treated as a block of its own), aligned with the 2,198 columns by position (as analysis/ecomac_batch.R).
- yeast (DREAM5 network 4): the Experiment column of net4_chip_features.tsv (59 experiments of 1 to 60 chips each). This is a study-level unit (condition series), not a laboratory; it is called "experiment-blocked" in all outputs.
Metadata that do not exist in a usable form, so only random subsets are run:
- Kemmeren: a single laboratory; the only available structure is two GEO series (halves of the mutant collection), too coarse to draw blocked subsets of 50 to 800 profiles from.
- K562 and HepG2: each profile is the pseudo-bulk of one gene knockdown of a single Perturb-seq study; the pseudo-bulk matrices carry no batch, lane or study field.

Per subset, everything is recomputed from the profiles: mutual information (B-spline, as `gl_fit`), CLR calibration, top-50 candidate matrix, local operator, unit-temperature operator, walks and read-outs. The per-gene variance filter and, for EcoMAC, the batch correction by platform, were done once on the full matrix by the bridging-check loader and are not redone (subsets are drawn from the already preprocessed matrix). The number of genes that are constant within a subset is recorded (expected zero).

Number of runs: random 10 x (6 + 7 + 6 + 8 + 6 + 6 = 39 sizes) = 390 plus blocked 10 x (6 + 6 + 8 = 20) = 200, plus 6 full-size runs = 596 runs. Rule on the replicate count: R = 10 everywhere; if the measured cost (section 6) puts the grid above 24 hours of wall-clock at the scheduler's budget, R is reduced to 5 for the two largest sizes of a dataset, and that is recorded in an amendment to this plan before the grid starts. No size, seed or arm is ever changed after scores exist.

### Amendment 1 (before the grid starts; written after the smoke test on yeast, which scored one yeast subset at n = 104, one experiment-blocked subset at n = 50 and the full yeast run; those three smoke outputs are in results/learning_curves_smoke/ and are not part of the grid)

Measured cost: about 55 to 65 seconds per run on yeast (5,950 genes; 8 threads; nearly independent of n, because the gene-by-gene steps dominate), peak memory 3.4 GB; the full-size yeast run reproduced the bridging-check ratios of all five arms exactly (maximum absolute difference 0). Scaling by gene count gives roughly 30 s per run on M3D and EcoMAC, 60 s on Kemmeren, 55 s on K562, 170 s on HepG2: about 10 hours of single-job time in total, about 2 to 3 hours of wall-clock across the scheduler's parallel slots. This is far below the 24-hour limit of the rule above, so R = 10 is kept at every size; no size is reduced. Jobs: for each dataset and kind, one job for the sizes up to 150 and one for the larger sizes (the random job for the larger sizes also runs the full-size point), 18 jobs of 8 threads; declared memory 5 GB (yeast, K562, EcoMAC, M3D, Kemmeren, 6 GB for Kemmeren) and 11 GB (HepG2).

### Amendment 2 (after the grid, recorded for completeness; no design element changed)

All 596 runs were made with the design above (R = 10 at every size; no size reduced). For scheduling only, one extra HepG2 job (9959, sizes 150 and 104, random subsets) was added to run in parallel with job 9941, which skips any subset whose output file already exists; both compute the same deterministic subset, so no subset differs by which job produced it. The pooled-regret figure shows sizes 800 and 1500 (reached by only two and one datasets) as open circles outside the six-dataset curve, a presentation choice made after seeing the first rendering; the table regret_pooled.csv contains every size.

## 4. Gates (stop and report; nothing is dropped)

For every subset: exactly n distinct columns of the matrix (no duplicate profile index, no duplicate profile name), the n requested; the arms produce finite scores for all pairs of both axes; the seed and the indices are logged so a subset can be redrawn. For the full-size run: |ratio - ratio_bridging_check| <= 1e-6 for both axes and all five arms, against results/bridging_check/scores_<dataset>.csv (the bridging check itself gated at 1e-9 against stored files; the maximum difference observed is reported). A failed gate is reported, not repaired by relaxing the tolerance.

## 5. Quantities reported (per dataset, kind of subset, n)

- median and interquartile range (25th and 75th percentile) of Q per arm;
- median and interquartile range of regret per arm; share of replicates in which each arm has the largest Q;
- paired log-Q differences log(Q_A1 / Q_A3) (A1 against CLR) and log(Q_A1 / Q_A5) (A1 against the symmetrised-log local arm): median, interquartile range, and the share of replicates with a positive difference;
- ordering coverage: the sign of the median paired difference at each n (positive = A1 above), the number of sign changes of this median along n (from smallest n to full size), and the smallest n at which the sign equals the sign at full size and stays equal for all larger sizes;
- pooled regret per arm and n over the six datasets (replicates of all datasets that have that nominal n; full size shown separately);
- each arm's retention: median Q at n = 104 and at n = 269 divided by Q at full size (a descriptive measure of n-sensitivity).

Interpretation is descriptive. Because every replicate is a subset of the same finite dataset, replicates at sizes close to N overlap strongly and the interquartile range there understates the variation across fresh datasets; at small n it reflects which profiles are drawn.

## 6. Predictions (written before any score of this study)

- P1: Q rises with n. For each arm and each dataset, the median Q of random subsets at the largest size below N exceeds the median Q at n = 50; I expect this on all six datasets for all five arms.
- P2: no plateau yet: median Q of A1 at the largest size below N is below its Q at full size on all six datasets.
- P3: CLR (A3) is the least n-sensitive arm: its retention at n = 104 (median Q at 104 / Q at full size) is the largest of the five arms on at least four of the six datasets (the attention arms rely on a noisy first-stage graph that is amplified by walks).
- P4: A5 degrades more slowly than A1: retention at n = 104 of A5 exceeds that of A1 on at least four of the six datasets (local, per-gene adaptive width plus a log read-out is less affected by a noisy graph than a global unit temperature).
- P5: the advantage of A1 over CLR shrinks as n shrinks: the median log(Q_A1 / Q_A3) at n = 104 is smaller than at full size on at least four of the six datasets, and on at least one dataset it is at or below zero at n = 50.
- P6: the ordering of A1 against A5 flips at small n on at least one of the six datasets (the sign of the median paired log(Q_A1 / Q_A5) at n <= 104 differs from the sign at full size).
- P7: variation across replicates falls with n: the interquartile range of log Q of A1 at n = 50 exceeds that at the largest size below N on at least five of the six datasets.
- P8: blocked subsets are worse than random subsets of the same size: on M3D and EcoMAC, for A1, the median Q of blocked subsets is below that of random subsets at the same n for at least half of the sizes run.
Each prediction is reported held or failed; failures are kept.

## 7. Implementation and outputs

Code analysis/learning_curves/: `lc_run.R` (one dataset, one kind of subset, a list of sizes; loads the truth once, then loops over sizes and replicates; each subset appends one row per arm to results/learning_curves/subsets/<dataset>_<kind>_n<n>_r<r>.csv, written atomically; a restart skips finished subsets), `lc_assemble.R` (gates, tables, figures, caption, predictions), jobs analysis/learning_curves/jobs/ in the format of analysis/bridging_check/jobs/ (`# mem`, `# cpus`, `# after`), run only through jobs_pc/sched with 8 threads per job at nice 19. Memory is declared from the smoke run. Outputs in results/learning_curves/: subset_scores.csv (all rows), curves.csv, regret.csv, paired.csv, ordering.csv, retention.csv, predictions.csv, gates.csv, learning_curves.png (Q against n, one panel per dataset, interquartile ribbons), learning_curves_regret.png (pooled regret against n), learning_curves_caption.md, learning_curves_interpretation.md. The figures use one colour per arm across all panels.

## 8. Limits stated in advance

Spent truths on all six datasets; the arms keep hyperparameters fixed at the values chosen at full size; profiles are drawn from finite compendia (overlap near N); the pseudo-bulk perturbation datasets (K562, HepG2) and the deletion compendium (Kemmeren) differ in structure from a growth-condition compendium of a new organism; blocked subsets use laboratory or experiment labels where the compendia carry them, which is not the same as the batch structure of the held-out organism; Q at small n is also affected by the fixed truth (a given truth is not itself resampled here).
