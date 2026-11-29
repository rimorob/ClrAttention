# Null-calibrated softmax probe on M3D and EcoMAC: exploratory, descriptive, truth-free

Written before any number of this probe exists. EXPLORATORY and DESCRIPTIVE. No truth file is read or scored (no RegulonDB, no complexes, no regulon tables); nothing here is a test, a method or a claim of better or worse. The probe reads only the expression matrices, the registered MI/CLR fit and permuted-data fits of them.

## Idea under test (the PI's)

The Stouffer CLR score s_ij = (z_ij + z_ji)/sqrt(2), with z the row z-score of the MI matrix clipped at 0, can be read as a null-calibrated statistic, converted to a p-value and then to log-odds. That would give a softmax over each gene's candidates with a principled scale, instead of a per-gene temperature tuned to 10 effective partners (registered operator) or one arbitrary global temperature (V2, mean 10 effective partners). The sign is odds AGAINST the null: weight o = (1 - p)/p, log-odds l = log(1 - p) - log p = logit(1 - p), not logit(p). The probe asks only what effective-partner distributions this conversion produces and which temperature it implies; it does not ask whether the resulting operator is better.

## Reuse (nothing re-implemented that exists)

- Data: the expression matrix X of M3D (466 experiments, 4297 genes) and EcoMAC (ComBat as in `sb_load_ecoli`), loaded by the same lines as `sb_load_ecoli` WITHOUT the truth-building lines (the loader is replicated in the probe script because `sb_load_ecoli` also reads RegulonDB).
- Fit and score: `ad_fit` / `gl_fit` (`ClrAttention` MI, histogram-based, `calibrate(method = "normal", combine = "stouffer")`); registered score C = `f$clr_scores`. The z matrices are recomputed from `f$mi` with the formula of `src/core/clr_core.cpp` (diagonal zeroed, row mean over G entries, sample sd with G - 1, clip at 0) and CHECKED against `f$clr_scores` (stop if max abs difference exceeds 1e-9).
- Candidates: `gt_topmat` (each gene's top 50 positive s, self excluded, `order(decreasing = TRUE)`).
- Local (registered per-gene) rule, read from `clr:::.softmax_rows` (R/clr_attention.R): the row's top-`cap` (50) positive scores; if the row has at most `keff` (10) candidates the weights are uniform over them (effective partners = number of candidates); otherwise a per-row temperature by bisection (60 iterations, log tau in [log 1e-4, log 1e4]) so that exp(entropy) = 10; a row without a positive score is empty (self-loop in the finish step).
- V2: `gt_tau_for_eff` and `gt_effv` (global tau with mean effective partners 10). Gate: V2 tau must equal the stored one (M3D 0.5412, EcoMAC 0.6188; `results/recipe_ladder/variant_info_<ds>.csv`) to 1e-6 relative; the per-dataset effective-partner summary must equal the V2 row of `results/global_temp_ladder/effective_partners.csv`.
- Permutations: `ad_permute_genes(X, ED$seed + 7000 + p)` (ED$seed = 20261121), p = 1, 2, 3, each fitted by `ad_fit`. No cached permuted-data CLR matrices or MI fits exist for these datasets (`results/tcaclr2*`, `results/tcaclr_depth`, `results/global_temp_ladder/*/edge_perm.csv` store only eigenvalues; `results/explore_idea3` and `results/robust_z` hold other quantities), so the permuted fits are recomputed. **3 permutations, not the registered 10** (cost); p = 1..3 are the first three registered seeds. Tail estimates are pooled over the 3 permutations.

## Rule 1: null check (permuted data)

Over all upper-triangle pairs (i < j) of each permuted fit, pooled over the 3 permutations (and per permutation in the CSV), for the registered clipped s and, as a labelled secondary, for the unclipped s (clipped z replaced by z): mean, sd, fraction of pairs with s > 1, 2, 3, 4 against the nominal one-sided normal 1 - Phi(k); Pearson correlation rho between z_ij and z_ji over all upper-triangle pairs (clipped and unclipped z), under permutation and in the observed data. The same moments and tails are also reported for the observed s as information.

Prediction (stated before any number): for the unclipped s, Var(s_perm) = 1 + rho with rho > 0 (so Var > 1 and the nominal normal p-values are too small in the upper tail). For the registered clipped s the distribution is a point mass at 0 plus a continuous part with mean about 0.56 and sd well below 1 in the bulk; the comparison with N(0,1) is therefore reported as measured, and the upper-tail fractions above 2 to 4 sigma are the relevant ones for the calibrations.

## Rule 2: three calibrations of each candidate's score

Candidates are the registered top-50 positive s of each gene (as `gt_topmat`; at most 50 per gene, fewer if fewer are positive), from the observed fit.

- (N) nominal one-sided normal: log p = `pnorm(s, lower.tail = FALSE, log.p = TRUE)`; log(1 - p) = `pnorm(s, log.p = TRUE)` (log space, no underflow).
- (E) empirical null: the same with s replaced by (s - m)/sd, where m and sd are the mean and sd of s_perm (registered clipped s) over all upper-triangle pairs of the 3 permutations pooled.
- (F) local fdr: histogram of the observed s over all upper-triangle pairs: a zero bin (s = 0), 100 equal-width bins of width 0.1 on (0, 10], and one overflow bin (s > 10); the permuted scores use the same bins, counts averaged over the 3 permutations; rates = counts / number of pairs. lfdr_bin = pi0 * perm_rate / obs_rate for bins with obs_rate > 0, pi0 = min(1, sum of perm counts / sum of obs counts over the central bins s in (0, 1], i.e. bins 1 to 10 of the positive range). Then monotone non-increasing in s over the positive bins with non-empty observed counts by isotonic regression (`stats::isoreg` on the reversed sequence, unweighted), then clipped to [1e-12, 1 - 1e-12]. A candidate takes the value of its bin.
- Log-odds against the null: l = log(1 - p) - log p for N and E; l = log1p(-lfdr) - log(lfdr) for F.

All constants above (bin width 0.1, range 10, 3 permutations, central range (0, 1], clip 1e-12, cap 1e300) are fixed here and not tuned.

## Rule 3: two conversions of each (six variants)

- (a) plain softmax over the candidates with logits l: weight = exp(l - max l), normalised over the candidates of the row.
- (b) null-slot softmax: o_j = min(exp(l_j), 1e300); weight_j = o_j / (1 + sum_k o_k); the leftover 1 / (1 + sum_k o_k) is assigned to the gene itself (self slot).

Variants: N-a, N-b, E-a, E-b, F-a, F-b. Genes without a positive candidate have no row in (a) and a pure self row (self mass 1, effective partners 1) in (b); the numbers of such genes are reported.

## Rule 4: outputs per dataset and variant

- Effective partners per gene = exp(entropy) of the full row (for (b) the self slot is one outcome; mass on self also reported). Mean, median, 10th, 50th, 90th percentiles, min, max. Share of genes with effective partners < 1.5; share with self mass > 0.5 for (b).
- Comparison with the local distribution (recomputed by the rule above, checked against `results/recipe_ladder/softmax_rows_<ds>.csv` effective partners) and with V2 (recomputed per gene; summary checked against `effective_partners.csv`), and with the 13 ladder temperatures (stored summaries); for each variant the ladder temperature (including V2) whose stored median effective partners is nearest.
- Local slope d(l)/ds of each calibration at s = 2, 3, 4, 5, 6, taken as the secant of l over s +/- 0.5 (for all three calibrations, so that the step function of F is treated like the others), and the equivalent global temperature tau = 1 / slope (Inf when the slope is 0), compared with V2 tau (M3D 0.5412, EcoMAC 0.6188).
- Spearman correlation of the row-max s (largest candidate score) with the row-max weight (largest candidate weight, self slot excluded), for every variant, local and V2, over all genes with a candidate; stored values for M3D: local 0.2025 (`softmax_summary_m3d.csv`), V2 0.7742 (`variant_info_m3d.csv`); both recomputed here as a gate (1e-6).

## Rule 5: execution

- No walk, no read-out, no scoring against any truth, no tuning of any constant. No new operator is built or evaluated.
- Code: `analysis/null_softmax_probe/nsp_run.R` (one script, `--ds m3d|ecomac --perms 3 --threads 4 [--genes n --tag t]`), reusing `analysis/global_temp_ladder/gt_lib.R` (and with it the width-ladder, edge and grid libraries). M3D and EcoMAC have about the same size; M3D is run first.
- Smoke on a random gene subset (seed AD$seed) in the foreground at nice -n 19; the full run as one `clr-sched` job (headers `# mem`, `# cpus`; mem at least 2.5 times the measured whole-process-tree peak, extrapolated from two subset sizes because the full run is not made in the foreground; at most 4 cores; installed atomically via `jobs_pc/tmp_edit` then `mv`).
- Outputs to `results/null_softmax_probe/`: tables as CSV, one PNG of the effective-partner distributions of the six variants against local and V2 for each dataset. Results note `docs/plans/null_softmax_probe_results.md` (descriptive wording, no claim of better or worse); the note and results are not committed by this task; `docs/STATUS.md` is not edited.

## What this probe does not do

It does not build or score an operator, does not read any truth, does not estimate an operator's accuracy, uses 3 instead of 10 permutations, uses a pooled all-pairs null (not a null restricted to the candidate pairs, which are selected maxima and therefore not exchangeable with a random pair), and tunes nothing.
