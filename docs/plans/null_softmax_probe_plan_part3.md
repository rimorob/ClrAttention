# Null-calibrated softmax probe, part 3: fixed-df chi-square, permutation-null gamma and permutation-null quantile calibrations. Exploratory, descriptive, truth-free

Written before any number of part 3 exists. EXPLORATORY and DESCRIPTIVE. No truth file is read or scored; no walk, no read-out, no tuning of any constant; no claim of better or worse. Everything not restated here (data loading, MI/CLR fits, candidates = registered top-50 positive s of the observed fit, V2, local rule, conversions (a) plain softmax and (b) null-slot softmax, logit l = log(1 - p) - log p in log space, gates, the part-2 helpers) is as in parts 1 and 2 (`null_softmax_probe_plan.md`, `_plan_part2.md`); code `analysis/null_softmax_probe/nsp3_run.R` (template `nsp2_run.R`).

## Permutations

10 permutations, seeds ED$seed + 7000 + p, p = 1..10. p = 1..3 are the part-1/2 seeds; no MI matrices were cached, so all ten are refitted (the refit of p = 1 is gated against the stored part-2 permuted-row gamma summary). Cost: the part-2 run refitted 3 permutations plus calibrations in 4 to 8 minutes per dataset on 4 cores, so 10 permutations take well under an hour per dataset; hence 10, not 3.

## Bin count and the chi-square reference

B = round(sqrt((1 + sqrt(1 + 24 N)) / 2)) with N the number of experiments (the registered `bins = "hg"` rule): M3D N = 466, B = 7, df = (B - 1)^2 = 36; EcoMAC N = 2198, B = 11, df = 100. Part 2 wrongly used B = 7 (shape 18) as the shape reference for BOTH datasets; for EcoMAC the correct reference shape is 50 (df/2). This is stated in the part-3 note.

## Calibrations (all from the registered MI matrix `f$mi`, diagonal excluded from every row; tail value = log upper-tail probability per ordered pair (i, j), a_ij)

- **C1** chi-square with the fixed theoretical df = (B - 1)^2: per row the scale only (shape df/2 fixed, a chi-square times a free scale) is fitted to the row's MI values by trimmed ML exactly as part 2 (the ceiling(0.95 (G - 1)) smallest off-diagonal values retained, likelihood conditional on x <= c, one-dimensional maximisation over log scale); a_ij = upper tail of the fitted distribution at I_ij.
- **C2** chi-square with df fitted once per dataset from the permuted matrices: one shared gamma shape k (df = 2 k) maximising the summed log likelihood of all permuted rows with the per-row scale profiled out (each row i pools its off-diagonal values over all 10 permutations; no trimming, no signal), i.e. pooled over rows and permutations while the row scale heterogeneity is kept. Then as C1 with that df (per-row scale by trimmed ML on the OBSERVED row).
- **G0** gamma (free shape and scale) fitted to the permuted row of gene i (permuted gene i against all genes, off-diagonal values pooled over the permutations, untrimmed; sufficient statistics n, sum x, sum log x; exact MLE by Newton on log k - digamma(k) = log mean - mean log). a_ij = the upper tail of the OBSERVED I_ij against that null fit of row i; the column row j likewise.
- **Q0** empirical null quantile: q_ij = (number of pooled permuted values of row i greater than I_ij + 0.5 x number equal)/n with n = number of pooled permuted values of the row (10 (G - 1)); floored at 1/(n + 1).
- Second step for each of C1, C2, G0, Q0 (a stands for the ordered-pair tail, b for the (j, i) value): **comb** p_ij = 1 - (1 - a_ij)(1 - a_ji) in log space; **stou** z = qnorm(1 - a) (log scale, exact), s = (z_ij + z_ji)/sqrt(2 (1 + rho_hat)) with rho_hat the observed Pearson correlation of z_ij and z_ji over all upper-triangle pairs with both z finite (as part 2), p = upper normal tail of s. Log tails are floored at -1e4 (part 2).
- Reference rows computed in the same run: Q-comb and X-comb of part 2 (row-background quantile and per-row free-shape gamma on the observed row, trimmed), N of part 1, local (10 effective partners), V2.
- Variants per dataset: 4 calibrations x {comb, stou} x {a, b} = 16, plus references.

## Outputs per dataset and variant (registered candidates only)

Effective partners per gene = exp(entropy) of the full row (self slot an outcome in (b)): mean, median, 10/50/90th percentile, min, max, share < 1.5; self mass for (b). For Q0: the fraction of candidate pairs at the p floor (saturation): both q_ij and q_ji at the floor (primary), and either at the floor; share of genes whose top candidate is saturated. Equivalence (Spearman on the registered candidate pairs, about 215 thousand) of each logit with the Q-comb logit and with the N logit. Equivalent global tau slopes at s = 2..6 as part 2 (OLS slope of the logit on the registered s over all upper-triangle pairs with |s - k| <= 0.5; tau = 1/slope; V2 tau for comparison). Fitted shape tables: C2 df per dataset (with C1's fixed df beside it), G0 shape median and 10th to 90th percentile (observed-data null fits), and for G0, C1, C2 the share of observed rows whose proportion of off-diagonal entries above the fitted 99th percentile of the null (G0) or of the row fit (C1, C2) exceeds 1 percent, with the median proportion.

## ABSTENTION CHECK (as part 2 section 5)

Top-1 logit and mean of the top-10 logits per gene, median over genes, observed vs permuted; the fraction of observed genes whose top-1 logit exceeds the median permuted top-1 logit, for C1, C2, G0, Q0 (comb and stou), with the references Q-comb, X-comb, N. Held-out split: the permuted genes scored are those of permutation 10 (its own fit, its own registered candidates: top-50 positive s of that matrix). For G0 and Q0 the null (row fits, pooled values) is built from permutations 1..9 only, and the OBSERVED genes in this check are also scored against the same 1..9 null, so that both sides use one null and the permuted side is never scored against its own fit. C2's df is fitted on permutations 1..9 in this check. C1 and C2 fit their per-row scale on the row being scored (observed row or permutation-10 row, as part 2's X), which involves no permutation pooling. All other tables (effective partners, equivalence, slopes, shapes) use the null from all 10 permutations.

## Predictions (the lead's, written before any number)

1. C1 (df 36 or the dataset's value) has a lighter tail than the observed rows, so its effective partners are smaller than X-comb of part 2 and nearer N.
2. C2 lies between C1 and G0.
3. G0 restores abstention: the fraction of observed genes above the held-out permuted median top-1 logit is at least 0.7 on both datasets.
4. Q0 saturates at its p floor for a large share of candidate pairs (more than a quarter), so its effective partners are large and tied, while G0 does not saturate.
5. G0 effective partners per gene vary across genes more than Q-comb (wider 10-90 range).
6. The equivalent tau of G0 at s = 2..4 is below 1.0.

## Execution

`nsp3_run.R` (`--ds m3d|ecomac --perms 10 --threads 4 [--genes n --tag t]`), `nsp3_figure.R`. Smoke on a random gene subset (seed AD$seed) in the foreground at nice -n 19; the full run as one `clr-sched` job (`# mem`, `# cpus` at most 4; memory at least 2.5 times the measured whole-process-tree peak; atomic install via `jobs_pc/tmp_edit` then mv into `jobs_pc/sched`; commas in `# after:`). Outputs `results/null_softmax_probe/part3/` (tables, one PNG per dataset of the effective-partner distributions of the variants against local and V2); note `docs/plans/null_softmax_probe_part3_results.md`. Results are not committed by this task; `docs/STATUS.md` is not edited.

## What part 3 does not do

No operator, walk, read-out or truth; no accuracy claim; no tuning (trim 5 percent, lafloor, the comb/stou forms and the rho_hat definition are fixed); the permuted nulls are per gene (row), not per pair, and pooled over the permutations; the observed rho_hat is used in stou; the held-out split is one permutation (10) against nine.
