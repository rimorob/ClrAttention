# Null-calibrated softmax probe, part 4: Rayleigh to q-value, Efron empirical null per row, higher criticism per row. Exploratory, descriptive, truth-free

Written before any number of part 4 exists. EXPLORATORY and DESCRIPTIVE. No truth file is read or scored; no walk, no read-out, no tuning of any constant; no claim of better or worse. Everything not restated here (data loading, registered MI/CLR fit, candidates = each gene's top-50 positive registered s, V2, local rule, the odds cap 1e300 of the null-slot conversion, the log-space helpers, gate style) is as in parts 1 to 3 (`null_softmax_probe_plan.md`, `_plan_part2.md`, `_plan_part3.md`). Code: `analysis/null_softmax_probe/nsp4_run.R` (template `nsp3_run.R`), `nsp4_figure.R`.

Why: parts 1 to 3 showed that a Gaussian or chi-square p-value from the Stouffer score gives about 1 effective partner per gene, that an independence-permutation null makes every pair significant (92 to 99.9 percent of every observed row lies above its permuted 99th percentile), and that the own-row quantile has uniform p by construction (no abstention). The PI asked for three constructions that were not tried: Rayleigh p to q-value, an Efron empirical null fitted on each gene's own row, and higher criticism per row.

## Unit

Effective partners = exp(entropy) of the gene's attention row: 1 = one partner, 50 = flat over all 50 candidates.

## Arrays (exactly which array is used where)

- `Z` = UNCLIPPED row-standardised z_ij = (I_ij - mu_i)/sigma_i computed from the registered MI matrix `f$mi` with the formula of `clr_core.cpp` (diagonal zeroed, mu_i = row sum / G over G entries, sigma_i = sqrt(sum of squares / (G - 1)), non-finite z set to 0). `Zc` = pmax(Z, 0), the registered clipped z; (Zc_ij + Zc_ji)/sqrt(2) is CHECKED against `f$clr_scores` (stop above 1e-9).
- Registered candidates and the registered score s (the existing `C = f$clr_scores`, clipped) are used only to define the candidate set (top-50 positive s, `gt_topmat`) and as the x axis of the slopes.
- Arm R: r_ij^2 = Zc_ij^2 + Zc_ji^2 (clipped z, the 2007 Euclidean/Rayleigh form); p_ij = exp(-r_ij^2/2) (2-df chi-square upper tail), kept as log p (no underflow).
- Arm E and the Gaussian p of arm H: t_ij = (Z_ij + Z_ji)/sqrt(2 (1 + rho_hat)), UNCLIPPED Stouffer, rho_hat = Pearson correlation of Z_ij and Z_ji (unclipped) over all upper-triangle pairs (observed fit; the same rho_hat is applied to the held-out permutation). t is symmetric; gene i's row is t_ij for j != i.

## Arm R: Rayleigh to p to q (two ways)

- R-glob: Storey q over all upper-triangle pairs (m = G (G - 1)/2): pi0 = min(1, #(p > 0.5)/(m (1 - 0.5))) (lambda = 0.5, fixed), BH step-up q_(k) = min over k' >= k of pi0 m p_(k')/k', in log space, monotone, q at most 1. The pair's q is used for (i, j) and (j, i).
- R-row: BH within gene i's row of G - 1 pairs, pi0 = 1, same p (q_ij^row for gene i; not symmetric).
- For x = q: odds o = (1 - x)/x, logit l = log(1 - x) - log x computed in log space from log q; l clamped to [-1e4, 1e4] (the log-floor of part 3), no other cap in plain softmax.

## Arm E: Efron empirical null per row (central matching, implemented here because the CRAN package locfdr is not installed)

For each gene's row of t_ij (j != i): 120 equal-width bins over the range of the row; Poisson regression of bin counts on a natural spline of the bin centres, df 7 (`splines::ns`, `glm(family = poisson)`), giving f on the bin centres (log f interpolated linearly at each t_ij); mode x0 = the bin centre with the largest fitted f. Central matching: quadratic fit of log f (OLS over the bin centres within x0 +- 1.5 MAD of the row, MAD = `stats::mad`) log f = a + b x + c x^2, c < 0 required; mu0 = -b/(2c), sigma0 = sqrt(-1/(2c)), pi0 = min(1, f(mu0) sqrt(2 pi) sigma0). lfdr_ij = min(1, pi0 N(t_ij; mu0, sigma0)/f(t_ij)) in log space; lfdr = 1 for t_ij below the mode x0. Empirical-null p-value p0_ij = upper tail of N(mu0, sigma0^2) at t_ij (one-sided upper tail only). FIT FAILURE (any of: fewer than 5 bin centres in the window, `glm` error or non-convergence, c >= 0, non-finite mu0, sigma0 or pi0) is counted per dataset and handled by the fallback mu0 = row median, sigma0 = row MAD, pi0 = 1, flagged; failed rows are kept in all tables and the count is reported.

## Arm H: higher criticism per row

For each gene's row, sorted p_(1) <= ... <= p_(n) with n = G - 1: HC+_i = max over 1 <= k <= alpha0 n with p_(k) >= 1/n of sqrt(n) (k/n - p_(k))/sqrt(p_(k)(1 - p_(k))), alpha0 = 0.1. k*_i = the maximising k (data-driven number of "signal" partners; uncapped k* reported, the set uses min(k*, 50)); the p threshold p_(k*); rows with no admissible k have k* = 0 (abstain). Three p sources: H-E (empirical-null p0 of arm E), H-R (nominal Rayleigh p), H-G (nominal Gaussian upper tail of t with N(0, 1)). Held-out permuted side: permutation 10 of part 3 (matrix recomputed: `ad_fit(ad_permute_genes(X, ED$seed + 7010))`, same code, arm E refitted on each permuted row, same rho_hat); HC+ and k* computed for every permuted gene identically. HC+ comparisons: share of observed genes with HC+_i above the median permuted HC+ (primary, as parts 2 and 3) and the paired share HC+_obs,i > HC+_perm,i.

## Conversions (candidates = registered top-50 positive s; x in {R-glob q, R-row q, E lfdr})

- (a) plain softmax with logit log(1 - x) - log x (weight exp(l - max l), normalised).
- (b) null-slot softmax: o_j = min(exp(l_j), 1e300), weight o_j/(1 + sum o), leftover 1/(1 + sum o) on the gene itself (self mass). Effective partners = exp(entropy of the full row including the self slot).
- (c) no softmax: w_ij = 1 - x_ij, S_i = sum of w over the row's candidates = expected number of true partners among them; effective partners = exp(entropy of w/S_i) (primary for the table); the mass-conserving row A = w/max(1, S_i) with the remainder (1 - S_i, if S_i < 1, else 0) on the gene itself, whose full-row entropy is also reported. A gene is "abstaining" in (c) if S_i < 1.
- (d) adaptive set: for each of H-E, H-R, H-G the top min(k*_i, 50) partners of gene i among ALL G - 1 partners ranked by p (smallest first), uniform weights; effective partners = set size; rows with k* = 0 abstain (reported, excluded from the effective-partner summary).
- (e) the same sets with weights 1 - lfdr_ij of arm E (normalised by their sum S_i for the entropy; S_i < 1 counted as abstaining).
Genes without a positive candidate are excluded from the (a) to (c) summaries (count reported).

## Outputs per dataset and variant

Effective partners per gene: mean, median, 10/50/90th percentile, min, max, share below 1.5. Self mass (b), (c): mean, median, share above 0.5 for (b); S_i summary (median, 10/90th percentile) and share with S_i < 1 for (c). Arm E: per-row count of fit failures and (mu0, sigma0, pi0) summaries. Arm H: k* median, 10/50/90th percentile, share k* = 0, share k* >= 50 (at the cap), HC+ observed against permutation 10 (medians and both shares) for each p source. Spearman across the registered candidate pairs between each logit(1 - x) and the part-2 Q-comb logit (recomputed, `build_Q` + comb). Jaccard of the capped k*-sets with the registered top-50 candidate set per gene (median, 10/90th percentile). Local slope of the log-odds with respect to the registered s at s = 2..6 (OLS of the logit on s over all upper-triangle pairs with |s - k| <= 0.5; tau = 1/slope; pairs at the clamp excluded; for R-row and E the row of the lower index). Figures: one PNG per dataset with the ECDFs of effective partners of the variants against local and V2, and the k* distribution (histogram, log scale) for the three p sources.

## Gate (fixed here, applied to the results, NOT used to tune anything)

An arm passes for later scoring on truths if on BOTH datasets: median effective partners in [2, 40]; share of genes with effective partners below 1.5 at most 0.25; and for (b) the share of genes with self mass above 0.5, and for (c) the share of genes with S_i < 1, between 0.05 and 0.6. (d) and (e) are judged on the first two criteria only (abstention reported). Arms: R-glob, R-row, E x (a), (b), (c); H-E, H-R, H-G x (d), (e). The list of passing arms is reported, nothing else is decided from it.

Reuse gates (the run is also checked, as in part 3): the recomputed clipped s equals `f$clr_scores` to 1e-9; the V2 tau equals the stored `variant_info` to 1e-6 relative; the part-2 Q-comb-a effective-partner median is reproduced to 1e-6.

## Predictions (the lead's, written before any number)

1. The q-value step compresses the dynamic range: R-glob has median effective partners between 5 and 40 on both datasets (the Gaussian p gave 1).
2. E abstains for a minority of genes (share with self mass above 0.5 or S_i below 1 between 0.05 and 0.5).
3. k*_i varies widely across genes (10th to 90th percentile spanning at least a factor of 5) and its median is below 50.
4. HC+ under the empirical null is larger for observed rows than for the held-out permuted rows for most genes (share above 0.7).
5. R-row is more saturated (smaller effective partners) than R-glob.

How they are read: prediction 1 on R-glob (a) median (b and c in the CSV); prediction 2 on E (b) self mass above 0.5 and E (c) S_i below 1, both reported; prediction 3 on the uncapped k* of H-E (H-R, H-G reported); prediction 4 on H-E, primary comparison with the permuted median; prediction 5 on the (a) medians of R-row against R-glob.

## Execution

`nsp4_run.R --ds m3d|ecomac --threads 4 [--genes n --tag t]`, `nsp4_figure.R`. Smoke on a random gene subset (seed `AD$seed`) in the foreground at nice -n 19; the full run as one `clr-sched` job (`# mem`, `# cpus` at most 4; memory at least 2.5 times the measured whole-process-tree peak; atomic install via `jobs_pc/tmp_edit` then mv into `jobs_pc/sched`; commas in `# after:`). Outputs `results/null_softmax_probe/part4/`; note `docs/plans/null_softmax_probe_part4_results.md`. Results are not committed by this task; `docs/STATUS.md` is not edited.

## What part 4 does not do

No operator, walk, read-out or truth; no accuracy claim; no tuning (lambda 0.5, 120 bins, df 7, window 1.5 MAD, minimum 5 bins, alpha0 0.1, clamp 1e4, cap 1e300, the 50-partner cap are fixed here); the locfdr package is not used (not installed, own implementation of central matching, which can differ in detail from the package); the held-out permuted side is one permutation (10) and uses the observed rho_hat; no candidate sets other than the registered top-50 positive s for (a) to (c).
