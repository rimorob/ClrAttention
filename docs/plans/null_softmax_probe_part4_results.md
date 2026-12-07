# Null-calibrated softmax probe, part 4: Rayleigh q-values, Efron empirical null per row, higher criticism per row. Results (exploratory, descriptive, truth-free)

Plan, gate and predictions: `docs/plans/null_softmax_probe_plan_part4.md` (committed before any number). Code `analysis/null_softmax_probe/nsp4_run.R`, `nsp4_figure.R`, job `analysis/null_softmax_probe/jobs/8230_nsp4_probe.sh` (both datasets, success, scheduler-measured peak 3.1 GB, declared 24 GB, 6 minutes). Tables and figures: `results/null_softmax_probe/part4/` (`effective_partners_<ds>.csv` all variants, `hc_`, `efron_fits_`, `efron_rows_observed_`, `jaccard_`, `equivalence_`, `slopes_`, `gate_` (reuse checks), `gate_arms.csv`, `per_gene_`, `effective_partners_distributions_<ds>.png`). No truth was read or scored, no walk or read-out, nothing tuned. Reuse gates pass on both datasets (recomputed clipped s equals `f$clr_scores` to 7e-14, V2 tau and V2 median to 1e-15, part-2 Q-comb-a median to 1e-15). M3D 4297 genes, EcoMAC 4189 (all have at least one positive candidate).

**Unit.** Effective partners = exp(entropy) of the gene's attention row: 1 = one partner, 50 = flat over all 50 candidates.

**Arrays.** Z = unclipped row-standardised z (registered formula), Zc = its clip at 0 (checked against `f$clr_scores`). R: r^2 = Zc_ij^2 + Zc_ji^2, p = exp(-r^2/2). E and the Gaussian p of H: unclipped Stouffer t = (Z_ij + Z_ji)/sqrt(2 (1 + rho_hat)), rho_hat = 0.644 (M3D), 0.676 (EcoMAC). Storey pi0 (lambda 0.5) = 1.000 on both datasets (so R-glob is plain BH over about 9 million pairs); 1.6 percent of pairs have a global q at most 0.05 (R-row 1.8 percent), about the size of the candidate sets (top 50 of each gene). Arm E is an own implementation of central matching (locfdr is not installed): 88 of 4297 (M3D) and 146 of 4189 (EcoMAC) observed rows used the flagged fallback (median and MAD, pi0 = 1): 69 and 121 for `glm` non-convergence, 19 and 25 for fewer than 5 bins in the window; none of the permutation-10 rows. Empirical null on observed rows, median (10 - 90th pct): mu0 -0.31 (-0.57 - 0.10) and -0.29, sigma0 0.68 (0.55 - 0.89) and 0.68, pi0 0.90 (0.84 - 1.00) and 0.90 (share with pi0 = 1: 0.17 and 0.18).

## 1. Effective partners per gene, median (10th / 90th percentile); share below 1.5

| arm, conversion | M3D | EcoMAC |
|---|---|---|
| R-glob (a) plain softmax | 1.10 (1.0 / 5.2); 0.63 | 1.02 (1.0 / 3.7); 0.69 |
| R-glob (b) null slot | 1.10 (1.0 / 5.2); 0.63 | 1.02 (1.0 / 3.7); 0.69 |
| R-glob (c) no softmax | 50.0 (49.4 / 50); 0 | 50.0 (49.6 / 50); 0 |
| R-row (a) | 1.17 (1.0 / 9.7); 0.58 | 1.04 (1.0 / 6.2); 0.65 |
| R-row (b) | 1.16 (1.0 / 9.7); 0.58 | 1.04 (1.0 / 6.2); 0.65 |
| R-row (c) | 50.0 (44.1 / 50); 0 | 50.0 (46.5 / 50); 0 |
| E (a) | 1.01 (1.0 / 3.3); 0.73 | 1.00 (1.0 / 2.6); 0.77 |
| E (b) | 1.01 (1.0 / 3.3); 0.72 | 1.00 (1.0 / 2.6); 0.77 |
| E (c) | 50.0 (50 / 50); 0 | 50.0 (49.9 / 50); 0 |
| H-E (d) set / (e) weighted | 50 (50 / 50); 0 / 50 (49.7 / 50); 0 | 50 (47.4 / 50); 0 / 50 (46.0 / 50); 0 |
| H-R (d) / (e) | 45 (16 / 50); 0 / 43 (15 / 50); 0 | 44 (18 / 50); 0 / 42 (16 / 50); 0 |
| H-G (d) / (e) | 36 (8 / 50); 0.006 / 35 (8 / 50); 0.006 | 33 (9 / 50); 0.005 / 32 (8 / 50); 0.006 |
| local / V2 | 10 / 5.44 (1.03 / 26.8); 0 / 0.22 | 10 / 4.95 (1.02 / 27.4); 0 / 0.25 |

Self mass in (b): median at most 1e-6, share above 0.5: 0 (R-glob, E), 0.001 (R-row) on M3D, 0 on EcoMAC. In (c): median S_i (expected true partners among the 50 candidates) R-glob 49.4 / 49.4, R-row 49.2 / 49.3, E 50.0 / 50.0 (M3D / EcoMAC); share with S_i < 1 is 0 everywhere (the 10th percentile of S_i is 33 to 48), so (c) abstains for no gene and its normalised row is flat. Mass-conserving row A has no self mass for these S_i (full-row effective partners equal the normalised ones). Plain-softmax logits of R and E reach large values (the logit of a q-value near 0), so (a) and (b) coincide and concentrate on one partner, as in parts 1 to 3; the median top candidates of E have lfdr near 0. The share of pairs excluded from slopes because the logit is at the clamp (q = 1, lfdr = 1) is large at s = 2 (R-glob 0.69 of the pairs within 0.5 of s = 2, R-row 0.58, E 0.10 on M3D; EcoMAC the same order).

## 2. Higher criticism (alpha0 = 0.1, p_(k) >= 1/(G - 1)); k* uncapped; held-out permutation 10 (same statistics, arm E refitted on every permuted row, same rho_hat)

| | M3D H-E | M3D H-R | M3D H-G | EcoMAC H-E | EcoMAC H-R | EcoMAC H-G |
|---|---|---|---|---|---|---|
| k* observed: median (10 / 90th) | 143 (51 / 281) | 45 (16 / 118) | 36 (8 / 148) | 137 (46 / 264) | 44 (18 / 108) | 33 (9 / 111) |
| ratio 90th / 10th | 5.5 | 7.4 | 18.6 | 5.7 | 6.0 | 12.3 |
| share k* = 0 / share k* >= 50 (the cap) | 0.003 / 0.905 | 0 / 0.447 | 0 / 0.371 | 0.006 / 0.886 | 0 / 0.434 | 0 / 0.329 |
| k* permuted: median (10 / 90th) | 174 (131 / 217) | 63 (53 / 75) | 46 (38 / 56) | 79 (50 / 115) | 35 (22 / 52) | 25 (15 / 46) |
| HC+ median observed / permuted | 130 / 170 | 38 / 59 | 23 / 42 | 127 / 74 | 38 / 31 | 22 / 18 |
| share observed HC+ > permuted median (paired in CSV) | 0.349 (0.351) | 0.293 (0.290) | 0.259 (0.259) | 0.732 (0.732) | 0.594 (0.616) | 0.562 (0.591) |
| Jaccard of the capped k*-set with the registered top-50: median (10 / 90th) | 1.00 (0.92 / 1.00) | 0.79 (0.32 / 0.96) | 0.72 (0.16 / 1.00) | 1.00 (0.89 / 1.00) | 0.79 (0.36 / 0.96) | 0.66 (0.18 / 1.00) |

The held-out permuted rows have k* of the same order as the observed rows (and larger on M3D) for all three p sources, so with the capped set of 50 the H arms select 50 partners for nearly all genes under H-E. The p threshold at k* is about 2.4e-4 to 3.4e-4 for observed and permuted rows alike (`hc_<ds>.csv`).

## 3. Logit against the part-2 Q-comb logit, slopes

Spearman on the registered candidate pairs (about 215 thousand, 209 thousand): R-glob 0.79 / 0.78, R-row 0.80 / 0.79, E 0.46 / 0.39 (M3D / EcoMAC). Equivalent tau = 1/slope of the logit in s at s = 2, 4, 6 (pairs at the clamp excluded; V2 tau 0.541 M3D, 0.619 EcoMAC): R-glob 0.64, 0.31, 0.18 (M3D), 0.74, 0.31, 0.18 (EcoMAC); R-row 1.24, 0.31, 0.18 and 1.00, 0.30, 0.17; E 0.39, 0.21, 0.13 and 0.37, 0.23, 0.15. All slopes are positive (tau smaller than V2 at s >= 4).

## 4. Gate (fixed in the plan)

Passing arms (both datasets; median effective partners in [2, 40], share below 1.5 at most 0.25, and (b)/(c) abstention share in [0.05, 0.6]): **H-G (d) and H-G (e)** only (medians 36 / 33 and 35 / 32, shares below 1.5 of 0.006). H-E (d), (e) and H-R (d), (e) fail the median bound (43 to 50). R and E (a) and (b) fail the median (1.0 to 1.2) and the share below 1.5 (0.58 to 0.77) and the abstention share; R and E (c) fail the median (50) and the abstention share (0). Per-arm values: `gate_arms.csv`.

## 5. Predictions in the plan against what was measured

1. R-glob median effective partners between 5 and 40 on both datasets: not met (plain softmax 1.10 and 1.02; the no-softmax (c) row has 50, outside the bound at the other end).
2. E abstains for a minority (share self mass above 0.5, or S_i below 1, between 0.05 and 0.5): not met (0 on both datasets, both forms).
3. k* varies widely (90th / 10th percentile at least 5) with median below 50: spread met for all three sources on both datasets (H-E 5.5 and 5.7, H-R 7.4 and 6.0, H-G 18.6 and 12.3); median below 50 not met for H-E (143 and 137), met for H-R (45 and 44) and H-G (36 and 33).
4. HC+ under the empirical null larger for observed than held-out permuted rows for more than 0.7 of genes: not met on M3D (0.349; the observed median 130 is below the permuted 170); met on EcoMAC (0.732).
5. R-row more saturated (smaller effective partners) than R-glob: not met (R-row medians 1.17 and 1.04 against R-glob 1.10 and 1.02; means 4.0 / 2.9 against 2.6 / 2.0).

## What was not done

No operator, walk, read-out or truth; no statement of better or worse; the Efron fit is an own implementation of central matching (the locfdr package is not installed), with fallback rows kept in all tables (2.0 and 3.5 percent of observed rows); `glm` non-convergence in the fallback rows used a kernel density for f in the lfdr; Storey pi0 hit its ceiling of 1; H sets are built from all partners (not only the registered candidates), while (a) to (c) use the registered top-50 positive s; the held-out permuted side is one permutation (10) and uses the observed rho_hat; no candidate sets other than those; no constant was tuned. Results and this note are not committed; `docs/STATUS.md` not edited.
