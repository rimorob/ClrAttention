# Null-calibrated softmax probe, part 2: row-background quantile (Q) and gamma (X) calibrations. Results (exploratory, descriptive, truth-free)

Plan and predictions: `docs/plans/null_softmax_probe_plan_part2.md` (committed before any number). Code `analysis/null_softmax_probe/nsp2_run.R`, `nsp2_figure.R`, job `jobs/8210_nsp2_probe.sh` (both datasets, success, scheduler-measured peak 4.1 GB, declared 20 GB). Tables and figures: `results/null_softmax_probe/part2/` (`effective_partners_<ds>.csv` with all 22 variant rows, `equivalence_`, `slopes_`, `jaccard_`, `gamma_shape_gof_`, `abstention_`, `per_gene_`, `gate_`, `effective_partners_distributions_<ds>.png`). No truth was read or scored, no walk or read-out, nothing tuned. Gates (V2 tau, V2 and local summaries, both Spearman values, part-1 N-a median) pass to 1e-6 on both datasets. 3 permutations (the part-1 seeds, refitted: no MI matrices were cached). The Stouffer divisor is sqrt(2(1 + rho_hat)) (unit variance), not the brief's literal sqrt(1 + rho_hat); the literal form would multiply every s, and every slope below, by sqrt 2. Nothing below says any variant is better or worse. M3D 4297 genes, EcoMAC 4189.

## 1. Equivalence of the Stouffer-type and the quantile-combination forms (Spearman)

| | M3D | EcoMAC |
|---|---|---|
| logit Q-comb vs Q-stou, 215k registered candidate pairs | 0.940 | 0.941 |
| Q-comb vs part-1 N logit, candidates | 0.877 | 0.871 |
| Q-stou vs N, candidates | 0.918 | 0.918 |
| Q-comb vs X-comb, candidates | 0.873 | 0.850 |
| Q-comb vs Q-stou, 1M random pairs (all pairs) | 0.995 | 0.996 |
| Q-comb vs X-comb, 1M random pairs | 0.999 | 0.999 |
| registered s vs Q-comb / Q-stou, random pairs | 0.889 / 0.915 | 0.894 / 0.917 |
| registered s vs X-comb / X-stou, random pairs | 0.890 / 0.918 | 0.895 / 0.919 |

Over all pairs the two combination forms are almost the same ranking (0.995); on the selected candidate pairs the agreement is lower (0.94), because the candidates are the extreme corner, where rank-based and normal-score combinations differ most. The registered Stouffer s agrees with the quantile combinations at 0.89 to 0.92 over all pairs, closer to the Stouffer form of the row quantiles. The numbers differ in scale, as the following sections show (the full 5 x 5 table for candidates is in `equivalence_<ds>.csv`). Mean Jaccard of the registered and the smallest-p candidate set per gene: Q-comb 0.69 / 0.70, Q-stou 0.85 / 0.86, X-comb 0.65 / 0.64, X-stou 0.79 / 0.79 (M3D / EcoMAC).

## 2. Effective partners per gene (registered candidates; the -cand variants are within 0.2 to 1.1 of the mean, all in the CSV)

| dataset | variant | mean | median | 10 / 90th pct | max | share < 1.5 | Spearman (row-max s, row-max weight) | logit range, first minus last candidate (median) |
|---|---|---|---|---|---|---|---|---|
| M3D | Q-comb-a | 25.6 | 25.8 | 9.9 / 40.6 | 49 | 0.0005 | 0.452 | 3.49 |
| M3D | Q-stou-a | 21.8 | 21.6 | 7.9 / 36.3 | 45 | 0.0002 | 0.476 | 3.98 |
| M3D | X-comb-a | 17.8 | 15.2 | 1.1 / 40.2 | 49 | 0.153 | 0.850 | 4.52 |
| M3D | X-stou-a | 14.4 | 8.8 | 1.0 / 37.4 | 49 | 0.202 | 0.859 | 5.74 |
| M3D | N-a (part 1) | 2.09 | 1.07 | 1.0 / 3.85 | 37 | 0.657 | 0.756 | 23.4 |
| M3D | local / V2 | 10 / 10 | 10 / 5.44 | 10 / 10; 1.03 / 26.8 | 10; 46 | 0; 0.216 | 0.203; 0.774 | |
| EcoMAC | Q-comb-a | 25.7 | 26.1 | 11.1 / 39.8 | 48 | 0 | 0.480 | 3.43 |
| EcoMAC | Q-stou-a | 22.1 | 22.1 | 9.1 / 35.2 | 45 | 0 | 0.504 | 3.94 |
| EcoMAC | X-comb-a | 14.4 | 8.2 | 1.0 / 37.5 | 48 | 0.212 | 0.853 | 5.43 |
| EcoMAC | X-stou-a | 11.0 | 4.09 | 1.0 / 33.4 | 48 | 0.289 | 0.868 | 7.44 |
| EcoMAC | N-a (part 1) | 1.76 | 1.02 | 1.0 / 3.04 | 30 | 0.706 | 0.795 | 28.0 |
| EcoMAC | local / V2 | 10 / 10 | 10 / 4.95 | 10 / 10; 1.02 / 27.4 | 10; 46 | 0; 0.249 | 0.285; 0.833 | |

The null-slot versions (b) are the same as (a) to within 0.3 effective partners: the self mass has a median of 3e-4 (Q-comb) and below 1e-4 for the others, because every candidate has odds in the tens to thousands. The largest logit of any candidate is bounded for Q (median top logit 6.6 Q-comb, 8.6 Q-stou on both datasets; the ceiling of Q-comb is log((1 - p)/p) with p about 2/(G - 1), 7.7 on M3D). Q gives a flat weight profile over the 50 candidates (logit range first to last about 3.5 to 4); X gives a profile between Q and the part-1 N (range 4.5 to 7.4 against 23 to 28 for N). Figure: `effective_partners_distributions_m3d.png`, `_ecomac.png` (left panel registered candidates, right panel smallest-p candidates, with local and V2).

## 3. Gamma row fits (X) and goodness of fit

| | M3D observed | M3D permuted | EcoMAC observed | EcoMAC permuted |
|---|---|---|---|---|
| shape: median (10th - 90th) | 3.10 (2.18 - 4.45) | 9.07 (7.28 - 10.9) | 3.82 (2.66 - 5.60) | 16.97 (14.3 - 20.5) |
| share of rows whose proportion above the fitted 99th percentile exceeds 1 percent | 0.800 | 1.000 | 0.831 | 0.99 |
| median of that proportion (nominal 0.01) | 0.0233 | 0.0286 | 0.0246 | 0.0165 |
| rho_hat (Q / X, observed or permuted) | 0.665 / 0.671 | 0.889 / 0.899 | 0.686 / 0.683 | 0.782 / 0.784 |

Theoretical shape for a chi-square null with B = 7 (M3D): (B - 1)^2 / 2 = 18 (B not stated for EcoMAC). All 4189 to 4297 row fits converged in every matrix; no tail was floored. The observed rows fit much lower shapes than the permuted rows (a more skewed bulk) and in the permuted matrices the shape is nearly one value per dataset (M3D about 9, EcoMAC about 17).

## 4. Local slope of the logit with respect to s (OLS in a window of s +/- 0.5, all pairs with s at least 1.5; equivalent tau = 1/slope; V2 tau 0.541 M3D, 0.619 EcoMAC)

| s | Q-comb (M3D / EcoMAC) tau | Q-stou tau | X-comb tau | X-stou tau | N tau |
|---|---|---|---|---|---|
| 2 | 1.09 / 1.07 | 0.99 / 0.98 | 0.85 / 0.87 | 0.75 / 0.75 | 0.415 |
| 4 | 1.17 / 1.24 | 0.99 / 1.04 | 0.76 / 0.74 | 0.58 / 0.54 | 0.238 |
| 6 | 1.93 / 2.01 | 1.73 / 1.75 | 0.55 / 0.57 | 0.37 / 0.37 | 0.163 |

(The slopes at s = 3 and 5 and the pair counts, 668k pairs at s = 2 down to 14k at s = 6, are in `slopes_<ds>.csv`; the N column reproduces the part-1 secant values.) Q-stou has slope close to 1 over s = 2 to 4, i.e. its logit rises about one nat per unit of s, and flattens above s = 5; X steepens with s and X-stou passes V2's single tau near s = 5.

## 5. Abstention check (observed vs the 3 permuted matrices; top-1 logit and mean of the top-10 logits per gene, median over genes; permuted pooled over 3 permutations)

| dataset | calibration (registered candidates) | top-1 obs / perm | top-10 mean obs / perm | fraction of observed genes with top-1 above the permuted median |
|---|---|---|---|---|
| M3D | Q-comb | 6.57 / 7.27 | 4.88 / 6.07 | 0.24 |
| M3D | Q-stou | 8.61 / 8.38 | 6.71 / 7.09 | 0.56 |
| M3D | X-comb | 8.41 / 12.7 | 6.26 / 9.81 | 0.25 |
| M3D | X-stou | 11.4 / 14.3 | 8.75 / 11.2 | 0.33 |
| M3D | N (part 1) | 33.7 / 40.7 | 21.9 / 28.1 | 0.39 |
| EcoMAC | Q-comb | 6.55 / 7.24 | 4.93 / 5.85 | 0.24 |
| EcoMAC | Q-stou | 8.50 / 8.74 | 6.70 / 7.22 | 0.42 |
| EcoMAC | X-comb | 9.43 / 9.19 | 6.73 / 7.05 | 0.52 |
| EcoMAC | X-stou | 13.2 / 11.2 | 9.51 / 8.73 | 0.62 |
| EcoMAC | N (part 1) | 38.0 / 26.8 | 23.0 / 18.9 | 0.71 |

No calibration separates observed from permuted genes in the same direction on both datasets: on M3D the permuted top logits are as large as or larger than the observed ones for every calibration (fractions 0.24 to 0.56), on EcoMAC the X and N fractions are above one half (0.52 to 0.71) and Q-comb and Q-stou are below (0.24, 0.42). For Q-comb the 90th percentile of the observed top-1 equals that of the permuted (7.67, the ceiling), so at least a tenth of the genes in both reach the maximum. The -cand variants give the same top-1 and top-10 values within rounding (the best pairs lie in both sets).
## 6. Predictions in the plan against what was measured

1. Equivalence: holds (0.94 Q-comb/Q-stou, 0.87 with N, Q-comb with X-comb weaker: 0.87 and 0.85).
2. Q has many effective partners (median 22 to 26 > 15), (a) = (b), Q-stou below Q-comb: holds.
3. X median below 5 and close to N: not met (median 8.2 to 15 except EcoMAC X-stou 4.1; X lies between Q and N, nearer V2).
4. Gamma shape: median within a factor 2 of 18 not met for the observed rows (3.1, 3.8) nor, for M3D, the permuted rows (9.1); the permuted shapes are tight (10 to 90 percent within a factor 1.5) and the observed share above the fitted 1 percent tail exceeds one half (0.80, 0.83): met.
5. Abstention: Q fraction near one half not met (Q-comb 0.24 on both), X clearly above one half met on EcoMAC only.
6. Jaccard 0.2 to 0.6: not met (0.64 to 0.86; the sets overlap more than predicted).
7. Q flatter than N (tau above V2) and X steeper than Q: met.

## What was not done

No operator, walk, read-out or truth; 3 permutations (not 10); rho_hat is the observed correlation; a fixed 5 percent truncation and the truncated (not censored) gamma likelihood; B = 7 is used for both datasets in the shape reference; the literal sqrt(1 + rho_hat) Stouffer divisor was not run; the slope windows use all pairs with s at least 1.5, not only the candidate pairs; the -cand variants for the abstention check are reported but coincide with the registered ones to rounding.
