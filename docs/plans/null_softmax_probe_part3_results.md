# Null-calibrated softmax probe, part 3: fixed-df chi-square, permutation-null gamma and quantile calibrations. Results (exploratory, descriptive, truth-free)

Plan and predictions: `docs/plans/null_softmax_probe_plan_part3.md` (committed before any number). Code `analysis/null_softmax_probe/nsp3_run.R`, `nsp3_figure.R`, job `analysis/null_softmax_probe/jobs/8220_nsp3_probe.sh` (both datasets, success, scheduler-measured peak 5.1 GB, declared 22 GB, 16 minutes for M3D plus EcoMAC). Tables and figures: `results/null_softmax_probe/part3/` (`effective_partners_<ds>.csv` with all variant rows, `saturation_`, `equivalence_`, `slopes_`, `shapes_`, `gof_tail_`, `abstention_`, `per_gene_`, `gate_`, `effective_partners_distributions_<ds>.png`). No truth was read or scored, no walk or read-out, nothing tuned. All gates pass to 1e-6 on both datasets (V2 and local summaries, both Spearman values, the part-1 N-a and part-2 Q-comb-a, X-comb-a, X-comb-b numbers; the permutation-1 refit reproduces the stored part-2 gamma shape median to 1e-4). 10 permutations (seeds p = 1..10; no MI matrices had been cached, so p = 1..3 were refitted and reproduce part 2; p = 4..10 are new). M3D 4297 genes, EcoMAC 4189.

**Units.** Effective partners = exp(entropy) of the gene's attention row: 1 = one partner, 50 = flat over all 50 candidates. Logit = log odds against the null, log((1 - p)/p).

**Corrections and definitions.** B-spline bin count from the registered rule B = round(sqrt((1 + sqrt(1 + 24 N))/2)): M3D N = 466, B = 7, df = 36 (shape 18); EcoMAC N = 2198, B = 11, df = 100 (shape 50). Part 2 used B = 7 (shape 18) as the gamma-shape reference for both datasets, which is wrong for EcoMAC (the right reference is 50). C2: one shared shape fitted to the permuted rows (per-row scale profiled out, rows pooled over permutations). G0 and Q0: per-gene null from the pooled permuted row of the same gene (10 (G - 1) values). The odds cap of 1e300 (fixed in part 1) is reached by G0 on EcoMAC (see section 2): the (b) rows of G0 are cap-limited there and are not comparable with (a).

## 1. Effective partners per gene, plain softmax (a) (the null-slot rows (b) are within 0.1 of (a) except G0 on EcoMAC; all in the CSV). Median (10th / 90th percentile); mean; share < 1.5

| dataset | variant | median (10 / 90) | mean | share < 1.5 |
|---|---|---|---|---|
| M3D | C1-comb / C1-stou | 1.08 (1.0 / 3.17); 1.03 (1.0 / 2.50) | 1.69; 1.50 | 0.66; 0.73 |
| M3D | C2-comb / C2-stou | 2.09 (1.0 / 11.8); 1.72 (1.0 / 7.98) | 4.44; 3.41 | 0.39; 0.46 |
| M3D | G0-comb / G0-stou | 1.00 (1.0 / 1.58); 1.00 (1.0 / 1.63) | 1.15; 1.16 | 0.89; 0.88 |
| M3D | Q0-comb / Q0-stou | 50.0 (50 / 50); 50.0 (50 / 50) | 50.0; 50.0 | 0 |
| M3D | Q-comb / X-comb / N (parts 1-2) | 25.8 (9.9 / 40.6); 15.2 (1.1 / 40.2); 1.07 (1.0 / 3.85) | 25.6; 17.8; 2.09 | 0.0005; 0.15; 0.66 |
| M3D | local / V2 | 10 / 5.44 (1.03 / 26.8) | 10 / 10 | 0 / 0.22 |
| EcoMAC | C1-comb / C1-stou | 1.00 (1.0 / 1.65); 1.00 (1.0 / 1.48) | 1.17; 1.13 | 0.88; 0.90 |
| EcoMAC | C2-comb / C2-stou | 1.13 (1.0 / 3.62); 1.04 (1.0 / 2.83) | 1.89; 1.60 | 0.63; 0.70 |
| EcoMAC | G0-comb / G0-stou | 1.00 (1.0 / 1.005); 1.00 (1.0 / 1.005) | 1.03; 1.03 | 0.97; 0.97 |
| EcoMAC | Q0-comb / Q0-stou | 50.0 (50 / 50); 50.0 (50 / 50) | 50.0; 50.0 | 0 |
| EcoMAC | Q-comb / X-comb / N | 26.1 (11.1 / 39.8); 8.20 (1.0 / 37.5); 1.02 (1.0 / 3.04) | 25.7; 14.5; 1.76 | 0; 0.21; 0.71 |
| EcoMAC | local / V2 | 10 / 4.95 (1.02 / 27.4) | 10 / 10 | 0 / 0.25 |

The 10 to 90 percentile width of G0 (a) is 0.58 (M3D) and 0.005 (EcoMAC); of Q-comb 30.7 and 28.7. Figure: `effective_partners_distributions_m3d.png`, `_ecomac.png` (left comb, right stou; solid (a), dashed (b); C1, C2, G0, Q0, Q-comb, X-comb, local, V2).

## 2. Saturation, logit scale and slopes

| | M3D | EcoMAC |
|---|---|---|
| Q0: candidate pairs with both row quantiles at the floor 1/(n + 1) (n = 10 (G - 1), floor 2.3e-5 / 2.4e-5) | 0.9997 | 1.000 |
| Q0: genes with at least one saturated candidate; genes whose 50 top logits are tied | 1.0; 1.0 (46 to 50 effective partners at minimum) | 1.0; 1.0 |
| G0, C1, C2: candidate pairs with a tail at the -1e4 log floor | 0 | 0 |
| median top-1 logit, observed, G0-comb / C1-comb / C2-comb / Q0-comb | 222 / 43 / 20 / 9.9 | 828 / 105 / 36 / 9.8 |
| equivalent tau at s = 2, 4, 6, G0-comb | 0.025, 0.035, 0.102 | 0.009, 0.010, 0.012 |
| equivalent tau at s = 2, 4, 6, C1-comb | 0.198, 0.142, 0.118 | 0.096, 0.064, 0.051 |
| equivalent tau at s = 2, 4, 6, C2-comb | 0.392, 0.318, 0.269 | 0.264, 0.192, 0.158 |
| Q-comb (part 2) / N at s = 2, 4, 6 | 1.09, 1.17, 1.93 / 0.41, 0.24, 0.16 | 1.07, 1.24, 2.01 / 0.41, 0.24, 0.16 |
| Q0 slope | 1e-3 at s = 2, then 0 (tau 880 at s = 2, Inf above) | 0 (Inf) |

(V2 tau 0.541 M3D, 0.619 EcoMAC; the stou slopes are in `slopes_<ds>.csv`.) G0's logits on EcoMAC reach 828 at the median and exceed the 690.8 (= log 1e300) cap of the null-slot odds for more than half the genes; the G0-b rows (median 2.5 and 3.0 effective partners, mean 12.5 and 13.5, comb and stou) are therefore set by ties at the cap, visible as steps at integers in the dashed EcoMAC curves; the plain-softmax (a) rows do not use the cap. Q0 logits are bounded by the floor (about 10 for comb), every candidate sits on it, so its slope in s is zero and its ranking carries no information inside the candidate set (Spearman with Q-comb 0.024 on M3D and undefined, constant logit, on EcoMAC).

Equivalence on the registered candidate pairs (Spearman with the Q-comb logit / with the N logit, comb forms; stou in the CSV): M3D C1 0.89 / 0.87, C2 0.89 / 0.87, G0 0.59 / 0.58, X-comb 0.87 / 0.89; EcoMAC C1 0.89 / 0.86, C2 0.89 / 0.86, G0 0.65 / 0.65, X-comb 0.85 / 0.87. The stou forms of C1 and C2 correlate 0.82 with Q-comb and 0.93 with N.

## 3. Fitted shape tables

| | M3D | EcoMAC |
|---|---|---|
| C1 fixed df (shape) | 36 (18) | 100 (50) |
| C2 df fitted from the permuted matrices (shape); on permutations 1..9 | 15.27 (7.64); 15.27 | 31.78 (15.89); 31.78 |
| G0 null-fit shape, median (10 - 90th pct); min - max | 7.86 (6.17 - 9.63); 3.97 - 12.9 | 16.0 (13.4 - 19.4); 9.8 - 26.4 |
| part-2 X shape on observed rows, median (10 - 90th) | 3.10 (2.18 - 4.45) | 3.83 (2.66 - 5.60) |
| share of observed rows whose proportion above the fitted 99th percentile exceeds 1 percent; median proportion: C1 | 1.00; 0.189 | 1.00; 0.262 |
| C2 | 1.00; 0.101 | 1.00; 0.158 |
| G0 (null 99th percentile of the permuted row) | 1.00; 0.924 | 1.00; 0.999 |
| G0 check on the held-out permutation 10 rows against the null from 1..9 (nominal 0.01) | 0.9998 of rows above 1 percent; median 0.0184 | 0.959; 0.0131 |

The permuted-row null has a shape of about 8 (M3D) and 16 (EcoMAC), below the theoretical chi-square shape of 18 and 50 for the stated B; the fixed-df and permutation-fitted nulls therefore differ by a factor of 2.4 and 3.1 in df. The observed rows have 19 to 26 percent (C1) or 10 to 16 percent (C2) of their values above the fitted 99th percentile, and 92 percent (M3D) to 99.9 percent (EcoMAC) of an observed row's values lie above the 99th percentile of that gene's permuted null: nearly all observed MI values are larger than the permutation null allows, not only the extreme ones. The held-out permuted rows sit at 1.3 to 1.8 percent above the null 99th percentile (nominal 1.0), so the null is self-consistent across permutations.

## 4. Abstention check (observed vs held-out permutation 10; G0 and Q0 null from permutations 1..9, observed genes scored against the same null; C2 df from 1..9)

| calibration, comb | M3D top-1 obs / perm | M3D top-10 mean obs / perm | M3D fraction | EcoMAC top-1 obs / perm | EcoMAC top-10 mean obs / perm | EcoMAC fraction |
|---|---|---|---|---|---|---|
| C1 | 43.2 / 23.9 | 30.2 / 18.2 | 0.89 | 105 / 23.7 | 71.7 / 17.6 | 0.996 |
| C2 | 19.8 / 10.7 | 14.2 / 8.28 | 0.91 | 35.7 / 8.24 | 24.7 / 6.28 | 0.997 |
| G0 | 222 / 10.6 | 179 / 8.27 | 1.000 | 828 / 8.65 | 656 / 6.63 | 1.000 |
| Q0 | 9.87 / 7.92 | 9.87 / 6.24 | 1.000 | 9.84 / 7.70 | 9.84 / 5.99 | 1.000 |
| Q-comb (own row) | 6.57 / 7.27 | 4.88 / 6.06 | 0.24 | 6.55 / 7.24 | 4.93 / 5.86 | 0.24 |
| X-comb (own row) | 8.41 / 12.7 | 6.26 / 9.84 | 0.25 | 9.43 / 9.19 | 6.73 / 7.04 | 0.52 |
| N | 33.7 / 40.4 | 21.9 / 28.1 | 0.40 | 38.0 / 26.8 | 23.0 / 18.9 | 0.71 |

The stou forms are in the CSV (fractions 0.96 to 1.000 for C1, C2, G0, Q0 on both datasets). A permutation-null calibration (G0, Q0) separates observed from held-out permuted genes completely in this check (fraction 1.000), as does the fixed or fitted chi-square scale (0.89 to 0.9998). For Q0 the observed top-1 equals the ceiling for at least 80 percent of genes (observed 10th and 90th percentile both 9.87 on M3D; the same on EcoMAC), so the separation is by saturation. The own-row calibrations (Q-comb, X-comb, N) do not separate in the same direction on both datasets, as in part 2.

## 5. Predictions in the plan against what was measured

1. C1 has smaller effective partners than X-comb and is near N: holds on both datasets (M3D median 1.08 against X-comb 15.2 and N 1.07; EcoMAC 1.00 against 8.2 and 1.02).
2. C2 between C1 and G0: not met. Median effective partners C1 1.08, C2 2.09, G0 1.00 on M3D; 1.00, 1.13, 1.00 on EcoMAC: C2 is the largest of the three, C1 and G0 are both near 1.
3. G0 fraction of observed genes above the held-out permuted median top-1 at least 0.7: met (1.000 on both datasets); the same holds for C1, C2 and Q0 here.
4. Q0 saturates for more than a quarter of the candidate pairs and G0 does not: met for Q0 (0.9997 and 1.000, 50 effective partners, all tied); G0 is not at its log floor for any pair, but its logits (median top-1 222 and 828) are so large that G0 effective partners are about 1 (a) and, on EcoMAC, the odds cap of (b) is reached.
5. G0 effective partners vary across genes more than Q-comb (wider 10 to 90 range): not met in (a) (range 0.58 and 0.005 against 30.7 and 28.7). In the cap-limited (b) rows on EcoMAC the range is 44 to 45, which is a cap artifact.
6. Equivalent tau of G0 at s = 2..4 below 1.0: met (0.025 to 0.035 on M3D, 0.009 to 0.010 on EcoMAC; far below V2).

## What was not done

No operator, walk, read-out or truth; no statement of better or worse; the nulls are per gene (row) from independent gene permutations, pooled over 10 (9 in the held-out check), not per pair; the observed rho_hat is used in the stou forms; the held-out split is one permutation (10) against nine; the odds cap 1e300 of the null-slot conversion was not changed, so G0-b on EcoMAC is cap-limited; no -cand (smallest-p) candidate sets (registered candidates only); C1 and C2 per-row scale is fitted on the row being scored, also for the permuted genes of the abstention check; trim 5 percent and the log-tail floor -1e4 are fixed. Results and this note are not committed; `docs/STATUS.md` not edited.
