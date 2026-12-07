# Null-calibrated softmax probe, part 5: residualising each gene on the top K eigengenes. Results (exploratory, descriptive, truth-free)

Plan, closing rule and predictions: `docs/plans/null_softmax_probe_plan_part5.md` (committed before any number). Code `analysis/null_softmax_probe/nsp5_run.R`, `nsp5_figure.R`, job `analysis/null_softmax_probe/jobs/8240_nsp5_probe.sh` (both datasets, success, scheduler-measured peak 2.8 GB, declared 14 GB, 37 minutes for EcoMAC after 14 minutes for M3D). Tables and figures in `results/null_softmax_probe/part5/`: `summary_<ds>.csv` (all read-outs per K), `per_gene_<ds>.csv` (long format, per gene and K), `gate_<ds>.csv`, `saturation_retention_breadth_<ds>.png`, `run_<ds>.log`. No truth was read or scored, no walk, read-out or operator, nothing tuned. Gates (both datasets): K = 0 V2 tau equals the stored value (relative difference 4e-16 and 3e-16), the K = 0 permutation-1 trimmed gamma shape median equals the stored part-2 value (9.0675 on M3D, 16.9766 on EcoMAC, relative difference below 3e-15), and the recomputed clipped Stouffer score equals `clr_scores` to 7e-14 at every K on both datasets (K = 0 uses the unmodified registered matrix).

**Units.** Effective partners = exp(entropy) of the gene's attention row: 1 = one partner, 50 = flat over 50 candidates. SATURATION of a gene = the share of that gene's observed MI row (values against all other genes) that lies above the 99th percentile of the gene's own permuted row (3 permutations pooled, 3 (G - 1) values); a row drawn from the null would give 0.01, 1 means every observed value exceeds the null's 99th percentile. RETENTION = how much of the K = 0 structure survives: mean Jaccard overlap of each gene's top-50 positive-s candidate set at K with its set at K = 0 (1 = identical sets, 0 = disjoint), and the Spearman correlation of s at K with s at K = 0 over the K = 0 candidate pairs.

**Setup.** Matrix = the registered expression matrix (M3D 4297 genes x 466 experiments; EcoMAC 4189 x 2198, ComBat by platform as registered), eigengenes = top K right singular vectors of the row-centred, unscaled matrix; residual = gene profile minus its projection on them; MI, row z (mean over G with zeroed diagonal, sd with G - 1), Stouffer s (clipped for candidates) and a 3-permutation null (seeds p = 1..3, permuting each residual gene across experiments) recomputed at every K. BIC dimension of the spectral pass: `results/spectral_pass` holds single-cell datasets only, no E. coli result is stored, so no K is marked.

## 1. Results (M3D / EcoMAC)

| K | cumulative variance of top K | saturation, median over genes | share of genes with saturation > 0.5 | mean Jaccard vs K = 0 | Spearman s vs s at K = 0 | Q-comb effective partners, median (10 / 90th) | G0-comb effective partners, median (90th) |
|---|---|---|---|---|---|---|---|
| 0 | 0 / 0 | 0.902 / 0.999 | 0.990 / 1.000 | 1 / 1 | 1 / 1 | 25.8 (9.9 / 40.6) / 26.1 (11.1 / 39.8) | 1.00 (1.58) / 1.00 (1.00) |
| 1 | 0.244 / 0.204 | 0.780 / 0.997 | 0.958 / 1.000 | 0.495 / 0.454 | 0.778 / 0.826 | 26.1 (12.3 / 39.9) / 26.0 (12.5 / 39.1) | 1.00 (1.65) / 1.00 (1.02) |
| 2 | 0.340 / 0.293 | 0.693 / 0.995 | 0.896 / 1.000 | 0.399 / 0.342 | 0.668 / 0.671 | 26.0 (13.7 / 39.4) / 25.9 (13.6 / 38.0) | 1.00 (1.71) / 1.00 (1.02) |
| 3 | 0.420 / 0.349 | 0.634 / 0.991 | 0.828 / 1.000 | 0.336 / 0.287 | 0.606 / 0.594 | 25.9 (14.3 / 38.5) / 25.2 (13.7 / 37.6) | 1.00 (1.78) / 1.00 (1.03) |
| 5 | 0.529 / 0.434 | 0.552 / 0.989 | 0.649 / 1.000 | 0.272 / 0.234 | 0.493 / 0.491 | 25.8 (14.7 / 37.9) / 24.7 (13.3 / 36.3) | 1.00 (1.87) / 1.00 (1.05) |
| 10 | 0.669 / 0.561 | 0.419 / 0.971 | 0.275 / 1.000 | 0.174 / 0.163 | 0.350 / 0.383 | 25.1 (15.9 / 36.0) / 24.7 (14.1 / 35.0) | 1.00 (2.00) / 1.00 (1.10) |
| 20 | 0.781 / 0.677 | 0.220 / 0.925 | 0.0005 / 0.999 | 0.130 / 0.128 | 0.331 / 0.372 | 25.4 (17.7 / 34.9) / 24.6 (14.3 / 34.0) | 1.00 (2.12) / 1.00 (1.25) |
| 40 | 0.872 / 0.771 | 0.128 / 0.848 | 0 / 0.979 | 0.083 / 0.104 | 0.303 / 0.354 | 25.5 (18.8 / 33.8) / 23.4 (13.4 / 33.1) | 1.01 (3.19) / 1.00 (1.55) |

Other columns in `summary_<ds>.csv`: saturation against the fitted gamma 99th percentile (M3D 0.924 to 0.215, EcoMAC 0.999 to 0.871 over K = 0 to 40), G0 stou effective partners (equal to G0-comb within 0.01 at the median), the G0 null shape median (M3D 7.85 to 5.47, EcoMAC 15.99 to 9.76 from K = 0 to 40), the V2 temperature (M3D 0.541 at K = 0, 0.757 at K = 1, 1.03 at K = 10; EcoMAC 0.619, 0.886, 1.27), and the unclipped Stouffer score (sd 1.28 to 1.37 on M3D, 1.29 to 1.33 on EcoMAC).

## 2. Closing rule, as fixed in the plan

A K works if on both datasets saturation (median) is below 0.5, mean Jaccard vs K = 0 is at least 0.5 and G0-comb median effective partners is at least 2. Component by component:

- Saturation below 0.5: M3D from K = 10 (0.419; 0.552 at K = 5); EcoMAC at no K in the grid (0.848 at K = 40, with 98 percent of genes still above 0.5).
- Retention at least 0.5: only K = 0. At K = 1 the mean Jaccard is already 0.495 (M3D) and 0.454 (EcoMAC); the Spearman of s stays at or above 0.5 until K = 3 (0.606, 0.594) and is 0.49 at K = 5.
- G0-comb median effective partners at least 2: no K on either dataset (median 1.00 to 1.01 everywhere; the 90th percentile reaches 2.0 at K = 10 and 3.19 at K = 40 on M3D, 1.55 at K = 40 on EcoMAC).

No K works. By the closing rule fixed in the plan, the idea is recorded as closed on E. coli: eigengene residualisation does not produce a null-calibrated, separable module structure here. At the K where M3D saturation drops below 0.5 (K = 10, 67 percent of the variance removed), the mean Jaccard overlap of the top-50 candidate sets with K = 0 is 0.17, i.e. the candidates are mostly different genes. The reading that the top eigengenes carry the regulon structure that the candidates rest on is consistent with this, but the probe does not identify what the eigengenes are (the growth, sigma28 and sigmaS interpretation is from earlier project controls, not re-derived here), and without a truth file does not say whether the new candidates are better or worse.

## 3. Lead's predictions

1. Saturation falls steadily with K but stays above 0.5 until K >= 10 on at least one dataset: holds (M3D 0.902 to 0.128, above 0.5 through K = 5 and below at K = 10; EcoMAC stays 0.85 to 0.999 through K = 40).
2. Mean Jaccard vs K = 0 falls below 0.5 by K between 5 and 10 on at least one dataset: it falls earlier than predicted, below 0.5 already at K = 1 on both datasets (0.495 and 0.454); the statement "below 0.5 by K = 10" holds with room.
3. Therefore no K works: holds.

## 4. What was not done and limits

No truth, walk, read-out or accuracy comparison. No BIC K (not stored for E. coli). Only 3 permutations per K (the 99th percentile of a pooled row rests on 3 (G - 1) = about 12 to 13 thousand values; no held-out check of the null at each K). Eigengenes were fitted on the same matrix whose residuals were scored; genes were not standardised before the SVD, so high-variance genes dominate the eigengenes. The K grid has gaps (no K between 5 and 10, 10 and 20). The EcoMAC eigengenes are those of the ComBat-adjusted matrix. Saturation could not be separated from "residual dependence that is still biology": at K = 40 M3D saturation is 0.128, still above the null's 0.01, and EcoMAC 0.848.
