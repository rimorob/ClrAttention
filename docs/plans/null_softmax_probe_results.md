# Null-calibrated softmax probe on M3D and EcoMAC: results (exploratory, descriptive, truth-free)

Plan: `docs/plans/null_softmax_probe_plan.md`. Code: `analysis/null_softmax_probe/nsp_run.R`, `nsp_figure.R`, job `jobs/8200_nsp_probe.sh` (both datasets, success, peak 1.8 GB scheduler-measured, declared 20 GB). Tables and figure: `results/null_softmax_probe/` (`null_check_<ds>.csv`, `lfdr_histogram_<ds>.csv`, `slopes_<ds>.csv`, `effective_partners_<ds>.csv`, `per_gene_<ds>.csv`, `gate_<ds>.csv`, `effective_partners_distributions.png`). No truth file was read or scored, no walk or read-out was run, and nothing was tuned. Only 3 permutations (seeds ED seed + 7000 + p, p = 1..3) were used instead of 10; no cached permuted-data CLR matrices existed, so the permuted fits were recomputed. Gates against the stored recipe-ladder and global-temperature tables (V2 tau, V2 effective-partner summary, both Spearman values, local median and max weight) pass to 1e-6 on both datasets. Nothing below says that any variant is better or worse.

## 1. Null check (permuted data, all upper-triangle pairs, 3 permutations pooled)

| | M3D | EcoMAC |
|---|---|---|
| Var of s_perm, unclipped | 1.923 | 1.802 |
| rho(z_ij, z_ji) in permuted data, unclipped | 0.927 | 0.809 |
| 1 + rho | 1.927 | 1.809 |
| rho, observed data, unclipped / clipped | 0.644 / 0.589 | 0.676 / 0.631 |
| registered (clipped) s_perm: mean, sd | 0.540, 0.987 | 0.556, 0.885 |
| share above 2 / 3 / 4 (clipped s_perm) | 0.085 / 0.036 / 0.0153 | 0.081 / 0.027 / 0.0084 |
| nominal normal 2 / 3 / 4 | 0.0228 / 0.00135 / 3.2e-5 | same |

The prediction Var(s_perm) = 1 + rho > 1 holds for the unclipped score (agreement to 0.004 and 0.007), so nominal normal p-values are too small: the permuted score exceeds 4 sigma about 480 times (M3D) and 270 times (EcoMAC) more often than nominal. The correlation between z_ij and z_ji is high under permutation because both are the same MI value standardised by two row statistics. The registered clipped score has a point mass at zero, a mean of about 0.54 and an sd near 0.9 to 1.0, so the all-pairs mean and sd are not the moments of its upper tail. Observed upper-tail shares (M3D 0.074 / 0.029 / 0.0111 above 2 / 3 / 4) are below the permuted shares in the range 2 to 10 on M3D (histogram file); on EcoMAC the observed counts exceed the permuted counts only from s of about 5 upward.

## 2. Calibrations (observed M3D: empirical null mean 0.540, sd 0.987; EcoMAC 0.556, 0.885)

Local slope of the log-odds (secant over s +/- 0.5) and the equivalent global tau = 1 / slope (V2 tau: M3D 0.5412, EcoMAC 0.6188):

| s | N slope (tau) | E slope, M3D (tau) | E slope, EcoMAC (tau) |
|---|---|---|---|
| 2 | 2.44 (0.41) | 2.11 (0.47) | 2.46 (0.41) |
| 3 | 3.29 (0.30) | 2.88 (0.35) | 3.48 (0.29) |
| 4 | 4.23 (0.24) | 3.81 (0.26) | 4.66 (0.21) |
| 5 | 5.19 (0.19) | 4.79 (0.21) | 5.89 (0.17) |
| 6 | 6.16 (0.16) | 5.78 (0.17) | 7.13 (0.14) |

N and E give a temperature that falls with s (about 1/s) and is below V2's single tau at every s from 2 to 6. F is a step function of s (secant slope 0 inside a bin). The local fdr is pi0 = 0.851 on M3D and 1 (the permuted central counts exceed the observed) on EcoMAC. On M3D the isotonic lfdr equals the ceiling (1 - 1e-12) in every bin up to s = 10 (permuted counts are at or above observed counts there), so log-odds are -27.6 for all candidates with s <= 10 and the variant is informative only above 10 (0.09 in the overflow bin). On EcoMAC the lfdr is 1 up to about s = 4, 0.81 at 5, 0.13 at 8, 0.004 above 10.

## 3. Effective partners per gene (exp(entropy) of the full row; self slot counted as an outcome in (b))

| dataset | variant | mean | median | 10 / 90th pct | min - max | share < 1.5 | self mass: median, share > 0.5 | Spearman (row-max s, row-max weight) |
|---|---|---|---|---|---|---|---|---|
| M3D | N-a | 2.09 | 1.07 | 1.00 / 3.85 | 1 - 36.7 | 0.66 | | 0.756 |
| M3D | N-b | 2.09 | 1.07 | 1.00 / 3.85 | 1 - 36.7 | 0.66 | 2e-15, 0.00 | 0.756 |
| M3D | E-a | 2.30 | 1.09 | 1.00 / 4.33 | 1 - 39.7 | 0.64 | | 0.768 |
| M3D | E-b | 2.30 | 1.09 | 1.00 / 4.33 | 1 - 39.8 | 0.64 | 6e-14, 0.00 | 0.768 |
| M3D | F-a | 28.8 | 50.0 | 1.00 / 50.0 | 1 - 50.0 | 0.20 | | 0.749 |
| M3D | F-b | 2.89 | 1.00 | 1.00 / 5.86 | 1 - 49.9 | 0.64 | 1.00, 0.65 | 0.817 |
| M3D | local | 10 | 10 | 10 / 10 | 10 - 10 | 0 | | 0.203 |
| M3D | V2 | 10 | 5.44 | 1.03 / 26.8 | 1 - 46.4 | 0.22 | | 0.774 |
| EcoMAC | N-a | 1.76 | 1.02 | 1.00 / 3.04 | 1 - 29.8 | 0.71 | | 0.795 |
| EcoMAC | N-b | 1.76 | 1.02 | 1.00 / 3.04 | 1 - 29.8 | 0.71 | 3e-17, 0.00 | 0.795 |
| EcoMAC | E-a | 1.60 | 1.01 | 1.00 / 2.61 | 1 - 26.9 | 0.74 | | 0.794 |
| EcoMAC | E-b | 1.60 | 1.01 | 1.00 / 2.61 | 1 - 26.9 | 0.74 | 6e-19, 0.00 | 0.793 |
| EcoMAC | F-a | 11.2 | 7.79 | 1.89 / 26.3 | 1 - 50.0 | 0.07 | | 0.130 |
| EcoMAC | F-b | 11.1 | 7.87 | 1.92 / 26.1 | 1 - 45.4 | 0.06 | 0.036, 0.057 | 0.370 |
| EcoMAC | local | 10 | 10 | 10 / 10 | 10 - 10 | 0 | | 0.285 |
| EcoMAC | V2 | 10 | 4.95 | 1.02 / 27.4 | 1 - 46.4 | 0.25 | | 0.833 |

Local rule (read from `clr:::.softmax_rows`): top-50 positive scores per gene; uniform over the candidates if there are at most 10; otherwise a per-gene temperature so that exp(entropy) = 10 (every gene of both datasets has more than 10 candidates, so the local effective partners are exactly 10). Closest stored ladder point by median effective partners: N and E at T-3.00 to T-3.50 (tau 0.09 to 0.125) on both datasets; M3D F-a T+2.00 and F-b T-4.00; EcoMAC F at T-0.50 (tau 0.71). In the null-slot conversion (b) the self mass is negligible for N and E because the odds of the top candidates are enormous (log-odds 4 to 20 and above at s = 2 to 6); the 1e300 cap was reached only at very large s. Genes without a positive candidate: none on either dataset. Figure: `results/null_softmax_probe/effective_partners_distributions.png` (share of genes with effective partners at most x, six variants against local and V2).

## What was not done

No operator was built from these weights, no walk or read-out, no scoring against any truth, so nothing here shows an effect on accuracy. Only 3 permutations (tail rates above 4 sigma rest on about 27 million pooled pairs but only three realisations of the permutation). The null is the all-pairs null; candidate pairs are selected maxima, so it is not exchangeable with them (this is the reason the F calibration is dominated by the permuted tail up to s = 10 on M3D). The histogram has a fixed width (0.1, range 10) and the isotonic fit is unweighted, both fixed in advance and untuned; the result for F, especially on M3D, depends on those choices.
