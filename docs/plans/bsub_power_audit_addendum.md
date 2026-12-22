# B. subtilis held-out test: power recalculated with expression-profile noise

Label-free. Only spent data were used (the learning-curve subsets of six datasets and the regulator-block bootstrap of the bridging check). No B. subtilis expression, truth or regulator file was opened. Code: `analysis/bsub_power_recalc/`; tables: `results/bsub_power_recalc/`. This addendum replaces section 5 of `bsub_power_audit.md` wherever the two disagree.

## 1. What was wrong with the first audit

It scaled the bridging-check noise by 1/sqrt(number of regulators) and counted only one source of noise: which regulators are labelled. A compendium of about 104 profiles (Nicolas 2012 after averaging replicates; 269 arrays if not averaged) adds a second source: which profiles were measured. That noise does not shrink when regulators are added, and the learning curves show it is as large as the first one at N = 100.

## 2. Method

- **Profile noise.** For every spent dataset and n in {72, 104, 150, 269}, the 10 replicate subsets of the learning curves give the 5 x 5 covariance of log Q across the five arms. Whole-laboratory or whole-experiment ("blocked") subsets are used for yeast, M3D and EcoMAC; Kemmeren, K562 and HepG2 have only random subsets and are reported as such. Variance is multiplied by 1/(1 - n/N_dataset) because subsets of a finite compendium overlap (a fresh dataset of size n would vary more). Uncorrected results are in the CSVs; they change the type-level outcome probabilities by at most 0.03 at n = 72 to 104, 0.05 at 150 and 0.08 at 269 (the correction is largest there, up to 2.4 times in variance).
- **Regulator (truth) noise.** The covariance of log Q across arms from the 1,000 regulator-block bootstrap replicates of each dataset, multiplied by N_dataset/N for B. subtilis with N = 50, 100, 150, 200 regulators.
- **Combination.** Variances are added: total = profile + truth, per contrast. This assumes the two sources are independent and additive, as in a crossed design with no profile-by-regulator interaction. It could not be tested (the subsets were not re-bootstrapped); a positive interaction would make the true spread larger, so the totals are, if anything, optimistic.
- **Spent effect.** The true effect is set to the mean log Q of each arm over the replicates at that n. Dataset types are reported separately: growth/deletion (yeast, Kemmeren, M3D, EcoMAC) and pseudobulk perturbation (K562, HepG2). Numbers below are medians over datasets of the type.
- **Simulation.** 4,000 draws of the five log Q values per dataset, n and N from a normal with the combined covariance; the DRAFT's tests and outcome rules applied exactly (Holm over the two primaries for the first test; Holm over three comparators per primary, then over the two per-primary minima).
- **Minimum detectable difference.** (1.96 + 0.84) x total standard error: 80% power at one-sided alpha 0.05 with Holm over two primaries in the worst case. The unadjusted value is 2.49 x standard error and is in the CSV.

## 3. How large is each noise source (n = 104, N = 100)

Standard deviation of the log ratio (0.1 is about 10 percent in Q); median over datasets of each type:

| contrast | profile noise, growth/deletion | regulator noise | total | profile noise, pseudobulk | regulator noise | total |
|---|---|---|---|---|---|---|
| unit temperature / CLR 2007 | 0.11 | 0.12 | 0.19 | 0.07 | 0.14 | 0.16 |
| local attention + symmetrised-log / CLR 2007 | 0.15 | 0.16 | 0.25 | 0.04 | 0.11 | 0.12 |
| unit temperature / local attention + symmetrised-log | 0.11 | 0.12 | 0.18 | 0.04 | 0.07 | 0.09 |

Profile noise is as large as regulator noise at N = 100 and larger at N = 200 (unit temperature / CLR: 0.11 against 0.08). It varies between datasets by a factor of 5: unit temperature / CLR at n = 104 is 0.06 (M3D), 0.10 (EcoMAC, blocked), 0.13 (Kemmeren, random only) and 0.31 (yeast, blocked); blocked subsets are about 3 times noisier than random ones on yeast and EcoMAC and equal on M3D. A compendium of a few studies should be expected to sit at the blocked end. Each standard deviation rests on 10 replicates (about plus or minus 22 percent). For n = 269 arrays that are replicate hybridizations of 104 conditions, the true behaviour lies between the n = 104 and n = 269 rows.

## 4. Minimum detectable difference against CLR 2007

Combined (and, in brackets, regulator-noise-only, which is what the first audit effectively used). Growth/deletion type; pseudobulk type is in `headline_mdd_power.csv`.

| profiles | arm | N = 50 | N = 100 | N = 150 | N = 200 |
|---|---|---|---|---|---|
| 104 | unit temperature | 0.66 (0.46) | 0.52 (0.33) | 0.46 (0.27) | 0.43 (0.23) |
| 104 | local attention + symmetrised-log | 0.83 (0.63) | 0.71 (0.44) | 0.66 (0.36) | 0.62 (0.31) |
| 269 | unit temperature | 0.56 (0.46) | 0.45 (0.33) | 0.41 (0.27) | 0.39 (0.23) |
| 269 | local attention + symmetrised-log | 0.81 (0.63) | 0.69 (0.44) | 0.64 (0.36) | 0.61 (0.31) |

The minimum detectable difference is 1.2 to 1.9 times what the regulator-only bootstrap says, and going from N = 100 to 200 gains only 0.09 at n = 104. The spent advantage over CLR at these sizes (median log ratio) is 0.27 to 0.35 for unit temperature and 0.22 to 0.29 for the local arm on growth/deletion data, and 0.00 to 0.08 on pseudobulk data (K562 and HepG2). Power to detect it, with the combined variance: unit temperature 0.27 to 0.54 at N = 100 (n = 72 to 269, growth/deletion) and 0.04 to 0.08 on pseudobulk; local arm 0.13 to 0.27. Even at N = 200 and 269 arrays the median is 0.63 (unit) and 0.29 (local). If the regulator-only bootstrap is used as the test variance (as the DRAFT's section 6 says), the apparent power is higher (0.6 for unit temperature at n = 104, N = 100) but the test is then wrong, see section 6.

## 5. Regret and "within X percent of the best"

The 95 percent interval of the primary arm's regret (1 - Q / best Q) has half-width 0.13 (unit temperature) and 0.16 (local arm) at n = 104, N = 100 on growth/deletion data (pseudobulk 0.12 and 0.12), and 0.12 and 0.14 at N = 200, against 0.088 and 0.062 in the first audit. The estimate is also biased upward by the maximum over five arms: a true regret of 0.01 to 0.04 is observed as about 0.06 to 0.09. The one-sided 95 percent upper limit of regret is about 0.22 (N = 100) to 0.21 (N = 200) for unit temperature. So "within 5 percent" and "within 10 percent of the best" cannot be demonstrated at any n or N considered; the strongest resolvable statement is "within about 20 to 25 percent". The spent-data regrets (unit temperature 0.00 to 0.03, local arm 0.00 to 0.13 at n = 104) are far below that, so the data would be consistent with a claim of small regret but could not support it.

## 6. What the DRAFT's rules would give (simulation, combined variance; n = 104, N = 100, growth/deletion)

Probability of each outcome if the true effect equals the learning-curve value:

| arm | pass | partial | inconclusive | fail (as drafted) | inconclusive / fail (revised rule, section 6) |
|---|---|---|---|---|---|
| unit temperature | 0.37 | 0.01 | 0.56 | 0.07 | 0.61 / 0.01 |
| local attention + symmetrised-log | 0.26 | 0.00 | 0.59 | 0.14 | 0.72 / 0.02 |
| both primaries pass / at least one passes | 0.23 / 0.40 | | | | |

Pseudobulk-type data: pass 0.05 (unit) and 0.03 (local); fail as drafted 0.40 and 0.49, revised 0.03 and 0.07 (inconclusive 0.92 and 0.90). Across the grid (full table `headline_outcomes.csv`; unit temperature, growth/deletion) the pass probability is 0.23 to 0.34 at n = 72, 0.26 to 0.48 at n = 104, 0.36 to 0.64 at n = 150 and 0.36 to 0.62 at n = 269 for N = 50 to 200; the local arm is 0.14 to 0.47 over the same grid. Most of the remainder is "inconclusive" (0.33 to 0.74 for unit temperature over the grid under the revised rule): the modal outcome of this test is that no claim can be made. Per-dataset pass probability for unit temperature at n = 104, N = 100 ranges from 0.28 (yeast) to 0.47 (M3D), and is 0.03 to 0.06 on K562 and HepG2.

Two defects of the rules as drafted:
1. **Test variance.** The DRAFT takes p-values from the regulator-only bootstrap but the observed difference also carries profile noise. With no true difference between arms, the "primary beats CLR" test then rejects 9 to 19 percent of the time at N = 100 to 200 (n = 104 to 72, growth/deletion; the intended level is at most 5), and some comparator is declared significantly better than a primary 14 to 35 percent of the time, against 1 to 2.5 percent with the combined variance.
2. **Fail definition.** "Point estimate of log(Q / Q_CLR) at or below zero" (with the comparator clause) fires in 7 and 14 percent of runs (unit temperature, local arm) when the true advantage is the spent one and in 50 percent when there is none: a sign of the noise, not a failure. "A comparator better by more than its minimum detectable difference" also overlaps with partial pass; the literal reading moves up to 0.04 between categories at n = 269. The table's "as drafted" column uses: fail first, then pass, partial, inconclusive, the comparator clause applying only if the first test is not significant. The revised rule (now in the DRAFT, section 11) calls a primary failed only if it is significantly worse than CLR 2007 or if the first test is not significant and a comparator is significantly better; a non-significant or negative point estimate is "inconclusive" (no advantage observed). With no true difference the revised rule gives fail 0.05 and pass 0.03 at n = 104, N = 100.

## 7. Borrowed assumptions and the margin at full n

- The spent organisms are not B. subtilis. Effect sizes, retention (Q at n = 104 is 0.33 to 0.83 of Q at full n) and the order of unit temperature against local attention + symmetrised-log (flips with n on Kemmeren, M3D, EcoMAC) are taken from them. The effect on growth-condition data of a gram-positive with 104 conditions from one laboratory is unknown; if it behaves like pseudobulk perturbation data, there is almost no advantage to find (pass at most 0.05 to 0.13).
- Profile noise is estimated from 10 replicates per cell and from finite pools; regulator noise is the bootstrap at full n and is assumed to scale as 1/sqrt(N) and to be unchanged at small n (the bridging check was not repeated at n = 104).
- A margin or minimum detectable difference calibrated at full n is not valid at 100 to 270 profiles: the standard error of a contrast at N = 100 is 1.6 times the regulator-only value and the effect itself is smaller and changes with n. Calibration must use the combined variance.
- A second compendium (the PY79 array set, 403 samples) would reduce only profile noise; regulator noise is shared because the labelled regulators are the same, so the floor is the regulator-only minimum detectable difference (0.33 at N = 100 for unit temperature against CLR).

## 8. What changes in the pre-registration DRAFT

Section 6 (variance now regulator bootstrap plus half-subsets of conditions; tests unchanged otherwise), section 8 (replaced by "Power at the available sample size"), section 9 (what can be resolved), section 10 (regret resolution), section 11 (fail and inconclusive redefined) and a closing list of what the findings change about the ten PI decisions. Arms are renamed descriptively throughout. The ten decisions themselves are unchanged.
