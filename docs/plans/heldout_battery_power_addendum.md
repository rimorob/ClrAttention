# Held-out battery: power recalculated with expression-profile noise

Label-free. Only spent data were used (the learning-curve subsets of six datasets and the regulator-block bootstrap of the bridging check). No B. subtilis file and no truth table of a battery dataset was opened. Code: `analysis/battery_power/`; tables: `results/battery_power/`. This addendum replaces section 6 of `heldout_battery_DRAFT.md` wherever the two disagree; the draft carries the same numbers in its new section 6a. Everything below is a proposal until the PI decides.

## 1. What changed in the calculation

The draft's section 6 counted one noise source, which regulators are labelled (bootstrap over regulator blocks, scaled by 1/sqrt(N)). The expression compendium is also a sample. Each dataset's log ratio therefore carries a second variance, from which profiles were measured. It was read off the learning-curve replicates, as in the B. subtilis recalculation.

- **Profile noise.** Standard deviation of log(Q of the arm / Q of CLR 2007) across the 10 replicate subsets per size, multiplied by sqrt(1/(1 - n/pool size)) (subsets of a finite pool overlap) and bias-corrected for 10 replicates. A power law in n (common slope per data type) reproduces the observed values (median ratio 0.98, 10th to 90th percentile 0.70 to 1.30). Growth/deletion type (yeast, Kemmeren, M3D, EcoMAC; whole-study subsets where they exist): variance falls as n^-0.64 (standard error of the exponent 0.11). Pseudobulk perturbation type (K562, HepG2): no fall with n was seen up to n = 400, so the noise is held flat (conservative). Beyond the largest spent n of a dataset the variance falls at most as 1/n and never faster than the fitted slope. A planned dataset takes the median over the spent datasets of its type. M. tuberculosis, P. aeruginosa and Arabidopsis use growth/deletion type; CD4 T cells, GEUVADIS and mouse embryonic stem cells use pseudobulk type (an assumption: GEUVADIS and the stem-cell bank are not pseudobulk screens).
- **Regulator noise.** Bootstrap standard deviation x sqrt(N) per type (median of the spent datasets of the type: unit temperature 1.16 growth/deletion, 1.37 pseudobulk; local attention + symmetrised-log 1.59 and 1.15), divided by sqrt(N planned). The two noises are added as variances.
- **Datasets (n profiles, N regulator blocks).** M. tuberculosis 647, 194 (union bootstrap of both truths, counted once); P. aeruginosa 1,051, 170; Arabidopsis 915, 300 (the stricter rule is not fixed, so N is an assumption); CD4 T cells 577, 200 (577 is the GEO sample count, units after the 50-cell rule unverified); GEUVADIS 462, 156; mouse embryonic stem cells 185, 200 (both counts unverified).
- **Spent advantage.** Mean log ratio of the spent datasets of the type at the planned n (learning-curve means plus the full-size point). Growth/deletion: 0.32 to 0.33 for unit temperature, 0.29 to 0.31 for local attention + symmetrised-log. Pseudobulk: 0.06 to 0.17 and 0.04 to 0.15 (it rises with n on K562).
- **Between-dataset spread (tau).** Restricted maximum likelihood over the six spent datasets, with within-dataset variance = bootstrap + profile noise at full size: 0.060 (unit temperature) and 0.087 (local attention + symmetrised-log); 95% interval 0 to 0.37 and 0 to 0.66. With the bootstrap variance alone the DerSimonian-Laird estimate is 0.091 and 0.127 (the draft's 0.118 is of this kind). Results are given for tau = 0, the spent value and twice it (0.12 and 0.17, about the draft's value).
- **Pooling.** Restricted maximum likelihood, Hartung-Knapp-Sidik-Jonkman (HKSJ) interval, t with k - 1 degrees of freedom; simulation, 100,000 draws per scenario. Minimum detectable difference (MDD) is the 80th percentile of (critical value x standard error - estimate) with all true effects equal: 80% power, one-sided 0.05. Holm over the two co-primaries (worst case 0.025) is given as well.

## 2. Pooled results (k datasets of the typical size of the stratum)

Organism stratum, typical dataset n = 915, N = 194, growth/deletion noise. Pooled standard error (known tau), MDD one-sided 0.05 (Holm over 2 in brackets), and power to detect the spent advantage (unit temperature 0.33, local 0.30) with Holm over 2. Values are unit temperature / local attention + symmetrised-log.

| k | tau | pooled standard error | MDD | power, growth/deletion effect | power, pseudobulk-size effect (0.17, 0.15) |
|---|---|---|---|---|---|
| 2 | 0 / spent / 2x | 0.08 / 0.09 / 0.12 and 0.10 / 0.12 / 0.16 | 0.64 / 0.72 / 0.95 and 0.85 / 0.99 / 1.32 | 0.31 / 0.27 / 0.21 and 0.24 / 0.20 / 0.16 | 0.16 / 0.14 / 0.11 and 0.11 / 0.10 / 0.08 |
| 3 | 0 | 0.063 / 0.085 | 0.25 (0.36) / 0.34 (0.48) | 0.78 / 0.66 | 0.36 / 0.25 |
| 3 | spent | 0.072 / 0.098 | 0.29 (0.41) / 0.39 (0.56) | 0.69 / 0.55 | 0.30 / 0.20 |
| 3 | 2x | 0.094 / 0.131 | 0.37 (0.53) / 0.52 (0.74) | 0.50 / 0.38 | 0.21 / 0.15 |
| 4 | spent | 0.063 / 0.085 | 0.21 (0.27) / 0.28 (0.36) | 0.93 / 0.82 | 0.48 / 0.32 |
| 5 | spent | 0.056 / 0.076 | 0.17 (0.21) / 0.23 (0.29) | 0.99 / 0.93 | 0.64 / 0.44 |

Mammalian stratum (planned trio CD4 T cells, GEUVADIS, mouse embryonic stem cells; pseudobulk noise): k = 3 MDD 0.29 / 0.23 (tau 0), 0.32 / 0.31 (spent), 0.40 / 0.46 (2x); k = 5 copies of a typical dataset (n = 462, N = 200) 0.19 / 0.18 at the spent tau. Power to detect the pseudobulk spent advantage (about 0.11 to 0.13) with Holm: 0.14 / 0.13 at the spent tau, 0.16 / 0.16 at tau 0, 0.11 / 0.09 at 2x; k = 5 only 0.41 / 0.40. If these datasets behaved like growth/deletion data, power would be 0.66 / 0.63. Full grid: `pooled_mdd.csv`, `pooled_power_spent_advantage.csv`.

Planned trio, organism stratum (M. tuberculosis, P. aeruginosa, Arabidopsis): per-dataset standard deviation 0.115 / 0.112 / 0.098 (unit temperature; profile 0.079 / 0.068 / 0.071, regulator 0.084 / 0.089 / 0.067), 1.3 to 1.5 times the regulator-only value. Per-dataset MDD (one-sided 0.05) 0.29 / 0.28 / 0.24 for unit temperature and 0.38 / 0.37 / 0.32 for local attention (`per_dataset_noise_mdd.csv`).

## 3. Probability of each battery-level outcome (planned k = 3)

Revised failure definition used (the battery draft still has the old one): a co-primary fails only if the pooled estimate is significantly worse than CLR 2007 (one-sided, Holm over the two co-primaries, HKSJ). Pass: pooled Holm-adjusted p below 0.05 and no dataset significantly worse than CLR (Holm across datasets, p from the combined variance); partial: pooled test passes and a dataset is significantly worse. Battery level: pass = both co-primaries pass; partial = at least one passes or partially passes, not both pass; fail = none passes and one fails; inconclusive = the rest. The comparator clause of the B. subtilis rule does not apply (the battery has no comparator tests).

| stratum, true effect | tau | pass | partial | inconclusive | fail |
|---|---|---|---|---|---|
| organism, growth/deletion-size | 0 / spent / 2x | 0.67 / 0.56 / 0.38 | 0.13 / 0.15 / 0.14 | 0.20 / 0.30 / 0.48 | 0.00 |
| organism, pseudobulk-size | 0 / spent / 2x | 0.22 / 0.18 / 0.13 | 0.17 / 0.15 / 0.10 | 0.61 / 0.67 / 0.77 | 0.00 |
| mammalian, pseudobulk-size | 0 / spent / 2x | 0.12 / 0.09 / 0.07 | 0.09 / 0.08 / 0.06 | 0.79 / 0.82 / 0.86 | 0.00 / 0.00 / 0.01 |
| either stratum, no difference | spent | 0.01 | 0.03 | 0.91 | 0.045 |

With no true difference the draft's own rule ("fail if the pooled point estimate is 0 or below") fails the battery 59 to 60% of the time; the revised rule 4.5%. The "some dataset significantly worse" flag appears for unit temperature in 8 to 9% of no-difference runs at the spent tau when its p is built from the combined variance and in 17 to 24% when built from the regulator-only variance.

## 4. Does the Hartung-Knapp-Sidik-Jonkman interval hold at 3 datasets?

Yes (100,000 simulated batteries per cell; `hksj_coverage_k3.csv`). Coverage of the 95% interval is 0.947 to 0.951 for both strata, both contrasts and tau = 0, spent and 2x, whether the within-dataset variance is the regulator-only bootstrap or the combined one; the one-sided size is 0.050 to 0.053 (Holm over 2: 0.028 to 0.031). HKSJ rescales by the observed spread, so it absorbs profile noise left out of the weights; the MDD is the same either way. The plain Wald interval of the random-effects estimate is not safe: coverage 0.89 to 0.91 at 2x tau. The truncated variant (variance factor at least 1) is far too conservative at k = 3 (coverage 0.99 to 1.00): same power for a large effect, but for a pseudobulk-size effect 0.10 to 0.31 against 0.22 to 0.54, and at k = 2 none (0.00 to 0.04). The regulator-only variance is wrong only for the per-dataset tests (section 3).

## 5. Sensitivity (k = 3, spent tau, `sensitivity_k3.csv`, `sensitivity_noise_extremes_k3.csv`)

Organism stratum, unit temperature MDD 0.285 (central), 0.25 / 0.32 with profile noise at the lowest / highest spent dataset, 0.26 / 0.38 with regulator noise at the lowest / highest, 0.22 / 0.41 with both; Holm power 0.70 (central), 0.85 to 0.46 over those extremes. Holding profile noise flat beyond the spent range changes the MDD by 0.00, random-only subsets by -0.05. Arabidopsis with N = 100: MDD 0.31, power 0.64. Mammalian: no assumption moves the Holm power for the pseudobulk effect outside 0.09 to 0.16.

## 6. Flags

1. **Arabidopsis decides the organism stratum.** Without it (any pair, k = 2) the unit temperature MDD is 0.70 to 0.75 and the Holm power for the spent advantage 0.27 to 0.29; with all three, 0.29 and 0.70 (spent tau).
2. **Holm over two co-primaries costs power at k = 3** (critical t of 2 degrees of freedom: 4.30 against 2.92): unit temperature 0.70 against 0.88 for a single primary at 0.05. A fixed sequence (unit temperature first, local attention + symmetrised-log only if it passes) keeps both at 0.05: 0.88 and 0.61 (organism, spent tau), against Holm 0.70 and 0.56 (`alternative_decision_rules_k3.csv`).
3. **The mammalian stratum cannot test the pseudobulk-size advantage** (Holm power 0.09 to 0.16 for the planned trio, 0.4 at k = 5). Most likely outcome: inconclusive (0.82).
4. **k = 4 and 5 do not exist inside either stratum** (three planned datasets each); they apply only if datasets are added.
5. **Failure rule** and **per-dataset tests** as in section 3.
6. **Borrowed assumptions.** The effect is taken from spent datasets (per-dataset range 0.08 to 0.56 for unit temperature); tau rests on six datasets (interval 0 to 0.37); profile noise on 10 replicates per cell, extrapolated from n <= 1,500 (growth/deletion) and n <= 400 (pseudobulk); new truths are assumed to have the regulator noise of spent truths (spent range of the standard deviation x sqrt(N): 0.89 to 1.99). The profile-noise estimate for each new dataset will itself be uncertain; HKSJ covers that to first order.
