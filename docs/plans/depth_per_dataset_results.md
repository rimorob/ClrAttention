# Can each dataset choose its own walk depth? (results)

Exploratory; six datasets and truths that had all been used before. B. subtilis and Arabidopsis truth files were not touched. Plan and amendments: `depth_per_dataset_plan.md`. Code: `analysis/depth_per_dataset/`. Tables and figure: `results/depth_per_dataset/`.

Q = transcription-factor-to-gene average precision over base rate, times co-membership average precision over base rate. Gains are log Q(depth) / Q(9), so +0.10 is about 10% in Q.

## Summary
1. **Depth 9 stays.** No label-free rule had a positive mean (all six rule-operator pairs are zero or below), and two were significantly worse than 9 at local width (held-out and reproducibility). "No rule passed" by itself says little: **the adoption bar could not have been cleared even by choosing with the truth** (mean of the six best depths +0.003 at unit width and +0.073 at local width, against margins of 0.110 and 0.123).
2. **Gain available with labels, unit width: little or none.** Even the best depth picked with the truth (optimistic) gains at most +0.012 on any dataset.
3. **Gain available with labels, local width with symmetrised-log: possibly some in yeast, not shown elsewhere.** Best depth picked with the truth: yeast (DREAM5) +0.205 at t = 32, Kemmeren +0.128 at t = 24, K562 +0.080 at t = 24, the other three +0.015 or less. Cross-fitted, the fungus mean is +0.140 (interval -0.044 to +0.322); bacterium -0.103, human -0.030. At fixed depths the yeast signal is firmer than the cross-fit suggests: intervals are above zero on Kemmeren at t = 12 and 18 and on yeast DREAM5 at t = 12 to 32 (not corrected for the number of depths; the two share a transcription-factor truth).
4. **The stated expectation held, but it was a weak test.** The cross-fitted gain is below 0.05 in all three organisms at unit width and in two of three at local width. That estimate includes the cost of choosing from about a quarter of the pairs (M3D at unit width: best depth 9, yet cross-fitted -0.10), so it is biased downward.
5. **Whether depth differs by kingdom cannot be tested with these data:** three organisms, each with its own truth source and kind of compendium. The spread between organisms is not clearly larger than the spread between two compendia of one organism.

## Chosen depth per dataset

| Dataset | Best with truth (optimistic) | Held-out (rule behind t = 9) | Reproducibility | Spectral edge | Likelihood (descriptive) | Specific heat (descriptive) |
|---|---|---|---|---|---|---|
| **Unit width** | | | | | | |
| E. coli M3D (cap 96) | 9 | 4 | 32 | 9 | 6 | 96 |
| E. coli EcoMAC (cap 32) | 9 | 4 | 12 | 9 | 6 | 32 |
| Yeast DREAM5 (cap 24) | 9 | 6 | 18 | 9 | 9 | 12 |
| Yeast Kemmeren (cap 18) | 6 | 3 | 9 | 9 | 4 | 12 |
| Human K562 (cap 18) | 9 | 6 | 18 | 9 | 6 | 18 |
| Human HepG2 (cap 18) | 6 | 6 | 18 | 9 | 9 | 18 |
| **Local width** | | | | | | |
| E. coli M3D | 9 | 9 | 96 | 9 | 9 | 32 |
| E. coli EcoMAC | 12 | 9 | 96 | 6 | 9 | 48 |
| Yeast DREAM5 | 32 | 9 | 48 | 9 | 12 | 32 |
| Yeast Kemmeren | 24 | 2 | 48 | 9 | 6 | 32 |
| Human K562 | 24 | 9 | 48 | 12 | 9 | 32 |
| Human HepG2 | 6 | 9 | 96 | 12 | 12 | 32 |

"Cap" is the eligibility limit at unit width (the depth with the largest median perplexity). It changed two choices: HepG2 reproducibility (128 without the cap) and the two E. coli specific-heat choices (128).

## Gain available (stage A)
Cross-fitted gain: depth chosen on one random half of the genes, scored on the other (95% interval).

| Dataset | Unit width | Local width |
|---|---|---|
| E. coli M3D | -0.103 (-0.500, +0.122) | -0.134 (-0.582, +0.066) |
| E. coli EcoMAC | -0.070 (-0.296, +0.084) | -0.073 (-0.519, +0.116) |
| Yeast DREAM5 | -0.018 (-0.136, +0.242) | +0.180 (-0.055, +0.517) |
| Yeast Kemmeren | -0.015 (-0.142, +0.098) | +0.100 (-0.180, +0.275) |
| Human K562 | -0.035 (-0.231, +0.038) | +0.039 (-0.238, +0.191) |
| Human HepG2 | -0.069 (-0.410, +0.046) | -0.100 (-0.466, +0.090) |
| Mean of six | -0.052 (-0.169, +0.031) | +0.002 (-0.155, +0.104) |

- A negative value means that choosing a depth from half the labels did worse, on the other half, than leaving it at 9: the noise in choosing is larger than what there is to gain.
- Each half keeps only pairs with both genes in it, about a quarter of the pairs. A choice made with all labels would be less noisy, so the cross-fit is likely to understate the gain, and the best-of-14 figure overstates it.
- Of the best-with-truth gains, only yeast DREAM5 at local width has an interval above zero (+0.043 to +0.518), and that interval ignores that the depth was picked from 14.

## Adoption rule (stage B)
Mean over six datasets of log Q(rule depth) / Q(9), plain block bootstrap. The clustered bootstrap gives the same verdicts.

| Rule | Operator | Mean (95% interval) | Datasets significantly worse | Passes |
|---|---|---|---|---|
| Held-out | unit | -0.126 (-0.257, +0.010) | Kemmeren | no |
| Held-out | local | -0.041 (-0.070, -0.003) | Kemmeren | no |
| Reproducibility | unit | -0.020 (-0.058, +0.001) | none | no |
| Reproducibility | local | -0.152 (-0.359, -0.034) | M3D, EcoMAC, HepG2 | no |
| Spectral edge | unit | 0.000 (9 on all six) | none | no |
| Spectral edge | local | -0.002 (-0.013, +0.006) | EcoMAC | no |
| Likelihood (descriptive) | unit / local | -0.015 / -0.006 | none / Kemmeren | not eligible |
| Specific heat (descriptive) | unit / local | -0.028 / -0.026 | none / M3D, EcoMAC | not eligible |

- Margins were 0.110 (unit) and 0.123 (local). They are wide because the median is taken over all 13 other depths, including distant ones. The verdict does not depend on them: no rule has a positive mean.
- The spectral-edge rule at unit width gave raw depths of 7.7 to 9.9, all of which round to 9. The permuted-data edge varies too little between datasets (0.88 to 0.90) to move the choice on this grid.
- Reproducibility at local width picks 48 to 96. That helps the two yeast sets (+0.180, +0.048) and hurts E. coli (about -0.5) and HepG2 (-0.141).

## Spread of chosen depth, in doublings

| Choice | Operator | Within bacterium | Within fungus | Within human | Between organisms |
|---|---|---|---|---|---|
| Best with truth | unit | 0.0 | 0.6 | 0.6 | 0.3 |
| Best with truth | local | 0.4 | 0.4 | 2.0 | 1.4 |
| Held-out | unit | 0.0 | 1.0 | 0.0 | 0.6 |
| Held-out | local | 0.0 | 2.2 | 0.0 | 1.1 |
| Reproducibility | unit | 1.4 | 1.0 | 0.0 | 0.6 |
| Reproducibility | local | 0.0 | 0.0 | 1.0 | 1.0 |
| Spectral edge | unit | 0.0 | 0.0 | 0.0 | 0.0 |
| Spectral edge | local | 0.6 | 0.0 | 0.0 | 0.7 |

A difference between organisms could not in any case be attributed to network architecture: each organism has its own truth source and kind of compendium.

## Sinks
At unit width the median perplexity of a row of P^t peaks between t = 18 and t = 96 and then falls. The mean share of row mass on the top 3 stationary genes rises with depth, to 3-9% at t = 128 for unit width and 2-6% for local width.

## What the design could detect (from the independent review)
Chance of detecting a true gain (one-sided 0.025), from the bootstrap standard deviations:

| True gain in log Q | One dataset, fixed depth 24-32 | Cross-fitted, one dataset | Adoption rule (mean of six) |
|---|---|---|---|
| 0.05 | 6-24% | 5-12% | cannot pass |
| 0.10 | 17-70% | 8-36% | at most about 35% |
| 0.20 | 52-100% | 20-89% | |

At unit width, per-depth upper bounds exclude gains above roughly 0.05 to 0.09 at t = 6 to 48 in every dataset. At local width, gains of 0.1 to 0.2 in yeast (less in K562) and any gain specific to one organism are not excluded.

A shared depth of 18 at local width for all six gives a mean of +0.046 (0.011 to 0.093). This was found after seeing the scores: a possible hypothesis for held-out data, not a result, and not adopted.

## How two of the rules behave
The reproducibility rule's null term is the same at every depth, so it does not change which depth is picked; the rule favours walks near the stationary pattern. The spectral-edge rule is centred on 9 by construction and the permuted edge varies by about 3%, so it can hardly return anything but 9.

## Checks
- All six datasets reproduce the stored signed-z scores at t = 9 for both operators (relative difference at most 3e-15).
- The bootstrap's weighted average precision matches the point scores and the earlier R implementation to 1e-9 or better.

## Limits
- Spent truths from one bacterium, one yeast and two human cell lines; no plant scored, no archaeon.
- The plan's "held-out likelihood" and "the rule behind t = 9" are different statistics. The second was used (amendment 2); the likelihood is shown as descriptive and would not have passed either.
- The specific-heat rule uses I - P_sym in place of the graph Laplacian of the reference (Villegas and others, Phys. Rev. Research 4, 033196, 2022), so it is an adaptation.
- A depth that differs between datasets may track the number and kind of experiments rather than the organism.
- The split runs were moved from one job per dataset into parallel lanes part way through. Code path and seeds were unchanged.
- Independent Opus review, 24 Dec: no code error or leakage found, and the depth-9 gates were confirmed. The bootstrap was not rerun. The review's points are incorporated above.

![log Q against depth](../../results/depth_per_dataset/logQ_vs_depth.png)
