# Signed first score and empirical-distribution z: rescoring plan

Written before any score of this plan exists. Spent data only (yeast, Kemmeren, M3D, EcoMAC, K562, HepG2). B. subtilis stays sealed; no held-out battery truth is scored. Exploratory: it informs what gets frozen, and is not itself a confirmatory test.

## Questions
1. Do results change when negative z is kept at the first step (decision already taken: no clipping where Stouffer combines)?
2. Does an empirical-distribution z do better or worse than the mean-and-standard-deviation z as attention input?
3. How do the two CLR comparators (signed Stouffer, and the 2007 Euclidean rule) compare?

## Definitions
- **Normal z:** the package's row z of mutual information, no clipping.
- **Empirical z:** for gene i, rank its G-1 mutual-information values from the largest (rank 1; ties take the average rank); p = rank / G; z = qnorm(1 - p). No shuffling and no fitted distribution. The column gene's value uses its own row.
- **First score** (both kinds of z): (z_ij + z_ji) / sqrt(2). Partners of a gene are its top 50 genes with a positive first score.
- Walk (stay one half, 9 steps) and read-outs are unchanged from the bridging check.

## Arms
| Name | First score | Attention width | Read-out |
|---|---|---|---|
| Unit width, signed | normal z | 1 | sign kept |
| Local + symmetrised-log, signed | normal z | 10 effective partners per gene | symmetrised-log |
| Empirical z, unit width | empirical z | 1 | sign kept |
| Empirical z, matched width | empirical z | one width per dataset giving the same mean effective partners as "unit width, signed" (chosen without truth) | sign kept |
| Empirical z, local + symmetrised-log | empirical z | 10 effective partners per gene | symmetrised-log |

**Comparators:** CLR signed Stouffer, (z_ij + z_ji)/sqrt(2) used directly as the pair score; CLR 2007 Euclidean, sqrt(max(0,z_ij)^2 + max(0,z_ji)^2), the rule of the original paper (its clipping is part of that definition).

**Continuity (descriptive):** the previous clipped-first-score versions of the two co-primaries and of CLR Stouffer. They must reproduce the stored bridging-check scores (gate, tolerance 1e-6 relative) before anything else is read.

## Measures
As in the bridging check: TF-to-gene and co-membership average precision over base rate, Q = their product, regret against the best of the non-continuity arms and comparators; genes with no known edge excluded. Paired regulator-block bootstrap (1,000 replicates), plain and clustered (Jaccard 0.25 clusters, as in the overlap addendum), same resample for every arm. Also report per dataset: mean effective partners of every arm, and the share of partner sets that differ from the clipped version.

## Contrasts and rules, fixed now
For each contrast: log(Q ratio) per dataset with interval, and the unweighted mean over the six datasets with its bootstrap interval.
1. Signed minus clipped, for each co-primary. The signed version is used whatever the result (decision taken); the size is reported.
2. Each empirical-z arm minus its normal-z counterpart. Empirical z replaces normal z only if the six-dataset mean log ratio is above 0 with a 95 percent interval excluding 0 AND no dataset is significantly worse (one-sided, Holm over six). Otherwise normal z stays, as the simpler and established choice. Choosing the best of the empirical arms after seeing scores is not allowed: the matched-width arm is the one compared with "unit width, signed".
3. Signed Stouffer CLR minus Euclidean CLR: reported; both remain comparators.
4. Each co-primary against each comparator: reported per dataset.

## Predictions
- P1: signed and clipped first scores differ by less than 0.05 in log Q on every dataset for both co-primaries.
- P2: empirical z at unit width is worse than normal z at unit width on M3D and EcoMAC (attention too flat).
- P3: empirical z at matched width is within 0.10 in log Q of normal z on at least four datasets, and does not meet rule 2.
- P4: signed Stouffer CLR is at least as good as Euclidean CLR on at least four datasets.

## Limits
These six datasets have been used many times; nothing here is held out. Spread and power figures in the two preregistration drafts must be recomputed for whichever version is frozen.
