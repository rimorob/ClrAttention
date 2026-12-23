# Signed first score and empirical-distribution z: rescoring plan

Written before any score of this plan exists. Spent data only (yeast, Kemmeren, M3D, EcoMAC, K562, HepG2). B. subtilis stays sealed; no held-out battery truth is scored. Exploratory: it informs what gets frozen, and is not itself a confirmatory test.

## Questions
1. Do results change when negative z is kept at the first step (decision already taken: no clipping where Stouffer combines)?
2. Does an empirical-distribution z do better or worse than the mean-and-standard-deviation z as attention input?
3. How do the two CLR comparators (signed Stouffer, and the 2007 Euclidean rule) compare?

## Definitions
- **Normal z:** the package's row z of mutual information, no clipping.
- **Empirical z:** for gene i, rank its G-1 mutual-information values from the largest (rank 1; ties take the average rank); p = rank / G; z = qnorm(1 - p). No shuffling and no fitted distribution. The column gene's value uses its own row.
- **Smoothed empirical z (kernel density, principal investigator's addition):** values y = I^(1/3) (cube root), diagonal excluded, n = G-1; Gaussian kernel; Silverman's rule of thumb h_i = 0.9 min(sd, IQR/1.34) n^(-1/5) on y; p_ij = (1/n) sum_k Phi((y_ik - y_ij) / h_i), the value's own kernel included, so p cannot go below 0.5/n and the result is a smoothed rank; z = qnorm(1 - p).
- **Leave-one-out adaptive smoothed z (descriptive only, the local-bandwidth version):** pilot density f(y) with h_i as above; g = exp(mean_k log f(y_ik)); lambda_k = (f(y_ik)/g)^(-1/2) (Abramson); p_ij = (1/(n-1)) sum over k other than j of Phi((y_ik - y_ij) / (h_i lambda_k)), computed in log space. No ceiling, so the size of an isolated value counts. A k-nearest-neighbour bandwidth is not used (its density does not integrate).
- Kernel sums may be restricted to a window of 8 bandwidths on sorted values or interpolated from a fine grid; accuracy is checked against exact evaluation on entries with z above 2 (not on whole rows) and must be within 0.01 in z.
- **First score** (all kinds of z): (z_ij + z_ji) / sqrt(2). Partners of a gene are its top 50 genes with a positive first score.
- Walk (stay one half, 9 steps) and read-outs are unchanged from the bridging check.

## Arms
| Name | First score | Attention width | Read-out |
|---|---|---|---|
| Unit width, signed | normal z | 1 | sign kept |
| Local + symmetrised-log, signed | normal z | 10 effective partners per gene | symmetrised-log |
| Empirical z, unit width | empirical z | 1 | sign kept |
| Empirical z, matched width | empirical z | one width per dataset giving the same mean effective partners as "unit width, signed" (chosen without truth) | sign kept |
| Empirical z, local + symmetrised-log | empirical z | 10 effective partners per gene | symmetrised-log |
| Smoothed empirical z, unit width | smoothed empirical z | 1 | sign kept |
| Smoothed empirical z, matched width | smoothed empirical z | matched as above | sign kept |
| Leave-one-out adaptive smoothed z, matched width (descriptive) | leave-one-out adaptive z | matched as above | sign kept |

**Comparators:** CLR signed Stouffer, (z_ij + z_ji)/sqrt(2) used directly as the pair score; CLR 2007 Euclidean, sqrt(max(0,z_ij)^2 + max(0,z_ji)^2), the rule of the original paper (its clipping is part of that definition).

**Original kernel-density CLR (comparator).** The archived `clr.m` (identical in `CLR.zip` and `CLR_1.1.zip`) has a method `'kde'`. It is not listed in the help text (which lists rayleigh and normal) and was not the paper's method, so it is reported as an archival comparator and not as part of the bridge to the paper. Reproduced as written: for each row of mutual information including the zero diagonal (n = G), a Gaussian kernel density on 1,000 equally spaced points from the row minimum to maximum, normalised to sum to 1; F_i(I_ij) = summed mass up to the first grid point at or above I_ij; pair score log F_i(I_ij) + log F_j(I_ij); infinite or positive values set to 0, and the number of pairs set to 0 from minus infinity reported (they take the top score). Bandwidth: the `ksdensity` default, h = (median absolute deviation / 0.6745) (4/(3n))^(1/5), confirmed for current MATLAB and not verified for the 2007 release; a zero deviation falls back to the row range, recorded. Near the top the score is an additive tail score with grid ties.

**Continuity (descriptive):** the previous clipped-first-score versions of the two co-primaries and of CLR Stouffer. They must reproduce the stored bridging-check scores (gate, tolerance 1e-6 relative) before anything else is read.

## Measures
As in the bridging check: TF-to-gene and co-membership average precision over base rate, Q = their product, regret against the best of the non-continuity arms and comparators; genes with no known edge excluded. Paired regulator-block bootstrap (1,000 replicates), plain and clustered (Jaccard 0.25 clusters, as in the overlap addendum), same resample for every arm. Datasets that share a truth (yeast with Kemmeren; M3D with EcoMAC; K562 with HepG2) use one resample per replicate, matched by regulator name, so the six-dataset mean rests on about three independent truth units. Also report per dataset: mean effective partners of every arm, and the share of partner sets that differ from the clipped version.

## Contrasts and rules, fixed now
For each contrast: log(Q ratio) per dataset with interval, and the unweighted mean over the six datasets with its bootstrap interval.
1. Signed minus clipped, for each co-primary. The signed version is used whatever the result (decision taken); the size is reported.
2. Adoption of a new kind of z concerns the unit-width primary only. The compared arm is the matched-width arm of each kind (raw empirical, smoothed empirical) against "unit width, signed". The adopted method would therefore be that kind of z with its width matched to the mean effective partners of the normal z (the normal z is computed first to set it). It replaces normal z only if the six-dataset mean log Q ratio is above 0.05 with a 97.5 percent lower bound above 0 (two kinds are tried), AND no dataset has an unadjusted one-sided p below 0.05 for being worse. If both kinds pass, the unsmoothed rank wins. Otherwise normal z stays, as the simpler and established choice. The other arms are descriptive. Report quantiles of effective partners per arm, since only the mean is matched, and the number of genes with fewer than 50 candidates.
3. Signed Stouffer CLR minus Euclidean CLR: reported; both remain comparators.
4. Each co-primary against each comparator: reported per dataset.

## Predictions
- P1: signed and clipped first scores differ by less than 0.05 in log Q on every dataset for both co-primaries.
- P2: empirical z at unit width is worse than normal z at unit width on M3D and EcoMAC (attention too flat).
- P3: empirical z at matched width is within 0.10 in log Q of normal z on at least four datasets, and does not meet rule 2.
- P5: smoothed and unsmoothed empirical z differ by less than 0.05 in log Q at matched width on every dataset.
- P4: signed Stouffer CLR is at least as good as Euclidean CLR on at least four datasets.

## Limits
These six datasets have been used many times; nothing here is held out. Spread and power figures in the two preregistration drafts must be recomputed for whichever version is frozen.

## Amendment 1 (implementation points the plan left open; committed before any score of this plan)
No arm, rule or prediction is changed.
1. **Matched resampling for datasets that share a truth.** The regulator (or group) names of the two datasets are pooled; each replicate draws as many names as the pooled list holds, with replacement, and each dataset's block takes the count of its name. This applies to the regulator axis of all three pairs and to the co-membership axis of M3D/EcoMAC and K562/HepG2 (regulon names). Yeast and Kemmeren score co-membership against different complex catalogues with no common group names, so that axis is drawn independently for the two. The two axes have independent streams, as in the overlap addendum. Clustered version: target (or member) sets are pooled by gene name over the pair and clustered by the same rule (average Jaccard 0.25).
2. **Which bootstrap the adoption rule uses:** rule 2 is evaluated under the plain and under the clustered bootstrap; a kind of z passes only if it passes under both.
3. **Regret** is against the best of every non-continuity arm and all three comparators, the archival kernel-density one included.
4. **Matched width:** bisection on the log width in [1e-4, 1e4] until the mean effective partners over genes with at least one candidate equals that of "unit width, signed" (same definition).
5. **Intervals** are the 2.5th to 97.5th bootstrap percentiles; the one-sided p for being worse is (1 + number of replicates with log ratio >= 0)/(B + 1).
6. **Kernel-density CLR comparator:** untruncated Gaussian kernel (whether MATLAB truncates it internally is not verified) applied to the package's mutual-information matrix with zeroed diagonal; the 2007 mutual-information estimator is not reproduced.
7. **Smoothed z evaluation:** compiled code, sorted values, terms beyond 8.3 bandwidths counted as 0 or 1, normal distribution function interpolated on a 1/512 grid; for the adaptive version, entries whose tail sum is below 1e-4 are recomputed exactly in log space. A zero spread falls back as R's `bw.nrd0` does. Accuracy gate per dataset: all entries with z above 2 in 200 random genes against direct evaluation (within 0.01).
8. **Partner sets "differing from the clipped version":** share of genes whose set of candidates (up to 50, positive first score) differs from that of the clipped-first-score normal z.
