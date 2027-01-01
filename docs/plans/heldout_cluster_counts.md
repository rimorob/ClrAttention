# Regulator clusters in the *M. tuberculosis* and *P. aeruginosa* truths

Counts of truth labels only. No expression value was read, and no score of any kind was computed. Code: `analysis/heldout_counts/hc_counts.R`; tables: `results/heldout_counts/`; sources and hashes: `docs/plans/heldout_sources.tsv`. The cluster rule is the one of `analysis/battery_overlap/bo_overlap.R` (Jaccard index of target sets, average linkage, merge at 0.25 or above; cuts at 0.10 and 0.50 as sensitivity).

## Table

| Truth | Regulators | Known genes | Positive pairs | Base rate | Regulator clusters (0.25) | at cut 0.10 / 0.50 | Eigenvalue count | Share of regulators with a partner at 0.25 | Co-membership groups (5 to 500 genes) |
|---|---|---|---|---|---|---|---|---|---|
| *M. tuberculosis*, binding | 137 | 2,477 | 6,319 | 1.9% | 119 | 98 / 133 | 119 | 0.24 | 92 |
| *M. tuberculosis*, overexpression | 179 | 2,725 | 8,754 | 1.9% | 156 | 116 / 171 | 152 | 0.24 | 124 |
| ***M. tuberculosis*, both truths, targets united (decides inclusion)** | **194** | 3,405 | 14,479 | 2.3% | **178** | 132 / 189 | 169 | 0.15 | 152 |
| ***P. aeruginosa*, main rule (union of the two series)** | **170** | 4,439 | 39,347 | 5.3% | **95** | 35 / 167 | 41 | 0.61 | 143 |
| *P. aeruginosa*, sensitivity A (factor needs a target in each series) | 116 | 4,303 | 31,106 | 6.3% | 63 | 19 / 115 | 31 | 0.62 | 96 |
| *P. aeruginosa*, sensitivity B (target gene needed in both series) | 90 | 1,318 | 4,149 | 3.6% | 65 | 32 / 88 | 57 | 0.48 | 69 |

Positive pairs are unordered pairs of a known regulator and a known gene (a gene with at least one known edge), each counted once. Base rate is the share of such pairs in the universe.

## Verdicts on the label-only inclusion conditions (plan section 4, item 6)

| Condition | *M. tuberculosis* (both truths) | *P. aeruginosa* (main rule) |
|---|---|---|
| (i) at least 100 profiles | passes: 647 (from the plan, not recounted here) | passes: 1,051 (from the plan, not recounted here) |
| (ii) at least 50 regulator clusters | **passes: 178** | **passes: 95** (63 and 65 under the two sensitivity rules) |
| (iii) at least 20 co-membership groups | passes: 152 (92 binding, 124 overexpression) | passes: 143 |
| (iv) base rate at most 0.10 | passes: 2.3% | passes: 5.3% |
| (v) no expression sample from the truth's experiments | as in the plan, not rechecked | as in the plan, not rechecked |
| (vi) truth not inferred from co-variation | as in the plan: binding and overexpression experiments | as in the plan: binding |

Both organisms are included on labels and counts alone.

## What did and did not reproduce

- ***M. tuberculosis*: everything reproduced exactly.** 137 and 179 regulators (194 in either), 6,319 and 8,754 positive pairs, 2,477 and 2,725 known genes, 329,896 and 471,665 universe pairs (the base rates above). 122 regulators are in both truths, and 591 edges are shared (the plan says 602; the difference is not explained, and the plan's number may have been counted on another pair definition).
- ***P. aeruginosa*: regulators reproduce (170), pairs do not quite.** 39,347 positive pairs against 39,818 (471 fewer, 1.2%), 4,439 known genes against 4,483 (44 fewer). The annotation is the current RefSeq file of PAO1. 41 of the compendium's 5,549 genes no longer exist in it (retired identifiers), which fits the shortfall: 44 genes at about 10 regulators each is about 440 pairs. The annotation used in the earlier count could not be recovered; the Pseudomonas database refuses automated download and was not used. The rule was not adjusted to hit 39,818. The base rate changes only in the third decimal (5.3% either way).
- ***P. aeruginosa* "140 if a factor must have a target in both series" does not reproduce: 116.** Only 121 factors have peak files in both series, so 140 cannot be the number of factors present in both. Under looser readings (any annotated gene; self-edges kept) the count is 117. The earlier figure was probably defined differently. Sensitivity A is the reading of the earlier sentence, sensitivity B the reading of the plan's "target required in both series"; both pass.
- A first run left out the 19 pseudogenes and undercounted the known genes by 60; this was an annotation error, fixed (the rule is unchanged).

## Points for the plan

- **P. aeruginosa overlaps heavily.** 61% of its regulators have a partner with Jaccard at least 0.25, and one cluster holds 50 regulators. Its 170 regulators behave as 95 clusters at the chosen cut and as 35 at the loose cut (0.10), which would be below the floor. The inclusion rule is fixed at 0.25, so it passes, and it is near the floor under the looser reading. The plan's power figures assumed modest overlap for this organism; the predicted ratio of standard errors, sqrt(170 / 95), is 1.34 (1.06 was assumed). The cluster bootstrap at freeze will measure it. Power (section 10) should be rerun with 95 clusters.
- ***M. tuberculosis* overlaps little** (clusters are 87 to 92% of regulators; the spent truths kept 79 to 97%).
- Target sets follow `bo_structure.R`: a pair of two regulators belongs to the lower-indexed one. Using every target of each regulator instead gives 119, 154, 177, 95, 63 and 65 clusters (`clusters_J0.25_full_target_sets` in `counts_summary.csv`).
- Peak position is the summit given by the narrowPeak file (start plus column 10, 1-based), the gene start is the RefSeq start of the gene, and a gene is a target if the summit lies at -150 to +70 of it. All 117,553 deposited peaks were used (32,954 and 84,599; 158 and 135 factors; 172 in either).
- Genes are taken in the order of the compendium's gene list; the order in the final matrix after zero-variance removal may differ, and only the ownership of regulator-regulator pairs depends on it.
