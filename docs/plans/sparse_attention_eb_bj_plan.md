# Sparse attention, empirical Bayes and Berk-Jones arms: plan (exploratory, descriptive)

Written before any number of this study exists. EXPLORATORY and DESCRIPTIVE: every truth used here is spent, nothing is tested, no interval is reported, and nothing here changes the registered tcaCLR. Question (PI, 8-20 Dec): can the attention rule choose its own support, so that the method needs fewer fixed constants, while staying within a small tolerance of the best method on each dataset? Code `analysis/sparse_attention_arms/`; outputs `results/sparse_attention_arms/`.

Common to all arms: the registered mutual information / context-likelihood fit (B-spline order 3, bin rule as registered), Stouffer-symmetrised clipped score s; lazy walk P = 0.5 I + 0.5 A, t = 9; second context-likelihood score on log P^9 over reachable pairs, Stouffer-symmetrised; same-operon pairs dropped neutrally on E. coli; a gene whose attention row has no support attends to itself. Only the construction of the attention row A changes. Reuse `analysis/global_temp_ladder/gt_lib.R`, `analysis/null_softmax_probe/nsp4_run.R` (the Gaussian upper-tail p of arm H-G and the Efron arm), and the scorers and truths of `analysis/pareto/pa_lib.R`.

## 1. Arms (row of attention for gene i; candidates = positive clipped scores)

Two versions of every arm: CAPPED (support limited to the gene's top 50 positive candidates, as the registered method) and UNCAPPED (support chosen by the rule alone over all positive candidates; this is the version that removes the cap constant).

| Arm | Row rule | Constants beyond depth 9 and laziness 0.5 |
|---|---|---|
| UT (reference) | softmax of s at temperature 1 (unit temperature) over the candidates; capped only (uncapped is not defined: the null bulk would dominate the normaliser) | cap 50 |
| SPARSEMAX | Euclidean projection of s onto the probability simplex (exact zeros), logits s, no temperature | none (uncapped), cap (capped) |
| ENTMAX15 | 1.5-entmax of s (weights proportional to [s - tau*]_+^2, normalised), no temperature | order 1.5 |
| EB-ASH | adaptive shrinkage (R package `ashr`) fitted per gene row on the unclipped Stouffer z over ALL G - 1 partners (standard error 1, normal mixture prior as package default); weights 1 - local false discovery rate of the candidates, normalised; sum of the raw weights below 1 abstains (self attention) | none beyond package defaults |
| EB-LFDR | as EB-ASH with the package `locfdr` (Efron central matching), if it installs; otherwise reported as not run | package defaults |
| BERKJONES | per row, Berk-Jones statistic over the Gaussian upper-tail p-values (as arm H-G of part 4, same correlation correction), restricted to the smallest 10 percent of p as for higher criticism; k* = argmax; support = top min(k*, 50) (capped) or top k* (uncapped); uniform weights | row fraction 0.1 |

Descriptive scale ladder (NOT carried, no fitted constant is chosen from it): SPARSEMAX and ENTMAX15 with logits s / tau, tau in {1, 2, 4}, capped.

Higher criticism (arm HCU of the earlier plan) and flat-50 are re-scored here unchanged as comparators, from stored scores where they exist.

## 2. Stage 1: truth-free gate (M3D and EcoMAC)

For each arm and version: distribution of support size and of effective partners (exp of entropy) per gene (median, 10th and 90th percentile), share of genes with support 1, share that abstain; the same on 10 held-out permutations (each gene's profile permuted across experiments, as in part 4). Separation reading: the ratio of observed to permuted median support; separated if it lies outside [0.8, 1.25]. Gate for scoring: median effective partners in [1.5, 40], share of genes with support 1 at most 0.5, share abstaining at most 0.25. Separation is reported, not gated. Reuse checks: UT reproduces the stored global-temperature ladder point log2 tau 0 (support and scores) to 1e-9.

## 3. Stage 2: scoring (arms and versions that pass the gate)

Datasets: M3D, EcoMAC (RegulonDB strong/confirmed), K562 and HepG2 (DoRothEA A-B), exactly the Pareto figure's datasets and scorers: TF-to-gene AUPR/base on the restricted universe, pooled regulon co-membership AUPR/base, complexes on the human sets as a reported column. Product score Q = TF-to-gene ratio x co-membership ratio. Regret of a method on a dataset = 1 - Q / Q_best, where Q_best is the best Q among the fixed reference set {CLR, registered local, UT, one global temperature with 10 mean partners, symmetrised-log, flat-50, tcaCLR2} and all arms of this study. Tolerance epsilon = 5 percent, written now. Report per arm: Q, both axes, regret on each dataset, maximum and mean regret, and the number of fixed constants (cap, order, row fraction, temperature) counted as in section 1.

## 4. Predictions (stated now)

1. SPARSEMAX at unit scale has a median support of 1 to 3 genes on both E. coli sets (the scores of a gene's best partners are spread by more than 1 unit), is sharper than local, and has regret above 10 percent on at least two datasets. ENTMAX15 is wider (support 3 to 10) with regret between SPARSEMAX and UT.
2. The scale ladder shows tau = 2 or 4 reaching within 5 percent of UT on at least two datasets (the family reaches the good region only with a temperature, which is a constant).
3. EB-ASH support separates observed from permuted rows (ratio outside [0.8, 1.25]), because the null is fixed at standard normal; its Q is within 10 percent of UT on all four datasets.
4. BERKJONES set sizes are within 30 percent of the higher-criticism H-G sizes and do not separate observed from permuted rows (ratio inside [0.8, 1.25]) on at least one E. coli dataset; its Q is within 5 percent of HCU.
5. No arm has a lower maximum regret than UT (5.6 percent against the older reference set; recomputed here with the fixed set above).

## 5. Reading (decided now, applied by reading, not tuned)

An arm is called parameter-light and competitive if its maximum regret over the four datasets is at most UT's plus 1 percentage point AND it has fewer fixed constants than UT. If no arm meets both, the conclusion is that the cap (or a temperature) cannot be removed within epsilon by these rules, and UT stays the reference. No arm is carried to any held-out data from this study; any carry needs its own written plan. Sensitivity (reported, not a second test): regret computed against the best of the global-temperature and local-width ladders instead of the fixed reference set.

## 6. Not done

No B. subtilis, no new truth. No tuning of any constant on a truth. No intervals. Spent truths: a regret computed here is optimistic for every arm.
