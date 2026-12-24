# Can each dataset choose its own walk depth? (plan; before any new score)

Exploratory. Six datasets that have all been used before (yeast, Kemmeren, M3D, EcoMAC, K562, HepG2). B. subtilis and the held-out battery are not touched. Decision by the principal investigator, 23 Dec 2026: test it.

## What is already known
`tcaclr_depth_grid_results.md` (19-20 Nov; local width of 10, clipped first score): accuracy flat from 4 to 32 steps on five truths; best-by-truth cells gained 4-10% over 9 steps as an optimistic upper bound; no label-free rule passed. `depth_log_results.md`: the best depth differs by truth type within an organism (operons 4, TF regulons 96). Neither covers the current operators (unit width; signed Stouffer).

## Operators
The two co-primaries, signed, package 0.2.0: (1) unit width, row z of log P^t; (2) local width with the symmetrised-log read-out. Scoring code and truths as `analysis/signed_z/sz_run.R`. Depths t = 1, 2, 3, 4, 6, 9, 12, 18, 24, 32, 48, 64, 96, 128.

## Stage A: how much is there to gain?
Per dataset and operator: Q, transcription-factor-to-gene and co-membership average precision over base rate, against t. Paired regulator-block bootstrap (1,000 replicates, shared between datasets that share a truth) of log Q(t) / Q(9).
The best depth over 14 is optimistic, so the gain is estimated by cross-fitting on a random split of the genes into two halves: only evaluation pairs with both genes in the same half are kept, so the halves share no pair and no gene. Choose t on one half, score log Q(t)/Q(9) on the other, both ways, with a fresh split in every bootstrap replicate. This is the gain a per-dataset choice could reach if it had labels.

## Stage B: can a label-free rule find it? (run whatever stage A shows)
Rules, each fixed beforehand:
- held-out likelihood: split experiments in half (by laboratory or block where known), depth that best predicts the other half's top 1% CLR pairs (the rule behind t = 9);
- null-adjusted split-half reproducibility (C2_adj of `analysis/tcaclr_depth/grid_lib.R`);
- spectral edge rule without a tolerance constant: t_d = 9 x G / |ln edge_d|, edge_d the permuted-data eigenvalue edge of dataset d and G the geometric mean of |ln edge| over the six, so only the variation between datasets is tested;
- descriptive only, not eligible for adoption: the largest peak of the "specific heat" of spectral entropy on the symmetrised operator (Laplacian renormalisation group; reference to be checked before it is cited).
Each gives one t per dataset and operator, rounded to the grid, scored against fixed 9.
Sinks: at unit width the one-way operator traps walkers over long walks. A depth is eligible only up to the depth at which the median gene's exp(entropy of its row of P^t) is largest; deeper values are reported. The share of row mass on the top 3 stationary genes is tabulated by depth for both operators.

## Arabidopsis: one pre-declared held-out check
AtGenExpress (915 ATH1 arrays) with the DAP-seq truth (345 factors, 132 effective clusters, `arabidopsis_truth_rule.md`) is reserved for the held-out battery and has not been scored. It can check one rule's depth, not validate the rules.
- One rule and one operator, declared before any Arabidopsis depth is computed (the rule with the best mean on the six), compared with t = 9 as a secondary contrast of the battery, with its minimum detectable difference stated at freeze. The battery's primary arm stays at the frozen depth.
- Order: freeze the expression pipeline (normalisation, gene universe, probe collapse); commit the depth together with the decision to include the contrast; then the truth is opened as part of the battery.
- Before that, only the depth and the sink diagnostic are reported (no reproducibility curves), and neither feeds the battery's other decisions.
- Normalisation (decided by the principal investigator, 23 Dec): RMA log2 over all 915 CEL files in one run; 20,349 genes; no array removed.
- The rules get a smoke run first; memory is expected to be several times the HepG2 run's.

## Adoption rule
A rule replaces t = 9 for an operator only if (1) its mean log Q ratio over the six datasets has a lower bound above 0, with Holm correction over the 6 rule-operator pairs (3 rules, 2 operators), and the mean exceeds a margin taken from the paired block-bootstrap noise on yeast and Kemmeren, and (2) no dataset is significantly worse (one-sided p < 0.05; a weak guard, since intervals are wide). Per-dataset gains are reported with their intervals. An earlier form, "better on at least one dataset", was dropped before any score: with six datasets it would often pass by chance.

## Stated expectation
The cross-fitted gain is below 0.05 in at least two of the three organisms, and no label-free rule passes.

## Wording of any conclusion about kingdoms
There are three organisms (a bacterium, a fungus, human cell lines), each with its own truth source and kind of compendium. Report the spread of chosen depth, in doublings, between organisms next to the spread between the two compendia of one organism; a difference cannot be attributed to network architecture. The best depth also differs by truth type within one organism (4 to 96 in E. coli).

## Limits
Stages A and B use spent truths from bacteria, yeast and human cell lines; the only plant is the unscored Arabidopsis set; no archaea; a depth that differs between datasets may track the number and kind of experiments rather than the organism's network architecture.

Revised after an independent Opus review (23 Dec), before any score.

## Amendments (implementation details the plan left open; each committed before the score it affects)
1. **Splits and blocks** (stage B, rules 1 and 2). Eight splits, both directions. M3D: the stored laboratory splits 1 to 8 (`results/lab_splits/split_assignments.csv`). EcoMAC: laboratory = the author field of `data/ecomac/samples.tsv` (arrays with no author are grouped by series). Yeast: the experiment number of the DREAM5 network 4 chip table. Kemmeren, K562, HepG2: no laboratory or block annotation is used; random halves of the profiles. Halves balanced by number of experiments; seed 20261223 + split.
2. **"Held-out likelihood" rule.** The plan's name and its parenthesis point to two different statistics in the project. The parenthesis decides: the rule behind t = 9 (`analysis/lab_splits.R`), the average precision with which one half's walk mass (P^t + transpose)/2 ranks the other half's top 1% of signed CLR pairs. The mean log-likelihood of `grid_lib.R` (criterion C3, mixture floor 0.01) is computed on the same splits and reported as descriptive, not eligible for adoption.
3. **One depth per dataset (rules 1 and 2).** Per split, the geometric mean of the two directions' best eligible grid depths; the dataset depth is the median over splits, rounded to the nearest grid depth on the log scale (ties to the smaller). The same for the likelihood.
4. **Null-adjusted reproducibility.** `C2_adj` as in `grid_lib.R`, applied to each operator's current read-out (signed; the degree-only surrogate is read out the same way).
5. **Spectral edge.** Five per-gene permutations (seeds of the registered edge rule). The permuted operator is built as the real one (signed score; unit width 1, or 10 effective partners over the top 50), then symmetrised by degree (`ad_Psym`); edge = mean over permutations of the second eigenvalue. G is taken over the six datasets separately for each operator. An edge of 1 - 1e-6 or more gives depth 128, flagged.
6. **Specific heat** (descriptive). C(tau) = -dS / d log tau, S the entropy of exp(-tau L) / trace divided by log G, L = I - P_sym of the full-data operator (full spectrum). Largest value on a log grid of tau from 0.1 to 10,000, rounded to the depth grid. Reference checked (preprint text read): Villegas, Gabrielli, Santucci, Caldarelli, Gili, Phys. Rev. Research 4, 033196 (2022), doi:10.1103/PhysRevResearch.4.033196; they use the graph Laplacian D - A, so the use of I - P_sym is our adaptation.
7. **Eligibility cap.** At unit width, the cap is the grid depth with the largest median perplexity of the full-data operator. It applies to every choice of depth (stage A cross-fit and best depth, stage B rules); the uncapped best is also reported. No cap at local width.
8. **Bootstrap.** The resamples of `analysis/signed_z/sz_boot.R` (same seeds). The plain block bootstrap decides; the clustered one is reported beside it.
9. **Cross-fit.** In each replicate every gene is put in one of two halves at random, by gene name, the same for the two datasets that share a truth. The depth with the largest Q on one half (with that replicate's block weights) is scored on the other; the two directions are averaged. Point estimate: mean over 200 random gene splits with unit weights. Interval: 2.5 and 97.5 percentiles of the 1,000 replicates.
10. **Adoption arithmetic.** Per replicate, the mean over the six datasets of log Q(rule depth) / Q(9). p = (1 + replicates with mean <= 0) / 1001, Holm over the 6 pairs, pass below 0.025 (a 95% lower bound above 0). Margin, one per operator and fixed before stage B is scored: on yeast and on Kemmeren, the median over the 13 depths other than 9 of the bootstrap standard deviation of log Q(t) / Q(9); the margin is the mean of the two. A dataset is significantly worse if (1 + replicates with log ratio >= 0) / 1001 < 0.05.
11. **Stated expectation.** An organism's gain is the mean of the cross-fitted gains of its two datasets, per operator.
12. **Arabidopsis declaration** (24 Dec, after stages A and B, before any Arabidopsis depth). By the rule in "one pre-declared held-out check", the rule with the best mean on the six is the spectral edge at unit width. It is applied to Arabidopsis's own permuted-data edge with G fixed from the six, and the depth is computed without labels before the truth is opened. If it rounds to 9, the contrast is void and is reported as "rule returns 9"; otherwise it is run with its minimum detectable difference stated. No other rule or depth is substituted on the basis of the six datasets' scores.
