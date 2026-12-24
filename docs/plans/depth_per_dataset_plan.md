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
- Open (principal investigator): normalisation. The series matrices hold MAS5 linear values (one series checked), while battery item 3.1 asks for a published log-scale matrix. Recommended: RMA log2 over all 915 CEL files in one run (not yet downloaded); item 3.1 to be amended.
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
