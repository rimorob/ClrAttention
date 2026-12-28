# Final method numbers: effects, power, and one test of a data-derived attention width (plan; before any new score)

28 Dec 2026. Exploratory; six datasets and truths that have all been used before. B. subtilis, Arabidopsis and battery truths are not touched. Approved by the principal investigator, 28 Dec 2026: main comparison is the 2007 CLR (Euclidean, clipped); the data-derived width is one extra method with a 10% margin; no further variants whatever the result.

## Methods
All attention methods: signed Stouffer first score, every other gene a partner, no clipping, lazy walk (stay probability 0.5), 9 steps.

| Method | Attention width | Read-out | Role |
|---|---|---|---|
| Unit width | 1 for every gene | row z of log P^9, Stouffer | main method |
| Local width | 10 effective partners per gene | symmetrised-log | main method |
| Tail width | each gene's own: mean of its top k scores minus score k + 1; k = floor(sqrt(G - 1)), G = number of genes | as unit width | tested against unit width |
| CLR 2007 | none | Euclidean, clipped | main comparison |
| Stouffer CLR, signed | none | Stouffer | second comparison |
| Unit width, legacy (clipped, top 50); registered local attention (clipped, top 50) | 1; 10 effective partners | clipped | the two fixed comparators of the B. subtilis draft |

Q = transcription-factor-to-gene times co-membership average precision over base rate; both factors are reported.

## Test of the tail width (rule fixed now)
Delta = mean over the six datasets of log Q(tail) / Q(unit). Paired block bootstrap (1,000 replicates; plain and clustered; the wider 95% interval governs; `analysis/signed_z/sz_boot.R`).
- **Adopt** the tail width if the lower bound is above log(0.90) = -0.105 and the upper bound is not below 0.
- **Otherwise keep width 1** ("worse" if the upper bound is below 0, else "not resolved").

Expected (independent reviewer, 26 Dec): a loss on E. coli, a gain on yeast. Known in advance: the unit and local methods have been scored with every gene (`all_partners_results.md`); the tail width has never been scored. Its values and effective partners were seen on random halves of the profiles. The choice of k moves the typical width by 40 to 50% on yeast DREAM5, K562 and HepG2.

## Effects
Log Q ratio of each attention method to each of the two CLR comparisons, per dataset and mean of six, same bootstrap. Descriptive. Yeast co-membership with and without cytoplasmic ribosome pairs, descriptive (known to matter).

## Power
- Profile noise: the learning-curve subsets are redrawn with the same seeds (`analysis/learning_curves/lc_run.R`; all sizes except 50; random and whole-experiment), and the three attention methods and two CLR comparisons are recomputed on each. The two legacy comparators keep their stored scores on the same draws.
- The B. subtilis and battery power scripts (`analysis/bsub_power_recalc/`, `analysis/battery_power/`) are run unchanged on the new inputs, against CLR 2007 and, separately, against signed Stouffer CLR.
- If the tail width is adopted it replaces the unit width as main method in the power runs; otherwise it is left out of them.

## Gates (nothing is read if one fails)
1. Unit and local with every gene reproduce `results/all_partners/scores_*.csv`; both CLR comparisons reproduce `results/signed_z/scores_*.csv`; both legacy comparators reproduce `results/bridging_check/scores.csv` (relative difference at most 1e-6).
2. On every subset, clipped Stouffer CLR reproduces the stored learning-curve score of the same draw (at most 1e-6), so the draw is the same.
