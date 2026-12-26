# A width rule from each gene's own scores (DRAFT; under review; nothing scored)

Exploratory; six spent datasets. B. subtilis and Arabidopsis truths are not touched. Asked for by the principal investigator, 26 Dec 2026: replace the fixed width of 1 and the fixed 10 effective partners by one label-free rule, with every gene as a partner and no clipping. Frontier methods only.

## What was already tried
Widths from a count of "partners above background" (permutation null, two-gene background, tail models, higher criticism, elbow in the sorted scores) failed: shared experimental effects look like partners, and the null-calibrated versions give about 1 effective partner (`background_width_exploration.md`, `null_softmax_probe_part*_results.md`, `hc_eig_scoring_plan.md`, basin probe in `docs/STATUS.md`). Co-membership was nearly flat in a common effective-partner number from 2 to 128 (`width_ladder_results.md`; top 50 and clipped scores). This rule does not count partners.

## Candidate rule
For n independent normal scores of spread sigma, a softmax changes regime at width w = sigma / sqrt(2 ln n) (random energy model; reference to be checked before it is cited). Wider, the crowd of average genes holds the weight; narrower, the few best scores do. For gene i: w_i = sd(row i of S) / sqrt(2 ln(G - 1)). It corrects for the number of genes and has no tuned constant; choosing the critical point itself, and the plain standard deviation, are still choices.

## Label-free behaviour (`analysis/all_partners/ap_critical_width.R`; seen before review)
| Dataset | Width, median | Effective partners: 10%, median, 90% | Genes below 1.5 |
|---|---|---|---|
| E. coli M3D | 0.30 | 1.0, 1.9, 10.8 | 41% |
| E. coli EcoMAC | 0.30 | 1.0, 1.6, 7.7 | 48% |
| Yeast DREAM5 | 0.28 | 1.0, 4.0, 28.2 | 23% |
| Yeast Kemmeren | 0.27 | 1.0, 2.0, 11.1 | 40% |
| Human K562 | 0.28 | 1.2, 4.8, 24.3 | 15% |
| Human HepG2 | 0.27 | 1.1, 3.6, 13.9 | 20% |

Pure noise gives 22 to 25 effective partners. The median gene has under 0.5% of its probability outside its top 50, with no cutoff. A robust or lower-half spread gives narrower widths still.

## Concern
Many genes would follow a single partner. The scores are not independent or normal, so the critical point is an analogy.

## Proposed comparison (not fixed)
Critical width against width 1 and against 10 effective partners, each with every gene as a partner, 9 steps, each family's own read-out; Q, both factors, and co-membership without the yeast ribosome; paired block bootstrap as in `all_partners_plan.md`. The decision rule is to be set after review and before any score.
