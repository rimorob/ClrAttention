# A width rule from each gene's own scores (reviewed 26 Dec 2026; recommendation: do not score; the principal investigator to decide)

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

## Outcome of the review (26 Dec 2026; no truth scored for any new rule)
An independent Opus review recommended dropping the rule. The lead checked the figures below against the logs and stored scores and agrees. Scripts: `analysis/all_partners/width_review/`; logs: `results/all_partners/critical/review_logs/`.

**Why the critical width fails.**
- It is hardly a per-gene rule. CLR has already standardised each row, so the spread barely varies. Effective partners under the rule correlate 0.96 to 0.99 with those from one fixed width of 0.28 (five datasets; HepG2 not run).
- Stored scores at widths 0.25 and 0.35 already show the likely result (top 50, clipped scores, so indirect). Log Q against width 1 is 0.03 to 0.10 lower on both E. coli and both human sets. Yeast complex co-membership falls from 22.4 to 18.5-19.3 (DREAM5) and from 16.0 to 12.4-12.9 (Kemmeren).

**Empirical background (the principal investigator's correction).** The centre of the background cancels; the width is set by how fast its upper tail falls. Estimated as the mean excess of the top 20 scores over the next one, median gene:

| Dataset | Shuffled data | Observed data |
|---|---|---|
| E. coli M3D | 1.01 | 0.85 |
| E. coli EcoMAC | 0.76 | 0.96 |
| Yeast DREAM5 | 0.88 | 0.57 |
| Yeast Kemmeren | 1.01 | 0.87 |
| Human K562 | 1.03 | 0.55 |
| Human HepG2 | 0.98 | 0.60 |

With the top 100 the shuffled values are 0.83 to 1.22, so the number of scores used matters somewhat. The shuffled background therefore lands near the width of 1 already in use. This is an after-the-fact observation, not a validation of width 1.

**Per gene.** The observed tail scale is repeatable between random halves of the experiments (0.70 to 0.84; K562 0.41 to 0.50), but correlates 0.77 to 0.87 with the gene's best score, so real partners probably inflate it. Predicting expression in the other half of the experiments, it (top 100) beat the best single width on M3D, Kemmeren and yeast DREAM5 and lost on K562. That criterion also rewards averaging and shared experimental effects, so no width is adopted from it.

**Fixed settings.** 10 effective partners against width 1, every gene a partner: +0.036 mean log Q (bootstrap standard deviation 0.047; the read-outs differ too). Neither is shown better.

**If a comparison is still wanted:** per-gene tail scale (mean excess over the top sqrt(n) scores) against width 1; every gene, 9 steps, same read-out; mean log Q over the six datasets, paired block bootstrap. Adopt if the lower bound is above -0.10 and the upper bound is not below 0; otherwise keep width 1. The -0.10 margin is the principal investigator's choice. Report co-membership with and without the yeast ribosome.

## Tail shape (28 Dec 2026; expression data only, no truth; not reviewed)
Question from the principal investigator: how is the number of top scores k set, and is the background really the sum of direct, two-step, three-step and longer paths? Code `analysis/all_partners/ap_tail_shape.R`, logs `results/all_partners/tail_shape/`.
- **Shape.** From rank 5 to 400 the score tail is close to exponential (median straightness R2 0.99 in every dataset), with no visible break between near and distant partners. The simplest path model (strength multiplies along a path, a fixed number of neighbours per gene) predicts a power law in strength; that fits less well in 74 to 91% of genes.
- **Dependence on k.** Median tail scale from k = 10 to 400: M3D 0.84 to 0.96, EcoMAC 0.95 to 0.98, Kemmeren 0.82 to 0.88, yeast DREAM5 0.54 to 0.78, K562 0.51 to 0.76, HepG2 0.57 to 0.80.
- **Paths.** For a gene, its strongest partner and that partner's strongest other partner, the end-to-end strength follows the product of the two steps (Spearman 0.88 to 0.92) and is typically 1.3 to 2.3 times larger. Suggestive only: strongly related genes share partners by arithmetic.
- **Consequence.** Shuffled data contain no paths, so they are not the relevant background; the near-1 shuffled tail is weak support for width 1.
- **Efron.** Part 4 of the null-softmax probe fitted a per-gene empirical null for significance (null share 0.90, about 1 effective partner). Its normal centre says nothing about the tail. Its curve-fitting step could give the tail slope without a k; not tried.
