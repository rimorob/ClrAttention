# Does the walk need a limit of 50 partners? (results)

Exploratory; six datasets and truths used before. B. subtilis and Arabidopsis truths were not touched. Plan and decision rule, committed before any score: `all_partners_plan.md`. Code `analysis/all_partners/`; tables `results/all_partners/`. The stored signed-z scores were reproduced by both top-50 arms on all six datasets.

## Softmax probability outside the top 50 when every gene is a partner (label-free)
| Dataset | Genes | Unit width, median gene | Local width, median gene |
|---|---|---|---|
| E. coli EcoMAC | 4,189 | 38% | 6% |
| E. coli M3D | 4,297 | 45% | 5% |
| Yeast Kemmeren | 6,169 | 55% | 4% |
| Yeast DREAM5 | 5,950 | 72% | 3% |
| Human HepG2 | 9,622 | 75% | 3% |
| Human K562 | 5,671 | 76% | 3% |

At a fixed width the whole tail weighs about as much as one partner whose score grows with the logarithm of the gene count (9.1 for E. coli, 9.9 for HepG2).

## Scores
Log Q(every gene) / Q(top 50), with 95% intervals (the wider of the plain and clustered bootstrap).

| Dataset | Unit family: every gene at a matched width | Every gene at width 1 (descriptive) | Local family: every gene, 10 effective partners |
|---|---|---|---|
| E. coli M3D | -0.03 (-0.15, +0.11) | +0.03 (-0.17, +0.20) | +0.05 (-0.20, +0.34) |
| E. coli EcoMAC | -0.09 (-0.19, +0.02) | 0.00 (-0.18, +0.20) | -0.10 (-0.43, +0.28) |
| Yeast DREAM5 | -0.27 (-0.60, -0.10) | -0.40 (-0.78, -0.21) | -0.10 (-0.33, 0.00) |
| Yeast Kemmeren | -0.20 (-0.36, -0.09) | -0.22 (-0.45, -0.08) | -0.54 (-1.02, 0.00) |
| Human K562 | -0.05 (-0.14, +0.05) | -0.06 (-0.21, +0.05) | +0.02 (-0.03, +0.06) |
| Human HepG2 | -0.05 (-0.16, +0.05) | -0.04 (-0.15, +0.03) | +0.03 (-0.13, +0.13) |
| **Mean of six** | **-0.116 (-0.196, -0.059)** | -0.115 (-0.224, -0.052) | **-0.109 (-0.251, +0.025)** |
| Pre-set verdict | keep the limit | | remove: not resolved, not shown no worse |

- By factor (mean of six): co-membership carries the loss (unit family -0.081, local family -0.107); transcription-factor-to-gene changes little (-0.034 and -0.002, intervals include zero).
- Local family: the mean is mostly Kemmeren; without it the other five average about -0.02 (seen after scoring; see below).
- Expectations: "width 1 over every gene is worse than top 50" held; "matched width is within 0.05" failed; "local family within 0.05" failed.
- Exact zeros in the 9-step walk under top 50 (the read-out's cutoff artefact): 0.07% to 0.7% of gene pairs, and at most 0.02% of transcription-factor-to-gene positives.
- The matched width equalises the mean number of effective partners, not its distribution: the median falls (yeast 39 to 10, M3D 23 to 5) while weakly connected genes spread further.

## Where the loss comes from (after scoring; independent Opus review, 26 Dec)
No code error: the reviewer rebuilt the Kemmeren local every-gene arm independently and matched the cache to 8e-15.

**The cytoplasmic ribosome accounts for most of it.** It is 40% of the known co-member pairs in Kemmeren and 29% in yeast DREAM5. Co-membership average precision over base rate, with and without those pairs (`analysis/all_partners/ap_ribosome_check.R`, rerun by the lead):

| Arm | Kemmeren, all | without ribosome | Yeast DREAM5, all | without ribosome |
|---|---|---|---|---|
| Top 50, local width | 20.11 | 13.14 | 20.32 | 9.55 |
| Every gene, local width | 12.21 | 14.98 | 18.99 | 10.10 |
| Top 50, unit width | 16.01 | 13.81 | 22.29 | 10.45 |
| Every gene, matched width | 13.22 | 12.46 | 18.20 | 10.94 |

This is a sensitivity check chosen after seeing scores. It does not change the pre-set verdicts.

- Reviewer's account of the mechanism (not rerun by the lead): over 9 steps a ribosomal gene's walk leaves 53% of its probability outside the ribosome with every gene as a partner, against 26% with top 50; it spreads into the many growth-linked genes.
- The unit-width comparison is not a test of a hard limit against a smooth tail, because matching the mean effective partners narrows the typical gene and broadens the weak ones. It shows only that one width over all genes does worse than top 50.
- The two pre-set verdicts differ because of interval width; the point estimates (-0.116 and -0.109) are the same size.
- Wording for the local family: "Not resolved. Every gene as a partner scored 10% lower (95% interval 22% lower to 3% higher). Under the pre-set rule this defaults to removing the limit as the simpler method; that is a preference, not evidence that removal is harmless."
- Weights of softmax times one minus the local false discovery rate, suggested at design review: not recommended for testing (the related weights alone lost to the local softmax on E. coli, `hc_eig_scoring_plan.md`; it would cut the tail by another route).
- For the evaluation as a whole: one complex carries a large share of the yeast co-membership measure.

## Does the 50% stay probability cause it? (diagnostic after scoring, yeast only, local width; `analysis/all_partners/ap_stay.R`)
Stay probability 0, 0.25, 0.5, 0.75 crossed with 3, 4.5 and 9 expected moves ((1 - stay) x steps). Not for choosing a setting; no independent review.
- At 4.5 and 9 moves the stay probability hardly matters: co-membership at fixed moves varies by at most about 4% in either dataset and with either partner set. At 3 moves with top 50, low stay probabilities score much lower.
- Kemmeren with every gene as a partner stays at 11.5 to 12.5 in all 11 settings (top 50 at 4.5 or 9 moves: 19.9 to 21.9). Neither laziness nor walk length explains the loss.
- **Leakage out of the ribosome does not explain it by itself, contrary to the mechanism above.** Kemmeren top 50 at 9 moves leaves 42% outside and scores 21.9; every gene at 3 moves leaves 42 to 45% outside and scores 11.5 to 11.7. In yeast DREAM5 leakage is about 9% for both partner sets. The cause is open; the narrower width and the logarithmic read-out are candidates.

## Width or logarithm? (diagnostic after scoring, yeast only; `analysis/all_partners/ap_ribo_cause.R`; no independent review)
Partner set crossed with per-gene width (the one giving 10 effective partners over the top 50, or over every gene) and read-out. Kemmeren co-membership:

| Read-out | Top 50, its own width | Top 50, narrower width | Every gene, narrower width | Every gene, top-50 width |
|---|---|---|---|---|
| Current (symmetrised log, then row z) | 20.1 | 17.4 | 12.2 | 7.6 |
| Symmetrised log only | 15.5 | 9.0 | 8.9 | 6.3 |
| Row z of probabilities (no log) | 10.8 | 6.4 | 6.1 | 3.5 |
| Symmetrised probabilities (no log) | 12.8 | 7.4 | 7.3 | 5.5 |

- The logarithm is not the cause: the loss is as large without it (12.8 to 7.3).
- Kemmeren ribosomal genes have very flat scores. With every gene as a partner at the top-50 width, the median ribosomal gene has 4,372 effective partners (typical gene 23). Holding it to 10 narrows the width so far that only 2.1 effective partners remain within its top 50 (typical gene 6.9).
- In three of the four read-outs the narrower width alone reproduces the whole loss; in the current one it gives about 30% of it (log scale) and the tail the rest.
- Yeast DREAM5 ribosomal genes are not flat (9.7 and 10.4 for the same two figures), and the loss there is small.
- Reading: a fixed 10 effective partners suits these genes badly. Kemmeren is one dataset; this is an account of it, not a tested rule.

## Decision by the principal investigator (26 Dec 2026)
No partner limit and no clipping in the frontier methods. CLR 2007 and the original attention CLR keep their original behaviour. Package 0.2.1: `softmax_cap = NULL`; legacy results frozen in `tests/testthat/test-methods.R`.
