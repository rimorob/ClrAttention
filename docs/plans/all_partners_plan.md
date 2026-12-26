# Does the walk need a limit of 50 partners? (plan; before any new score)

Exploratory; six datasets and truths that have all been used before. B. subtilis and Arabidopsis truths are not touched. Question from the principal investigator, 26 Dec 2026: why limit the softmax to 50 partners instead of letting every gene be a partner and letting the attention width decide?

## Arms
Signed Stouffer first score, lazy walk, 9 steps, same read-outs and scoring code as `analysis/signed_z/sz_run.R`.

| Arm | Partners | Width | Read-out | Role |
|---|---|---|---|---|
| A | top 50 (current) | 1 | row z of log P^9 | reference, unit family |
| B-matched | every other gene | one width per dataset giving the same mean effective partners as A | row z of log P^9 | decides the unit family |
| B | every other gene | 1 | row z of log P^9 | descriptive |
| C | top 50 (current) | 10 effective partners per gene | symmetrised-log | reference, local family |
| D | every other gene | 10 effective partners per gene | symmetrised-log | decides the local family |

B-matched against A asks whether a hard edge or a smooth tail is better at the same breadth of attention. B against A mostly asks whether broader attention is better.

Measure: delta = mean over the six datasets of log Q(every gene) / Q(top 50), Q = transcription-factor-to-gene times co-membership average precision over base rate (both factors also reported). Paired regulator-block bootstrap with the resamples of `analysis/signed_z/sz_boot.R`; 95% interval; where the clustered interval is wider than the plain one, the wider governs. A and C must reproduce the stored signed-z scores (relative difference at most 1e-6) or nothing is read.

## Label-free measurements
- Share of each gene's softmax probability outside its top 50 (`analysis/all_partners/ap_mass.R`; seen for M3D, EcoMAC, yeast, Kemmeren and K562 before this plan was fixed: median 38 to 76% at unit width, 3 to 6% at local width).
- The score that weighs as much as everything outside the top 50, against its prediction ln(G - 50) + variance/2.
- Share of exact zeros in the 9-step walk for each arm (the read-out puts an unreachable pair at the row average, above reachable but weak pairs, which is a cutoff artefact).

## Stated expectation
B is worse than A (delta below -0.05). B-matched is within 0.05 of A. D is within 0.05 of C.

## Decision rule (fixed before any score; after independent Opus review)
Separately for the unit family (B-matched against A) and the local family (D against C):
- **Remove the limit, shown no worse:** lower bound above -0.05.
- **Keep the limit:** upper bound below 0 and delta below -0.05.
- **Not resolved:** remove the limit (simpler method, the principal investigator's standing preference), and say "not shown no worse".

Any single dataset whose interval lies wholly below -0.10 is reported; it does not change the verdict. The reviewer's estimate: with no true difference, "not resolved" is the likely outcome for the unit family (68%), so removal there would rest on preference more than evidence. The verdict is a recommendation: changing a registered or co-primary arm is the principal investigator's decision.
