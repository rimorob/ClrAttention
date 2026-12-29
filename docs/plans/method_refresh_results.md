# Final method numbers: results (28 Dec 2026)

Plan and rule: `method_refresh_plan.md` (committed before any score). Exploratory; six datasets used before. Independently reviewed 28 Dec (all contrasts, intervals and power reproduced from the stored bootstraps and subsets). Power done against both comparisons; the signed Stouffer CLR run finished after the review and was not reviewed. Tables: `results/method_refresh/`. All reproduction gates pass (relative difference below 1e-14). A first run failed the gate for the two legacy comparators (clip not applied in my script); corrected and rerun in full before any contrast was read.

## Data-derived (tail) width: verdict by the pre-set rule: keep width 1 (worse under the pre-set interval rule)
Mean log Q ratio against width 1: -0.225 [-0.461, -0.076], about 20% lower. Lower on five of six datasets (interval below 0 on M3D, EcoMAC, Kemmeren); yeast DREAM5 +0.071 [-0.184, +0.381]. Transcription-factor targets -0.172 [-0.348, -0.032]; co-membership -0.052 [-0.208, +0.011]. No further width variant will be tried. The decision to keep width 1 is robust; the label "worse" is less so (a reflected clustered interval is [-0.373, +0.011], reviewer).

## Effects against the comparisons (mean log Q ratio of six, 95% interval)
| Method | Against CLR 2007 (Euclidean, clipped) | Against signed Stouffer CLR |
|---|---|---|
| Unit width, every gene | +0.181 [+0.055, +0.263] | +0.153 [+0.024, +0.232] |
| Local width, every gene | +0.217 [+0.125, +0.303] | +0.189 [+0.094, +0.272] |

Local width is above CLR 2007 on all six datasets (interval above 0 on EcoMAC, Kemmeren, K562); unit width on five (interval above 0 on M3D, EcoMAC, Kemmeren), not on yeast DREAM5 (-0.062). Local against unit: +0.036 [-0.036, +0.147], not resolved. Signed Stouffer CLR is 0.028 [0.019, 0.041] above CLR 2007.

With every gene a partner, width 1 gives the median gene 185 (EcoMAC) to 2,021 (HepG2) effective partners.

All intervals treat the six datasets as fixed; they come from three organisms and were all used in development. They do not support a claim about new organisms.

## Cost of dropping the clip and the partner limit (not a planned contrast; added after review)
Clipping and the partner limit were dropped on principle, not on score. Mean log Q ratio of six; wider of plain and clustered 95% intervals.

| Contrast | Yeast DREAM5 | Kemmeren | M3D | EcoMAC | K562 | HepG2 | Mean |
|---|---|---|---|---|---|---|---|
| Unit width, new against its legacy version (clipped, top 50) | -0.406 | -0.221 | +0.035 | +0.019 | -0.026 | -0.040 | -0.107 [-0.213, -0.047] |
| Local width, new against its legacy version | -0.188 | -0.397 | +0.132 | -0.027 | +0.043 | +0.050 | -0.064 [-0.208, +0.072] |
| Legacy unit width against CLR 2007 | +0.344 | +0.584 | +0.158 | +0.305 | +0.235 | +0.101 | +0.288 [+0.197, +0.405] |

So unit width, a main method, scores about 10% below its own legacy version, almost all of it on yeast. In the profile subsets unit width is below CLR 2007 on yeast DREAM5 at every size (-0.09 to -0.20) and on HepG2 (0.00 to -0.06); local width is above it at every size except HepG2 at 104 and 150 profiles (about -0.01).

## Power for B. subtilis against CLR 2007 (104 profiles, 100 regulators; profile and regulator noise; revised rule, Holm over two primaries)
Pass probability if B. subtilis behaved like each dataset (previous methods and previous comparison in brackets):

| Method | Yeast DREAM5 | Kemmeren | M3D | EcoMAC | Mean of these four | K562 | HepG2 |
|---|---|---|---|---|---|---|---|
| Unit width | 0.00 (0.28) | 0.13 (0.36) | 0.23 (0.47) | 0.28 (0.37) | 0.16 (0.37) | 0.07 (0.06) | 0.01 (0.03) |
| Local width | 0.14 (0.23) | 0.55 (0.30) | 0.18 (0.37) | 0.19 (0.15) | 0.27 (0.26) | 0.04 (0.04) | 0.02 (0.02) |

Mean of four: at least one passes 0.35 (0.40), both pass 0.08 (0.23); inconclusive about 0.7 for each method. Unit width fell because its effect shrank on yeast and, on E. coli, through smaller effects and larger variance; the change of comparison did not cause it. The four datasets are two organisms; resampling the 10 subsets alone moves power over 0.10 to 0.22 (unit) and 0.20 to 0.39 (local) (reviewer).

Against signed Stouffer CLR (secondary comparison), same setting, mean of the four: unit width 0.15, local width 0.23, at least one 0.31, both 0.06; K562 and HepG2 mean 0.04 and 0.02.

## Power for the wider held-out set
Organism group of three, growth/deletion-size effects, estimated spread between datasets: at least one method passes 0.72 against CLR 2007 and 0.65 against signed Stouffer CLR; both pass 0.50 and 0.41.
Tables: `results/method_refresh/power/clr_euclidean/results/battery_power/`. They are optimistic: the estimated spread between datasets fell to 0.025 (it was 0.060 and 0.087), with a wide interval. At the old spread, organism group, power is 0.51 (unit) and 0.47 (local) (reviewer).

## Reviewer's recommendations (proposals; the principal investigator decides)
1. Keep both methods as primaries with Holm. Local against unit is unresolved, and which looks stronger depends on the proxy: E. coli favours unit (0.26 against 0.19), yeast favours local (0.34 against 0.07). Restoring the clip or partner limit because the legacy version scored better would be post-hoc selection.
2. Do not spend B. subtilis as a stand-alone pass/fail test. Make it the fourth dataset of the organism group, fixed before anything is opened, and report its own result as an estimate. This reverses the draft's rule that it is never pooled. Reviewer's simulation of "at least one method passes", with against without B. subtilis: 0.88 against 0.73 (spread 0.025), 0.78 against 0.60 (old spread), 0.56 against 0.41 (twice the old), assuming Arabidopsis qualifies and growth/deletion-size effects.
