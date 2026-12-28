# Final method numbers: results (28 Dec 2026)

Plan and rule: `method_refresh_plan.md` (committed before any score). Exploratory; six datasets used before. Independent review pending. Power: running. Tables: `results/method_refresh/`. All reproduction gates pass (relative difference below 1e-14). A first run failed the gate for the two legacy comparators (clip not applied in my script); corrected and rerun in full before any contrast was read.

## Data-derived (tail) width: verdict by the pre-set rule: keep width 1 (tail width worse)
Mean log Q ratio against width 1: -0.225 [-0.461, -0.076], about 20% lower. Lower on five of six datasets (interval below 0 on M3D, EcoMAC, Kemmeren); yeast DREAM5 +0.071 [-0.184, +0.381]. Transcription-factor targets -0.172 [-0.348, -0.032]; co-membership -0.052 [-0.208, +0.011]. No further width variant will be tried.

## Effects against the comparisons (mean log Q ratio of six, 95% interval)
| Method | Against CLR 2007 (Euclidean, clipped) | Against signed Stouffer CLR |
|---|---|---|
| Unit width, every gene | +0.181 [+0.055, +0.263] | +0.153 [+0.024, +0.232] |
| Local width, every gene | +0.217 [+0.125, +0.303] | +0.189 [+0.094, +0.272] |

Local width is above CLR 2007 on all six datasets (interval above 0 on EcoMAC, Kemmeren, K562); unit width on five (interval above 0 on M3D, EcoMAC, Kemmeren), not on yeast DREAM5 (-0.062). Local against unit: +0.036 [-0.036, +0.147], not resolved. Signed Stouffer CLR is 0.028 [0.019, 0.041] above CLR 2007.

With every gene a partner, width 1 gives the median gene 185 (EcoMAC) to 2,021 (HepG2) effective partners.
