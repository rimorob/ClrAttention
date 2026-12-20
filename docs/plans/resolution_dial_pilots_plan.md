# Resolution-dial pilots: four cheap checks of the "one dial" framing (exploratory, truth-free except pilot 1)

Written before any number of this study exists. Question (PI, 20 Dec): is the framing "one dial moves the same score between direct-edge accuracy and module accuracy, with unit temperature as a default" supported by evidence that does not rely on the spent truths? These are kill-only pilots: each has a written failing reading; none selects a setting. Nothing here changes the registered tcaCLR. Code `analysis/dial_pilots/`; outputs `results/dial_pilots/`.

The frozen family: tcaCLR with one global temperature tau (softmax of the clipped Stouffer score over each gene's top-50 positive candidates), lazy walk P = 0.5 I + 0.5 A, t = 9, second context-likelihood score; ladder tau = 2^k, k = -4 to +2 in steps of 0.5 (13 points, as `results/global_temp_ladder/`). Unit temperature is k = 0. Depth is not varied.

## Pilot 1: frontier shortfall (stored results only)

For each of the four Pareto datasets (M3D, EcoMAC, K562, HepG2) take every point of `results/pareto/pareto_points.csv` that is not a ladder point (all methods, both ladders excluded); the frontier F = the points not dominated on (TF-to-gene ratio, co-membership ratio) among ALL points of the file including both ladders. For each point q of F that is not a global-temperature-ladder point: shortfall(q) = min over the 13 global-temperature ladder points r of max(0, 1 - r_x / q_x, 1 - r_y / q_y) (the smallest uniform relative deficit of a ladder point against q on both axes). Report the table of shortfalls per dataset and the maximum. FAIL (kill) if the maximum exceeds 7 percent on any dataset. Also report the same for the single point unit temperature (k = 0) against every q of F (descriptive, not a kill rule).

## Pilot 2: stability of the settings under resampling of experiment blocks (M3D and EcoMAC)

Blocks: the batch / platform / laboratory label the project loaders already use (EcoMAC: the ComBat platform label; M3D: the experiment-set label if one exists); if none exists for a dataset, contiguous blocks of 20 experiments. The block definition is recorded in the log before any resample is drawn. B = 50 bootstrap replicates (resample blocks with replacement until the number of experiments is reached; seed 1), full pipeline re-run on each (mutual information, clipped Stouffer score, attention). Quantities: (a) the mean effective partners per gene at tau = 1 (exp of the entropy of the attention row, mean over genes with at least one candidate); (b) the depth t2 of the registered edge rule (`ed_t2`, label-free, as in tcaCLR2). Report the 5th to 95th percentile interval of each and its width in octaves (log2 of the ratio of the bounds). FAIL for a quantity if its interval spans more than 2 octaves (a factor of 4) on either dataset. A reuse gate: the unresampled values equal the stored ones (22.3 on M3D, 19.1 on EcoMAC for (a); the stored edge file for (b)).

## Pilot 3: null calibration of the label-free edge rule (M3D and EcoMAC)

Per-gene permuted data (each gene's expression profile permuted across experiments independently; 20 permutations per dataset, seeds 1 to 20), full pipeline, then the registered edge rule. "No structure" = the rule finds no eigenvalue of the walk operator above the permuted-data edge (the rule's own definition of no signal; use the rule's existing no-signal output, record exactly what it returns). Report the share of permutations returning no structure. FAIL if it is below 95 percent on either dataset. Also report, for the same permutations, the mean effective partners at tau = 1 (descriptive: how much broader than the observed value).

## Pilot 4: planted simulation, does the dial separate the two read-outs?

Generator (parameters fixed in a spec file `analysis/dial_pilots/sim_spec.md` that is committed BEFORE any simulated score is computed; ranges below, the spec picks single values): G = 2000 genes; sample sizes n = 466 and n = 2198; 10 seeds each. Structure: 20 hub stars (a regulator with 15 to 40 targets, target = beta x regulator + noise, within-star correlation 0.4 to 0.7); 40 small cliques (3 to 6 genes sharing one latent factor, within-clique correlation about 0.6); 10 large modules (30 to 60 genes sharing one latent factor, within-module correlation about 0.25 to 0.35); 3 global nuisance factors (growth-like) loading on 30 percent of all genes; the rest background noise. Truth: star edges (regulator to targets, undirected) for the direct-edge read-out; same-clique and same-module pairs for the co-membership read-out. Score the 13 ladder temperatures, the registered local method and CLR with the project's scorers (AUPR over base rate). Report, per seed: the best temperature for each read-out, the score of unit temperature relative to the best of the ladder on each read-out, and CLR and local relative to the best. FAIL (the dial does not separate the prongs in a planted setting) if the best temperature for stars is NOT at least one octave (2 half-octave steps) below the best temperature for cliques and modules in at least 8 of 10 seeds at BOTH n.

## Predictions (stated now)

1. Pilot 1: the maximum shortfall is between 5 and 7 percent (the earlier read-only calculation gave up to 6.6 percent for tcaCLR2's co-membership on M3D and EcoMAC); passes.
2. Pilot 2: (a) mean effective partners at unit temperature spans less than 2 octaves on both datasets (confidence 0.8); (b) the edge-rule depth t2 spans more than 2 octaves on at least one dataset (confidence 0.5; it fails).
3. Pilot 3: at least 95 percent of permutations return no structure on both datasets (confidence 0.85).
4. Pilot 4: the dial separates the prongs (stars below cliques and modules by at least one octave) in at least 8 of 10 seeds at both n (confidence 0.7); unit temperature is within 10 percent of the best ladder point on both read-outs in at least 7 of 10 seeds at each n (confidence 0.5).

## Reading (decided now)

- All four pass: the paper may say that the family is stable under resampling, calibrated under the null (for the edge rule) and separates the two read-outs in a planted setting, and that unit temperature is a reasonable fixed default; it still cannot say unit temperature is optimal, and no held-out claim follows.
- Pilot 1 fails: drop "one dial reaches the frontier"; show two axes.
- Pilot 2 (a) fails: unit temperature is not a stable default under resampling; do not present it as parameter-free. Pilot 2 (b) failing only removes the label-free depth rule as a candidate.
- Pilot 3 fails: the label-free edge rule is not calibrated; do not use it for any setting.
- Pilot 4 fails: the "dial separates the prongs" claim is empirical only (real data), not supported in a planted setting.
No pilot result selects a setting, and none is carried to held-out data by this plan.

## Not done

No B. subtilis, no scoring of the spent truths except stored-point arithmetic in Pilot 1. No intervals on truth scores.
