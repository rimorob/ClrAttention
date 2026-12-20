# Pilot 4 simulation specification (written and committed before any simulated score of this pilot)

Plan: docs/plans/resolution_dial_pilots_plan.md, Pilot 4. This file picks single values inside the plan's ranges and fixes the generator, seeds, scorers and the way the written rules are applied. Code: analysis/dial_pilots/dp4_lib.R (generator, truths, scorers), dp4_run.R (one compendium), dp4_gate.R (reuse gate), dp4_assemble.R (tables and verdict). Nothing here is tuned on any score; no setting is selected by the pilot.

## Generator (exact)

Genes G = 2000. Sample sizes n = 466 and n = 2198 (the sample sizes of M3D and EcoMAC). Seeds s = 1 to 10 at each n (20 compendia).

Layout (depends on s only, so a seed has the same gene roles at both sample sizes): `set.seed(1000 + s)`, one random permutation of the 2000 genes, roles taken from it in this order without overlap.

| Structure | Count | Size | Within-structure correlation |
|---|---|---|---|
| Hub star: one regulator and its targets | 20 stars | targets per star `round(seq(15, 40, length.out = 20))` (15 to 40, mean about 27.5) | regulator-to-target correlation 0.55 (inside the plan's 0.4 to 0.7); target-to-target correlation 0.55^2 = 0.3025 |
| Small clique: genes sharing one latent factor | 40 cliques | 3, 4, 5, 6 genes, ten cliques of each size | 0.60 |
| Large module: genes sharing one latent factor | 10 modules | `round(seq(30, 60, length.out = 10))` (30 to 60, mean 45) | 0.30 (inside 0.25 to 0.35) |
| Background | the remaining genes (about 800) | | none |

Data, n experiments: `set.seed(2000000 + 10000 * (n == 2198) + s)`. Start from a G x n matrix of independent standard normal values. Star: regulator row r kept; each target = 0.55 r + sqrt(1 - 0.55^2) e (e = the target's own normal row). Clique and module members: sqrt(rho) f + sqrt(1 - rho) e, one fresh latent factor f per group (normal over experiments). Three global nuisance (growth-like) factors, each a fresh normal vector over experiments; for each factor a random 30 percent of ALL genes (independent draw per factor, structured or not) load on it with a random sign and loading 0.5; the nuisance loading is added to the gene's row, then every row is divided by sqrt(1 + 0.25 x number of nuisance factors loaded on that gene), which restores unit variance. Rank-based mutual information makes the marginal scale irrelevant; the unit variance is only for clarity.

## Truths (the read-outs)

- Direct-edge read-out (stars): the restricted TF-to-gene universe the real-data axis uses (PI rule: known regulators x genes known in the truth): pairs (regulator, g) with the regulator one of the 20 planted regulators and g one of the genes known in the truth (a planted regulator or a star target), each unordered pair once; positives = the regulator-to-target edges (undirected). Target-target pairs within a star are not in the universe and not positives.
- Co-membership read-out (primary): pairs among the genes that belong to at least one clique or module; positive = the two genes share a clique or share a module (the project's pooled co-membership convention, `comembership_pairs`). This is the plan's "same-clique and same-module pairs".
- Descriptive only: cliques alone (pairs among clique genes, positive = same clique) and modules alone (pairs among module genes, positive = same module).

## Scoring

For each compendium: `gl_fit` (mutual information with the "hg" bins, clipped Stouffer CLR score, as the real-data pipeline), then, each at walk depth t = 9 with the clipped Stouffer read-out of the global-temperature ladder (`wl_tca_vec`): the registered local method (per-gene width, keff 10, cap 50, `gl_make_P`) and the 13 ladder temperatures tau = 2^k, k = -4 to +2 step 0.5 (`gt_topmat`, `gt_make_P`, top-50 positive candidates, global softmax temperature, lazy walk 0.5 I + 0.5 A); plus CLR (the clipped Stouffer score itself). Metric: AUPR over base rate = `ap_fast` / positive rate on the read-out's pair set (`dp4_ratio`, the project's scorer, as pa_ratio). Depth is not varied.

Per seed and n, per read-out (direct edge, co-membership; also cliques and modules descriptively): the best temperature = the ladder k with the largest score (first maximum, lowest k, in case of an exact tie); the score of unit temperature (k = 0) divided by the best ladder score; the CLR score and the local score divided by the best ladder score.

## How the written rules are applied

- Pilot 4 FAIL rule (plan): the dial fails to separate the read-outs if the best temperature for stars is NOT at least one octave (2 half-octave steps, i.e. k_stars <= k_comembership - 1) below the best temperature for the co-membership read-out in at least 8 of 10 seeds at BOTH n. Primary: the pooled co-membership read-out (cliques and modules together), because the plan defines two read-outs. The stricter reading (stars at least one octave below the best temperature of cliques alone AND of modules alone) is reported alongside, not substituted.
- Prediction 4 second part: "unit temperature within 10 percent of the best ladder point on both read-outs" = in a seed, unit-temperature score / best ladder score >= 0.90 on the direct-edge read-out AND on the pooled co-membership read-out; counted over the 10 seeds at each n (the prediction needs at least 7 of 10 at each n).
- 466 and 2198 are separate conditions; the rule has to hold at both.

## Reuse gate (before any simulated score of this generator)

`dp4_gate.R` regenerates the compendium of the stored planted-module simulation (sim_structure(1), N = 150, Gaussian noise, identity marginals; analysis/sim_planted/sim_lib.R), runs it through this pilot's scorer path (gl_fit, local operator keff 10, cap 50, t = 9, `wl_tca_vec`, `ap_fast`) and requires the T1 AUPR of CLR and of tcaCLR to equal `results/sim_planted/units/N150_gaussian_identity_s01.rds` to 1e-9. A failed gate stops Pilot 4.

## Compute

One scheduler job per compendium (20 jobs), 2 threads each; memory declared from a smoke run (below the main run, not a guess).
