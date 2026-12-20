# Resolution-dial pilots: log

Plan: docs/plans/resolution_dial_pilots_plan.md (commit 2061fd2). Code: analysis/dial_pilots/. Entries are written in time order; the definitions below were written before any resample, permutation or simulation was run.

## 20 Dec: Pilot 1 (stored results only)

Computed exactly as defined in the plan from results/pareto/pareto_points.csv (analysis/dial_pilots/dp1_shortfall.R). The frontier was recomputed from the two axes among all points of each dataset including both ladders; it equals the stored `on_frontier` flag on all four datasets. Result files: results/dial_pilots/pilot1_shortfall.csv, pilot1_frontier_check.csv. The plan's wording of the set of q is ambiguous (the first sentence excludes both ladders; the formula says "not a global-temperature-ladder point", which would admit frontier points of the local width ladder). Both readings were computed, flagged by `in_primary_set`, and give the same maximum per dataset.

## Definitions fixed before any resample (written 20 Dec, before the first Pilot 2 replicate)

### Pilot 2: blocks

- EcoMAC: the platform label `platform` of data/ecomac/array_platform.csv, the batch label that analysis/scoreboard/sb_lib.R `sb_load_ecoli` passes to ComBat. Three blocks: "Antisense (GPL199)" 844 experiments, "Genome 2.0 (GPL3154)" 735, "no GEO record" 619 (total 2198). The resampled matrix is the loader's matrix (after ComBat; ComBat is not re-run inside a replicate, because the plan's pipeline is mutual information, clipped Stouffer score, attention). With only three blocks this bootstrap is coarse (a replicate often contains one or two platforms); it is used as the plan specifies. No contiguous-block fallback is used because a label exists.
- M3D: the laboratory (experimenter) label `lab` of results/lab_splits/split_assignments.csv (the project's own resampling unit, `ad_units` kind "lab", matched to the 466 M3D experiments by name). No separate "experiment-set" label exists in the loader; the laboratory label is the batch-type label the project already uses. 39 blocks, sizes 1 to 75 (median 8).
- Bootstrap: one stream `set.seed(1)`, replicates 1..50 drawn in order. A replicate draws blocks with replacement, appends the columns of each drawn block in the order drawn until the total reaches or passes the number of experiments, and keeps the first n columns (n = 466 for M3D, 2198 for EcoMAC). Duplicate columns are kept as they are. Replicate 0 is the unresampled matrix (the reuse gate).
- Quantity (a): mean over genes with at least one candidate of exp(entropy of the attention row) at tau = 1, from `gt_effv(gt_topmat(C), 1)` (C = clipped Stouffer score of the replicate's fit).
- Quantity (b): the registered edge rule applied to the replicate matrix: 10 per-gene permutations of the replicate matrix (seeds ED$seed + 7000 + p, p = 1..10), registered operator (keff 10, cap 50, clipped score), symmetrised lazy operator, largest non-trivial eigenvalue, edge = mean of the 10, t2 = max(1, round(ln 0.05 / ln edge)) by `ed_t2`. If a replicate's edge is outside (0, 1) `ed_t2` stops; this is recorded as NA and counted (not dropped silently).
- Summary: 5th and 95th percentiles over the 50 replicates (R `quantile`, type 7), width in octaves = log2(q95 / q05). Kill rule as written in the plan (more than 2 octaves on either dataset).

### Pilot 3: the edge rule's no-signal output (exactly)

The registered rule (analysis/tcaclr2/edge_depth.R) outputs only edge and t2 = ed_t2(edge); it has no flag of its own, and it STOPS (error "outside (0, 1): no depth rule") when the edge is not in (0, 1). The project's own definition of "no structure" for this rule is in analysis/tcaclr_depth/adaptive/negative_control.R (flag_edge): no observed non-trivial eigenvalue above the LARGEST permuted edge (n_above_max == 0), with the edge taken in the job setting `seperms = 0`, leave-one-out from the other controls. It is used literally:

- A control is the real matrix with every gene permuted independently (`ad_permute_genes`, seed p = 1..20; the plan's seeds 1 to 20).
- For each control, the observed spectrum is the top 40 eigenvalues of the symmetrised registered operator (the largest is the trivial 1); the non-trivial eigenvalues are ranks 2 to 40.
- The permuted-data edge of control p = the largest second eigenvalue among the OTHER 19 controls (leave-one-out `edge_max`; the mean of those 19 is also reported as `edge_mean`).
- PRIMARY flag: no structure = none of the non-trivial eigenvalues (ranks 2..40) of control p exceeds the largest second eigenvalue of the other 19 controls (n_above_max == 0). Reported alongside, never replacing it: n_above_mean (against the mean of the other 19), the leave-one-out permutation p-value (1 + number of others with second eigenvalue at least the control's) / 20, and the same flag against the registered edge file's `edge_max` (10 independent permutations; the stored edge file of the dataset).
- Stated before the numbers (a property of the definition, not a result): in the leave-one-out form the primary share is 19/20 = 95 percent BY CONSTRUCTION (exactly one control, the one with the largest second eigenvalue, can exceed the largest of the others; third and higher eigenvalues of a control lie below its own second one), barring exact ties. The plan's kill rule (FAIL below 95 percent) is therefore passed by construction with this edge, and the primary verdict carries no information about calibration. For that reason the non-degenerate readings are reported next to it with equal prominence: the share of controls whose second eigenvalue is at or below the registered edge file's `edge_max` (largest of 10 independent permutations; expected 10/11 = 91 percent if exchangeable) and at or below the registered mean edge (expected about 50 percent). They are not substitutes for the primary verdict; they say what the primary one cannot.
- Descriptive: mean effective partners at tau = 1 of each control (same function as Pilot 2 (a)).

### Run layout

Scheduler jobs (jobs_pc/sched), one job per replicate or control, 2 threads each; names 96xx. Caches in results/dial_pilots/cache/ (git-ignored).
