# Unit temperature with the symmetrised-log read-out: the missing cell of a 2 x 2 design

Written before any score of the new cell exists. DESCRIPTIVE: nothing is selected, registered or tested; every truth set used here is spent. Code `analysis/symlog_unit_cell/`, outputs `results/symlog_unit_cell/`.

## The cell

Two choices of attention rule (rows) crossed with two choices of read-out (columns):

| | registered read-out | symmetrised-log read-out |
|---|---|---|
| **registered local attention** (per-gene temperature, 10 effective partners, 50 candidates) | stored `local` | stored `symlog` |
| **global temperature 1** (log2 tau = 0, "unit temperature", softmax over the top 50 candidates) | stored `G_T+0.00` | **new cell, `G_T+0.00_symlog`** |

- Registered read-out: row z-score of log P^9 over reachable pairs, clipped at 0, then Stouffer symmetrisation (`wl_tca_vec`).
- Symmetrised-log read-out: L_ij = mean of the finite entries of (log P^9_ij, log P^9_ji); pairs unreachable both ways get min - 1; row z-score of L over reachable off-diagonal entries WITHOUT clipping; combined as (z_ij + z_ji) / sqrt(2). These are the lines of `analysis/symlog_arm/sl_run.R` (also in `analysis/pareto/pa_human_ext.R`), copied unchanged.
- Attention: local = `gl_make_P(C, keff 10, cap 50)`; global = `gt_make_P(gt_topmat(C), tau = 1)`; walk to depth 9 with lazy weight 0.5 (`gl_walk`). Both exactly as in the stored points.
- Datasets: M3D, EcoMAC (E. coli, RegulonDB strong/confirmed; two axes) and K562, HepG2 (DoRothEA A-B; plus a third read-out, complexes, not an axis). Truth sets, restricted universe (regulators x genes with at least one known edge) and scorers are `analysis/pareto/pa_lib.R` (`pa_restrict`, `pa_human_truths`, `pa_ratio`, `pa_pt_vec`), as `analysis/extended_temperature_ladder/el_run.R`.

Reported per dataset: TF-to-gene AUPR / base rate (restricted universe), pooled co-membership AUPR / base rate, and for K562 and HepG2 complexes AUPR / base rate, for the new cell, plus the four-cell table assembled from stored values.

## Reuse gates (same job as the new cell, same code path; only the attention or the read-out is switched; stop on failure before the new cell is written)

(a) Global temperature 1 with the registered read-out reproduces stored point `G_T+0.00` of `results/pareto/pareto_points.csv` (TF-to-gene, co-membership, and complexes on K562 and HepG2) to 1e-9 on all four datasets.
(b) Registered local attention with the symmetrised-log read-out reproduces stored `symlog` to 1e-9 on all four datasets; registered local with the registered read-out also reproduces stored `local` (same walk, one more read-out).
Memory is declared from a smoke run of the gate cells on HepG2, the largest dataset.

## Predictions (stated now)

(i) Co-membership of the new cell is at least that of unit temperature with the registered read-out (`G_T+0.00`) on all four datasets (the read-out lifts co-membership).
(ii) TF-to-gene of the new cell is below that of `G_T+0.00` on all four datasets.
(iii) On K562 and HepG2 the complexes score of the new cell is below that of `G_T+0.00`.
(iv) Regret of the new cell is at most 5 percent on all four datasets. Regret = 1 - Q / Q_best with Q = TF-to-gene score x co-membership score; Q_best = the largest Q over the fixed reference set (the seven reference rows of `results/sparse_attention_arms/regret_summary.csv`: CLR, flat attention over 50, `G_T+0.00`, local, symmetrised-log, tcaCLR2, V2) and this cell. The Q_best that also includes the sparse-attention arms (`stage2_scores.csv`) is shown beside it.

No kill rules. Nothing is selected: a cell that scores well here would still need a fresh test. Scores are on spent truth sets.

## Outputs

`points.csv` (dataset, method_id `G_T+0.00_symlog`, the three scores, regret), `four_cells.csv` (the four cells, all datasets, from stored values plus the new cell), `gate_<dataset>.csv`, `regret.csv`, `predictions.csv`, `four_cells.png` (per dataset the four cells in the plane TF-to-gene by co-membership, CLR marked), `report.md`, run logs.
