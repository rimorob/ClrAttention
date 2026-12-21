# Popularity dial: subtracting a multiple of log stationary probability from the walk read-out

Written before any score of the dial exists. DESCRIPTIVE: nothing is selected, registered or tested; every truth set used here is spent; B. subtilis is not touched. Code `analysis/popularity_dial/`, outputs `results/popularity_dial/`.

## Question (an outside reviewer's analysis, to be tested, not assumed)

For a reversible walk, sqrt(P_ij P_ji) = P_ij sqrt(pi_i / pi_j), where pi is the stationary distribution. After the row z-score, the symmetrised-log read-out is then the row z-score of (log P^9_ij - 0.5 log pi_j). The reviewer's reading: part of what the symmetrised-log read-out does (compared with the registered read-out) is to discount "popular" genes, those with a large stationary probability. This experiment makes that discount an explicit dial and measures it directly.

## Definitions

- Attention matrix A (row-stochastic). One-step lazy operator P1 = 0.5 I + 0.5 A, exactly as stored (`gl_make_P`, `gt_make_P`). Nine-step walk matrix P9 = P1^9 (`gl_walk`, depth 9, lazy weight 0.5).
- Stationary distribution pi: the left Perron vector, pi P1 = pi, sum pi = 1. Computed by power iteration on the sparse P1 from the uniform start, convergence when the L1 change between successive iterates is below 1e-12 (maximum 2,000,000 iterations). Reported per dataset and attention rule: number of iterations, the final L1 change, the final residual |pi P1 - pi|_1, the contraction rate (ratio of the last two changes) and the implied error bound change x rate / (1 - rate). The operator may have several closed classes (absorbing genes with no positive partner, closed groups) and transient genes; the start from the uniform distribution fixes which stationary vector is meant. Transient genes (not in any closed communicating class, found from the strongly connected components of the graph of A by an iterative Tarjan search) are set to exactly pi = 0 and the vector renormalised; the numbers of closed classes, transient genes and genes with pi = 0 are reported. The cross-check with a sparse eigen solver (RSpectra, eigenvalue 1 of the transpose) is reported when the closed class is unique.
- The dial: S_ij(alpha) = log P9_ij - alpha log pi_j. Implemented through the existing row z-score function `gl_zmat` applied to the column-scaled matrix P9_ij pi_j^(-alpha) (the same function and the same non-finite handling as the registered read-out; at alpha = 0 the matrix is P9 itself). Then Stouffer combination (z_ij + z_ji) / sqrt(2), either with clipping at 0 of each z (clip = yes, `wl_tca_vec`) or without (clip = no, as the unclipped variant `tca_unclip` of `gl_variants`).
- alpha = 0, clip = yes is the registered read-out. alpha = 0.5, clip = no approximates the symmetrised-log read-out (exactly, up to the treatment of unreachable pairs, for a reversible walk). alpha = 1 gives the exactly symmetric kernel P_ij / pi_j (reversible case).
- Unreachable pairs and the diagonal: exactly as the registered code. A pair with P9_ij = 0 (non-finite log) is excluded from the row mean and standard deviation, and its z is set to 0 (so it contributes 0 to the Stouffer combination). The diagonal is excluded the same way. For alpha > 0, a pair whose column gene has pi_j = 0 (the column scale is infinite, so S_ij is not finite) is treated identically (excluded from the row z-score, score contribution 0). For every cell the number of such pairs is counted and reported (the share of ordered off-diagonal pairs with P9_ij = 0, and the number of genes with pi = 0). The symmetrised-log read-out's own convention (mean of the finite entries of the two directions; unreachable both ways = lowest value - 1) is NOT used in any dial cell; it appears only in gate G2 and in the stored symmetrised-log point.

## Design (48 cells)

attention rule {registered local (10 effective partners per gene, 50 candidates; `gl_make_P(C, 10, 50)`), unit temperature (one global temperature tau = 1 over the top 50 positive candidates; `gt_make_P(gt_topmat(C), 1)`)} x alpha {0, 0.5, 1} x clip {yes, no} x dataset {M3D, EcoMAC (E. coli, RegulonDB strong/confirmed), K562, HepG2 (human, DoRothEA A-B)} = 2 x 3 x 2 x 4 = 48 cells.

Operators, walk, truth sets, restricted evaluation universe (regulators x genes with at least one known edge) and scorers are reused unchanged (`analysis/symlog_unit_cell/su_run.R` code path; `analysis/pareto/pa_lib.R`): TF-to-gene AUPR / base rate (restricted universe), pooled co-membership AUPR / base rate, complexes AUPR / base rate (K562 CORUM, HepG2 complexes main set; human only). Order of operations as the stored points: `Tm <- gt_topmat(C)`, `diag(C) <- 0`, then the local operator.

## Gates (truth-free in the sense that they compare with stored results; same job, same code path)

- G1 (stops the job before any dial cell is written, 1e-9): (a) alpha = 0, clip = yes, local reproduces stored `local` of `results/pareto/pareto_points.csv`; (b) alpha = 0, clip = yes, unit temperature reproduces stored `G_T+0.00`; (c) the symmetrised-log read-out applied to the same walks (called through the code path of `su_run.R`) reproduces stored `symlog` and the stored `G_T+0.00_symlog` of `results/symlog_unit_cell/points_<dataset>.csv`; all three scores (two on E. coli, three on human), all four datasets. Check (c) is an addition to the brief: it validates the reference of G2.
- G2 (reported, does not stop the job): alpha = 0.5, clip = no, unit temperature, against the symmetrised-log read-out applied to the unit-temperature walk (stored points reproduced under G1c): Pearson and Spearman correlation of the final pair scores over the evaluation pairs (the union of the TF-to-gene, co-membership and complexes pair sets; each set also reported alone; Pearson over all pairs too). Criterion: both >= 0.99 on the union, all four datasets. The same correlation for local attention is reported, descriptive (the reviewer expects 0.95 to 0.98).

## Truth-free diagnostics, per dataset x attention rule

(1) Pearson and Spearman correlation of (log P9_ij - log P9_ji) with (log pi_j - log pi_i) over unordered pairs reachable both ways with pi_i, pi_j > 0 (equal to 1 for a reversible walk; the top-50 cap breaks reversibility); also the regression slope. (2) Standard deviation of log pi over genes with pi > 0, and its 1st and 99th percentiles. (3) Pearson and Spearman correlation of log pi with the row maximum of the first CLR score (largest off-diagonal entry of the row of the CLR matrix) and with the in-attention (column sum of A, diagonal included, so absorbing genes have in-attention 1 from themselves). (4) Share of unordered pairs reachable in P9 one way only and neither way (and both ways). (5) Mean over genes of the within-row correlation between the registered row z-score (alpha = 0, unclipped) and log pi_j over the reachable columns with pi_j > 0 (rows with at least 3 such columns). Also reported: the convergence record of pi, number of closed classes, transient genes.

## Predictions (stated now; no kill rules)

Where a clause compares cells at both clip settings it is evaluated separately for clip = yes and clip = no, both reported, and it counts as held only if it holds for both.

- P1. Unit temperature, M3D and EcoMAC: co-membership decreases monotonically (strictly) as alpha goes 0 -> 0.5 -> 1, for both clip settings.
- P2. Unit temperature, K562 and HepG2: alpha = 0.5 changes TF-to-gene and complexes by no more than 5 percent (relative, either direction) relative to alpha = 0, and co-membership at alpha = 0.5 is at least that at alpha = 0.
- P3. Clip yes versus no changes any score by under 3 percent (relative) in at least 80 percent of the 48 cells (each cell compared with its partner at the other clip setting, all available scores of that cell).
- P4. The standard deviation of log pi for unit temperature ranks EcoMAC >= M3D > K562 and M3D > HepG2.
- P5. Local attention: TF-to-gene at alpha = 0.5 is above alpha = 0 on M3D and EcoMAC, and within 5 percent (relative) on K562 and HepG2.

## Outputs (`results/popularity_dial/`; force-added because `results/` is ignored)

`cells.csv` (48 rows: dataset, attention, alpha, clip, tf_gene, comembership, complexes (NA for E. coli), unreachable share), `diagnostics.csv`, `pi_convergence.csv`, `gate_g1.csv`, `gate_g2.csv`, `regret.csv`, `predictions.csv`, per-dataset files and run logs, `popularity_dial.png`, `popularity_dial_caption.md`.

Regret = 1 - Q / Q_best with Q = TF-to-gene x co-membership. Two versions: (A) Q_best = the largest Q over the fixed reference set (the seven reference rows of `results/sparse_attention_arms/regret_summary.csv`: CLR, flat attention over 50, `G_T+0.00`, local, symmetrised-log, tcaCLR2, V2; their Q from `results/pareto/pareto_points.csv`), so regret can be negative; (B) Q_best = the largest Q over that set plus all 48 cells of the same dataset.

Resources: memory declared from a smoke run of the gates on HepG2 (the largest dataset); the four datasets run in parallel through the scheduler (`jobs_pc/sched`), nice 19, one job per dataset.
