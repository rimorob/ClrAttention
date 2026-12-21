# Bridging check: a fixed set of arms on yeast and Kemmeren, and a bootstrap-calibrated success rule for a later held-out test

Status: written and committed before any score or bootstrap number of this study. Descriptive and estimation only. Nothing is selected, registered or declared a result of a test by this study; the only things it fixes are the measured noise levels (standard errors, interval widths, minimum detectable differences) that a later success rule can be calibrated against. Bacillus subtilis stays sealed: no file, count or truth of it is looked for or read.

## 1. Question

How much noise does a comparison of the primary candidate (unit-temperature attention with an unclipped read-out) against the other fixed arms carry when the evaluation resamples whole regulators (or whole truth groups), and what difference could a one-dataset test detect? Yeast and Kemmeren are the bridge: their truths are already spent, but the unit temperature was never used to choose anything on them. The four main datasets (M3D, EcoMAC, K562, HepG2) are re-scored through the same code so that intervals exist for them too.

## 2. Arms (fixed before any number)

All arms use the existing operator and read-out code (analysis/pareto/pa_lib.R and what it sources; analysis/popularity_dial/pd_lib.R `pd_vecs`; the `symlog_vec` lines of analysis/symlog_unit_cell/su_run.R, verbatim). The CLR first-stage score matrix comes from `gl_fit`; candidates from `gt_topmat` (cap 50); the walk is `gl_walk` to depth 9 with the lazy factor of `GL$alpha`.

| id | arm | operator | read-out |
|---|---|---|---|
| A1 | PRIMARY candidate | global temperature tau = 1 (log2 tau = 0), top-50 cap, `gt_make_P(Tm, 1)` | row z-score of P^9, no clipping, Stouffer (z_ij + z_ji)/sqrt(2) (= popularity dial alpha 0, clip no, analysis/popularity_dial/) |
| A2 | same operator | as A1 | row z-score, clipped at 0 (registered read-out) = stored G_T+0.00 |
| A3 | CLR 2007 reference | none | first-stage CLR score `C[U$ut]` |
| A4 | registered local attention | `gl_make_P(C, HCE$keff = 10, HCE$cap = 50)`, 9 steps | registered clipped read-out (`wl_tca_vec`) = stored "local" |
| A5 | symmetrised-log read-out | as A4 | stored "symlog" (`symlog_vec`) |

Descriptive extras (never used for selection, never part of Q_best): flat-50 (uniform weights over the top-50 candidates, `A_from_sets` / `P_from_A` as analysis/sparse_attention_arms/sa_score.R = stored FLAT50); unit temperature with symmetrised-log read-out (stored cell analysis/symlog_unit_cell/); scale check, log2 tau = -1 and +1 with the A1 read-out (also the clipped read-out of those two, used only as a reuse gate against stored G_T-1.00 and G_T+1.00).

"CLR" in the ratios of the brief is A3.

## 3. Datasets and truths (what exists; no new truth source)

Evaluation universe rule (as everywhere): TF-to-gene pairs are restricted to known regulators x genes with at least one known edge in that truth (`v2e_universe(...)$primary`, `pa_restrict`). Co-membership pairs are all pairs among the genes of the truth groups, with the stored removals of each truth (same-operon pairs for RegulonDB; the stored excluded-pair files for complexes).

| dataset | genes | TF-to-gene truth (regulators; restricted pairs; positive) | co-membership truth, pooled (pairs; positive) | complexes |
|---|---|---|---|---|
| yeast (DREAM5 network 4 expression) | 5,950 | DREAM5 network 4 gold standard (114; 220,761; 3,935) | Complex Portal yeast complexes (1,282,352; 13,438) | this is the co-membership axis; no regulon-pooled co-membership exists for yeast, none is built |
| Kemmeren deleteome (Arm B matrix) | read from the data at run time (about 6,200) | DREAM5 network 4 gold standard on the Kemmeren genes (114; 214,263; 3,791) | CYC2008 complexes (875,781; 10,308) | this is the co-membership axis; no regulon-pooled co-membership, none is built |
| M3D | 4,297 | RegulonDB strong and confirmed (199; 391,035; 3,971) | RegulonDB regulons pooled (1,762,067; 166,112) | not used |
| EcoMAC | 4,189 | RegulonDB strong and confirmed (197; 376,861; 3,879) | RegulonDB regulons pooled (1,673,101; 157,159) | not used |
| K562 | 5,671 | DoRothEA A-B (150; 296,325; 4,368) | DoRothEA A-B regulons pooled (2,797,795; 512,093) | CORUM complexes (2,552,670; 33,840): point scores only, not in Q, not bootstrapped |
| HepG2 | 9,622 | DoRothEA A-B (179; 467,727; 6,377) | DoRothEA A-B regulons pooled (4,382,280; 823,232) | Complex Portal human (2,079,772; 17,417): point scores only, not in Q, not bootstrapped |

Both axes exist on all six datasets, so Q = (TF-to-gene AUPR / base) x (co-membership AUPR / base) everywhere. (AUPR = area under the precision-recall curve; base = positive rate of the pair set; ratios as `pa_ratio`.) For yeast and Kemmeren the co-membership truth is the complexes truth that the earlier yeast and Kemmeren studies already used.

## 4. Reuse gates (stop before anything is written; tolerance 1e-9 unless stated)

Main datasets (stored files results/pareto/pareto_points.csv, results/popularity_dial/cells_<ds>.csv, results/symlog_unit_cell/points_<ds>.csv):
- A1 = popularity-dial cell (unit temperature, alpha 0, clip no): TF-to-gene, co-membership and (human) complexes;
- A2 = stored G_T+0.00; A3 = stored CLR; A4 = stored local; A5 = stored symlog; flat-50 = stored FLAT50; unit symmetrised-log = stored G_T+0.00_symlog; clipped read-out at log2 tau -1 and +1 = stored G_T-1.00 and G_T+1.00.

Yeast and Kemmeren (no stored Pareto points): A3 and A4 TF-to-gene against results/v2_tf_edge/arm_values_<ds>.csv (CLR, local); A2, A3 and A4 co-membership against results/global_temp_ladder/surface_all.csv (R9, raw, complexes_main, columns T+0.00, CLR, tcaCLR). No stored values exist on these two datasets for: A2 on TF-to-gene, A1, A5, flat-50, unit symmetrised-log, scale check. For these the code path is the one gated on the four main datasets (same functions, same script), which is stated as a limit rather than gated.

Bootstrap gate: the all-weights-one weighted AP of every arm equals the point score to 1e-9 for both axes.

## 5. Statistics (fixed here)

Scores are computed once on the full gene set (no refit of any operator inside a replicate). The bootstrap resamples the evaluation blocks only, so it measures sampling variation of the truth (which regulators / which groups), not of the expression profiles.

Weighted AP. For weights w on the pair rows: AUPR = sum over distinct score thresholds of (increment of weighted true positives) x (weighted precision at the threshold) / (total weighted positives), ratio to base = AUPR / (sum(w y) / sum(w)); ties handled as `wap` (analysis/direct_edge_defect/lib.R), which equals `ap_fast` / base with all weights one (gated).

TF-to-gene axis (blocks = regulators). Block = the regulator owning the pair (the TF end; for a TF-TF pair the first index, as `v2e_blocks`). Replicate b: counts c_t of `sample.int(n_tf, replace = TRUE)` over the regulators of the restricted universe; the weight of a pair is the count of its owner. Equivalent to copying the rows of the resampled regulators, without copying.

Co-membership axis (blocks = truth groups: regulons or complexes). Replicate b: counts c_g of `sample.int(K, replace = TRUE)` over the K groups. Weights by block-weighting, never by copying pair rows:
- the gene multiplicity m_a = max over groups g containing gene a of c_g (0 if no resampled group contains a);
- a positive pair (a, b) has weight max over groups g containing both a and b of c_g (a pair shared by several groups is one pair: it is counted once per copy of its most-copied group, not once per group; with all c_g = 1 its weight is 1);
- a negative pair (a, b) has weight m_a x m_b;
- with all c_g = 1 every pair weight is 1 (gated). A pair removed from the stored truth (same-operon or excluded) is not a row and stays out.
The truth groups (member lists) are rebuilt by the stored builders (`make_regulons`, `dorothea_sets`, `tc_build_truths`) and the rebuilt pair table is checked equal to the stored pair table (gate).

Resampling plan. B = 1000. `set.seed(1)`; the TF-axis counts for b = 1..1000 are drawn first as one stream, then `set.seed(1)` again and the group counts are drawn as a second stream. Replicate b uses the b-th draw of each stream. The same replicate is used for every arm (paired); the two axes use independent draws. Percentile intervals (2.5 and 97.5 percent; regret also 5 and 95 percent).

Quantities per dataset, all arms: Q_arm = TF-to-gene ratio x co-membership ratio (point and per replicate); each axis separately.
- Log ratios log(Q_A1 / Q_X) for X in A2, A3 (= CLR), A4, A5.
- Q_best = max over {A1, A2, A3, A4, A5}, recomputed inside every replicate; regret_A1 = 1 - Q_A1 / Q_best (median, 5th and 95th percentile, and the 95 percent interval); share of replicates in which each arm is the best (ties split equally, which cannot happen to double precision except identical arms).
- Test (a): A1 beats CLR. p = (1 + number of replicates with log(Q_A1 / Q_CLR) <= 0) / (B + 1).
- Test (b): no comparator beats A1. For X in A2, A4, A5, p_X = (1 + number of replicates with log(Q_X / Q_A1) <= 0) / (B + 1); it is the percentile-bootstrap p-value of the one-sided null "X is not better than A1" against "X is better"; a small value means X significantly beats A1 (rule violated), a large value means A1 holds up. Holm adjustment across the three. The complementary p-value that A1 beats X (log(Q_A1 / Q_X) <= 0) is reported alongside, Holm-adjusted across the three as well, for information.
- Standard error SE of log(Q_A1 / Q_X) (standard deviation of the replicates). Minimum detectable difference at 80 percent power, one-sided alpha 0.05 (normal approximation): MDD = (z_0.95 + z_0.80) x SE = (1.645 + 0.842) x SE = 2.49 x SE, in log Q units (a log ratio; multiply out for a percent).
- The half-width of the 95 percent percentile interval of log(Q_A1 / Q_best) and of regret_A1 ((q97.5 - q2.5) / 2).
- Pooled view across datasets (descriptive): per replicate, the mean over datasets of the log ratio (dataset as the block; replicate b of each dataset is an independent draw); point = mean of the per-dataset points; SE and 95 percent interval from the replicates. Reported for the two bridge datasets, the four main datasets and all six.

Proposed margin for a one-new-dataset test (text only, not a decision): (i) the smallest of the per-dataset MDDs of log(Q_A1 / Q_X) over X in A2, A4, A5 and CLR; (ii) the median over datasets of the half-width of the 95 percent interval of log(Q_A1 / Q_best); (iii) for a new dataset with N regulators, the expected half-width = half-width_observed x sqrt(N_observed / N) per dataset (1/sqrt(N) scaling), tabulated for N = 25, 50, 100, 200. N_observed = the number of regulators with at least one known target in the restricted TF-to-gene universe of that dataset (reported). The same scaling is applied to the MDD. The co-membership axis has K groups; K is reported but the scaling uses the regulator count as the brief states.

## 6. Predictions (written before any number)

- P1: A1 regret (point estimate, 1 - Q_A1 / max over the five arms) is under 5 percent on both yeast and Kemmeren.
- P2: A1 beats CLR significantly (test (a) p < 0.05) on both yeast and Kemmeren.
- P3: A1 and A2 differ by less than 3 percent on each axis (|ratio - 1| < 0.03, TF-to-gene and co-membership separately) on both yeast and Kemmeren.
- P4: the half-width of the 95 percent interval of regret_A1 on a single dataset is at least 5 percent (that is, a single dataset cannot pin the regret to better than plus or minus 5 percent), on both yeast and Kemmeren.
Each is reported held or failed on the two bridge datasets; the four main datasets are shown for context only.

## 7. Implementation and outputs

Code analysis/bridging_check/: `bc_run.R` (one dataset: truths, operators, the arms, gates, point scores, pair-score cache restricted to the pairs of the two axes, group structure; `--mode smoke` runs the unit-temperature part only, to declare memory), `bc_boot.R` (one dataset: weights, the bootstrap replicates for every arm, per-replicate Q matrices), `bc_assemble.R` (summaries, tests, MDD, pooled view, margin proposal, figure, caption). Jobs analysis/bridging_check/jobs/ in the format of analysis/popularity_dial/jobs/ (`# mem`, `# cpus`, `# after`), run through jobs_pc/sched (no other queue touched).

Outputs in results/bridging_check/ (force-added if ignored): scores_<ds>.csv and scores.csv (all arms, all axes, plus gate results), bootstrap_summary.csv, tests.csv, mdd.csv, pooled.csv, margin.csv, bridging_check.png, bridging_check_caption.md. The per-replicate cache (cache_<ds>.rds, roughly 0.1 to 0.6 GB per dataset) is listed in docs/disk_budget.md as deletable.

## 8. Limits stated in advance

Spent truths (all six datasets); descriptive; the bootstrap holds the scores fixed; arms other than A2, A3, A4 on yeast and Kemmeren have no stored value to reuse; interval widths measured here are for these truths and these arms and are carried to a new dataset only through the 1/sqrt(N) scaling, which assumes the pair-level dependence structure of the new truth is comparable.
