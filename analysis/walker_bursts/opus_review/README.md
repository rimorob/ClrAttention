# Basins or sinks? Pipeline-matched null and attention-width sweep (label-free)

No ground-truth network or annotation is read anywhere here. Expression is read directly from the expression files only
(M3D: `data/E_coli_v4_Build_6/avg_..._exps466probes4297.tab`; yeast: `data/dream5/synapse/net4/net4_expression_data.tsv`).

## Statistic (exact, no simulation; `exact_slope.py`)
For gene i, D_i(t) = exp(entropy of row i of P^t), at t = 1, 2, 3, 4, 6, 8, ... (factor about sqrt(2)) up to 2^18.
Slope s_i(t) = d log D / d log t (a 1-D chain gives 0.5, i.e. D grows like sqrt(t); a 2-D sheet about 1).
Dip prominence = min(highest slope before, highest slope after) - slope at the deepest interior dip: fill, stall, escape.
Computed on the directed operator (lazy, top-50 positive partners, softmax width tau) and on the reversible operator
(lazy walk on A + A^T). Global: largest ratio of consecutive implied timescales of the reversible operator.
Trap measures: genes occupied by single walkers in 128-step windows, share of windows under 10 genes, genes holding
half of walker time (trap.py, simulated); exact: genes holding half of the stationary mass, effective partners,
share of genes whose top partner's top partner is themselves, median late slope (negative = mass drains into sinks).

## Simulated expression, same genes x profiles as each real dataset (`ob_sim.R`)
Real X is gene-centred; X = U S V^T. Gene loadings are replaced, the profile side (S, V) is kept:
- null: loadings Z S, Z Gaussian: a continuous elliptical cloud of genes, no clusters;
- planted rho: loadings (sqrt(rho) C_module + sqrt(1 - rho) Z) S, modules of 25-100 genes (log-uniform), rho = 0.5, 0.2.
Noise is not set by hand: keeping the full singular spectrum keeps the real split between strong and weak directions,
so the sum of squared gene-gene correlations is matched in expectation. Each simulated gene is then mapped onto the
real gene's own sorted values (rank-preserving), so marginals are identical. The mutual-information quantiles of real
and simulated data are reported to check comparability. All go through the same pipeline as the real S:
package clr 0.2.0 `estimate_mi(bins = "hg", transform = "none")`, `calibrate(method = "normal", combine = "stouffer")`,
signed score S = (z_ij + z_ji)/sqrt(2) (`gl_unclipped_clr`), then top-50 width tau.

## Stated before looking at any real-data number
1. Positive control must fire: planted rho = 0.5, reversible operator, median dip prominence above the null's
   99th percentile, and a timescale ratio above the null's. rho = 0.2 reports how far down power reaches.
   If rho = 0.5 does not fire, the statistic is not usable on this pipeline and no real-data claim is made.
2. Null: reversible dip prominence near 0 (90th percentile under 0.1). Directed operator: I expect the null to show the
   same one-way sinks as the real data (negative late slope, half the stationary mass on under 100 genes). If so,
   the sinks come from the top-50, width-1 directed construction, not from biology.
3. Real vs null (reversible): evidence for basins only if the share of real genes above the null's 99th percentile of
   dip prominence clearly exceeds 1% (taken as at least 5%) and the real timescale ratio exceeds the null's.
   Expectation (from the first review): no; real looks like the null.
4. Width sweep (0.5, 1, 2, 4, 8, real and null): wider softmax raises effective partners and removes the sinks;
   I expect genes holding half the walker time to rise from tens to over 1,000 and the late slope to reach 0 by width 2-4.
   The reversible dip statistic should stay near the null at every width.
5. Depth per dataset: a per-gene stall time t* (and neighbourhood size D(t*)) is a usable depth only where the dip
   exceeds the null; otherwise no data-driven depth follows from this statistic.

## Results (run 23 Dec 2026; files in `results/walker_bursts/opus_review/`, tables from `ob_assemble.py`)
Jobs: `jobs_pc/sched/9982_ob_sim_{m3d,yeast}`, `9983_ob_curves_*`. Signed check: clr 0.2.0 `clr_scores` equals the
unclipped formula to 1e-13. Tuned generator: ell = 2, sigma = 0.5 for both datasets.

Mutual information quantiles (0.5 / 0.9 / 0.99 / 0.999):
| | real | null |
|---|---|---|
| M3D | 0.041 / 0.111 / 0.239 / 0.387 | 0.065 / 0.173 / 0.263 / 0.322 |
| yeast | 0.067 / 0.145 / 0.283 / 0.438 | 0.069 / 0.185 / 0.298 / 0.378 |
The null matches the bulk but has a lighter extreme tail, so its top partners are far less concentrated
(median effective partners at width 1: null 45, real 12 M3D / 28 yeast).

Against the statements:
1. Positive control, per-gene dip (reversible): fires. Share of genes above the null's 99th percentile, width 1:
   planted 0.1 = 84% (M3D), 56% (yeast); planted 0.2 = 56%, 34%; similar at every width. The timescale ratio does NOT
   fire on M3D (planted 1.35-1.47 vs null 1.8-2.0); on yeast it does for planted 0.1 (2.6-5.1 vs 2.0-2.2). The global
   ratio is therefore not used as evidence.
2. Null, directed operator at width 0.5-1: one-way sinks as in the real data (half the stationary mass on 2-6 genes,
   98-100% of 128-step windows under 10 genes). Confirmed: the sinks come from the directed top-50 softmax construction
   (mutual near-duplicate pairs that many genes point into), not from biology. Null reversible dip: 99th percentile
   0.02-0.09 at widths 0.5-1, exactly 0 at widths 2-8.
3. Real vs null (reversible), share of genes above the null's 99th percentile (share with prominence above 0.1):
   M3D 7.7 (7.1), 6.1 (3.7), 5.1 (2.4), 5.5 (1.9), 6.1 (1.6)% at widths 0.5, 1, 2, 4, 8;
   yeast 6.2 (6.1), 5.9 (4.4), 9.6 (0.6), 17.5 (0.4), 22.4 (0.4)%. At widths 2-8 the null's 99th percentile is 0, so
   the first number counts any nonzero dip and overstates; the second shows strong dips vanish as the softmax widens,
   while the planted control keeps 36-72% above 0.1. Per the stated rule the per-gene part passes at width 0.5-1
   (about 4-7% of genes with dips the null does not produce); the timescale part is uninformative (see 1).
   Reading: a small minority of genes sit in tight clumps, visible only while attention is sharp; no dumbbell
   landscape for most genes.
4. Width sweep, directed operator: null sinks disappear by width 2-4 (half of walker time on 298 then 555 genes).
   Real sinks do not: at width 2 they get worse (half the stationary mass on 3 genes M3D, 2 yeast; late slope -0.5 to
   -0.6); at width 4-8 the windows are no longer trapped (under 10 genes: 4% / 2% then 0%) but half the mass still sits
   on 43-50 (M3D) and 124-130 (yeast) genes, against 550-590 in the null; M3D's late slope stays negative (-0.14, -0.09).
   My expectation of over 1,000 genes was wrong even for the null; the real residual concentration is in-degree hubs.
5. Depth: among genes with dips, the median stall time t* is 5-7 steps (M3D) and 14-39 (yeast) at widths 0.5-2,
   against 7-10 in the planted controls; it moves with width (yeast 78 at width 4-8). Datasets differ, but the
   statistic covers about 5% of genes and is width-dependent, so it does not yet give a per-dataset depth rule.
