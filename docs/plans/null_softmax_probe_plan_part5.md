# Null-calibrated softmax probe, part 5: residualising each gene on the top K eigengenes. Exploratory, descriptive, truth-free

Written before any number of part 5 exists. EXPLORATORY and DESCRIPTIVE. No truth file is read or scored; no walk, no read-out, no operator; no claim of better or worse. Datasets M3D and EcoMAC. Data loading, MI/CLR fits (`ad_fit`, bins = "hg", B-spline MI, row z-scores with the registered mean and sd, Stouffer sum, clipped), candidates (each gene's top-50 positive s, self excluded), permuted-null helpers (G0 exact gamma MLE on the pooled permuted row, Q-comb own-row quantile, comb second step, log tails floored at -1e4, plain softmax (a), effective partners = exp(entropy)) are as in parts 1 to 3 (`null_softmax_probe_plan.md`, `_plan_part2.md`, `_plan_part3.md`); code `analysis/null_softmax_probe/nsp5_run.R` (template `nsp3_run.R`). Part 4 files are not read or edited.

## Question

The independence null makes every pair significant (part 3: 92 percent on M3D and 99.9 percent on EcoMAC of an observed row's MI values lie above the 99th percentile of that gene's permuted row), because of shared global structure. Idea (PI): condition the global structure out by residualising every gene on the top K eigengenes of the gene-by-experiment matrix, then recompute MI, z, s and the permutation null on the residuals. Doubt (PI and lead): the top eigengenes are biology (growth rate, motility sigma28, stationary phase sigmaS), so modules end up being regulons and residualisation may remove the structure to be found. The probe answers this truth-free by measuring, as K grows, how far the null saturation falls and how much of the K = 0 candidate structure survives.

## Matrix and eigengenes

X = the registered expression matrix of the dataset exactly as the CLR pipeline uses it (`load_X` of part 3: M3D the registered `avg_E_coli_v4_Build_6_exps466probes4297.tab`; EcoMAC with constant rows dropped and ComBat by platform; constant rows dropped; no other transformation). Genes in rows, experiments in columns. Centring and scaling for the eigengenes: each gene (row) is centred on its mean over experiments; there is NO scaling of rows (the matrix is not standardised; genes with larger variance weigh more, as the registered matrix is on the registered scale). Eigengenes = the top K right singular vectors V_K (experiment space, N x K, orthonormal) of the row-centred matrix Xc = U D V^T (base `svd`). Residual of gene g: r_g = xc_g - V_K V_K^T xc_g. K in {0, 1, 2, 3, 5, 10, 20, 40}. K = 0: the matrix is X itself (not the centred copy), and its recomputed clipped Stouffer score, top-50 candidate sets and V2 temperature must reproduce the registered `clr_scores` (maximum absolute difference below 1e-9) and the stored V2 tau (gate; the run is flagged failed if not). The cumulative share of the total variance of Xc carried by the top K eigengenes (sum of D^2 over the first K divided by sum of D^2) is reported for every K. The K chosen by the BIC dimension rule of the earlier spectral pass: `results/spectral_pass` contains single-cell datasets only (HepG2, hESC, hHep, Jurkat, K562, RPE1); no E. coli result is stored there, so the BIC K is not marked and that part of the brief is skipped.

## Per K, per dataset

1. Residual matrix R_K (K = 0: X). Observed fit on R_K (`ad_fit`): MI matrix (same estimator and bin count as the registered code), the clipped Stouffer score s^K (= `clr_scores`; recomputed from the MI matrix with the registered z, mean over G entries with zeroed diagonal, sd with G - 1, checked against `clr_scores` to 1e-9), and the unclipped Stouffer score (reported: mean, sd, share > 2) from the unclipped row z, z_ij = (I_ij - mu_i)/sigma_i.
2. Permuted null: each residual gene's profile permuted independently across experiments (`ad_permute_genes(R_K, ED$seed + 7000 + p)`), 3 permutations p = 1..3 (seeds as part 3), each refitted; permuted MI rows of gene i pooled over the 3 permutations (3 (G - 1) values, diagonal excluded). No held-out split.

## Read-outs (all per dataset and K; CSV `summary_<ds>.csv`)

(a) SATURATION: for gene i, the share of its off-diagonal observed MI values (row i) that lie above the 99th percentile of its own pooled permuted row (empirical, R type 7 quantile of the 3 (G - 1) pooled values; nominal 0.01 for a row drawn from the null). Reported: the median over genes (the closing-rule number), the share of genes with saturation above 0.5, and (secondary) the median share above the 99th percentile of the fitted gamma G0 null.

(b) RETENTION: the top-50 positive-s candidate set of each gene at K compared with its set at K = 0: mean Jaccard index over genes that have a K = 0 candidate set (Jaccard 0 when the set at K is empty); and the Spearman correlation of s^K with s^0 over the K = 0 candidate pairs (about 215 thousand ordered pairs; s^K read at the same (i, j) positions).

(c) BREADTH: effective partners per gene = exp(entropy) of the full attention row over the K-specific candidates of the gene (plain softmax, conversion (a)), median and 10th, 50th, 90th percentile, for two references of parts 2 and 3: Q-comb (own-row quantile of the observed row, comb second step) and G0 (gamma fitted to the permuted row of the K-specific permuted data, tail of the observed value against it, comb second step; the G0 stou second step is also tabulated). G0-comb (a) is the closing-rule number.

(d) the fitted G0 shape (median, 10th and 90th percentile over genes) on the K-specific permuted data.

Also stored: genes with a candidate, V2 tau and V2 effective-partner summary at K (reference only).

## Closing rule (fixed here; the K grid and the thresholds are not tuned after any number is seen)

A K "works" if on BOTH datasets (i) saturation (median over genes of the share above the permuted 99th percentile) is below 0.5, AND (ii) retention (mean Jaccard of the top-50 candidate sets against K = 0) is at least 0.5, AND (iii) the G0-comb (a) median effective partners is at least 2. If no K works, the idea is recorded as closed on E. coli: modules cannot be separated from regulons by eigengene residualisation. If some K works the result is reported descriptively (which K, and the numbers), with no claim of accuracy, since no truth is read.

## Predictions (the lead's, written before any number)

Saturation falls steadily with K but stays above 0.5 until K >= 10 on at least one dataset; mean Jaccard vs K = 0 falls below 0.5 by K between 5 and 10 on at least one dataset; therefore no K works.

## Execution

`nsp5_run.R` (`--ds m3d|ecomac --perms 3 --threads 4 [--genes n --tag t] [--ks 0,1,2,...]`), `nsp5_figure.R` (one PNG per dataset: saturation, retention and breadth against K). Smoke on a random gene subset (seed AD$seed) in the foreground at nice -n 19 (smoke skips the K = 0 gate against stored files); the full run as one `clr-sched` job (`# mem`, `# cpus` at most 4; memory at least 2.5 times the measured whole-process-tree peak; atomic install via `jobs_pc/tmp_edit` then mv into `jobs_pc/sched`; commas in `# after:`). Outputs `results/null_softmax_probe/part5/`; note `docs/plans/null_softmax_probe_part5_results.md`. Results are not committed by this task; `docs/STATUS.md` is not edited.

## What part 5 does not do

No truth, no walk, no accuracy claim; no eigengene labelling (growth, sigma28, sigmaS are the earlier project controls, not re-derived here); the eigengenes are fitted on the same matrix whose residuals are scored (no held-out experiments); only 3 permutations per K (the 99th percentile of a pooled row rests on 3 (G - 1) values); no standardisation of genes before the SVD; no BIC K (not stored for E. coli); no K between grid points.
