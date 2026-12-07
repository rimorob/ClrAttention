# Adaptive-width and eigengene-node arms: scoring plan (E. coli, exploratory)

Written before any number of this study exists. EXPLORATORY and DESCRIPTIVE: M3D and EcoMAC are one E. coli compendium and every truth is spent. No test-dataset (K562, yeast, HepG2, Kemmeren) and no B. subtilis data are read in this plan. Nothing is tuned: every constant below is fixed here. Code: `analysis/hc_eig_scoring/`; outputs: `results/hc_eig_scoring/`.

Common to all arms: registered MI/CLR fit (B-spline order 3, B from the registered rule), Stouffer-symmetrised clipped score s, candidates = each gene's top-50 positive s, lazy walk P = 0.5 I + 0.5 A, t = 9, second CLR on log P^9 over reachable pairs, same-operon pairs dropped neutrally. Reuse code from `analysis/null_softmax_probe/nsp4_run.R` (HC, Gaussian-tail p) and `analysis/global_temp_ladder/gt_lib.R` (V2, scoring).

## 1. Arms (rows of attention matrix A; a gene with no candidates attends to itself)

| Arm | Attention row of gene i |
|---|---|
| LOCAL | registered: softmax over candidates, per-gene temperature, 10 effective partners; genes with 10 or fewer candidates uniform |
| V2 | softmax, one global temperature, mean effective partners 10 (as in the ladder) |
| FLAT50 | uniform over all candidates (top-50 positive s) |
| HCU | uniform over the top min(k*_i, 50) partners, k*_i = higher-criticism count on the Gaussian upper-tail p of the row score (part 4 plan, H-G, alpha0 = 0.1); k* = 0 abstains (self-attention) |
| HCL | the HCU sets, weights 1 - lfdr_ij of the part 4 Efron arm E, normalised by their sum; sum below 1 abstains (self-attention) |
| EIG | see section 3 |

## 2. Metrics (primary)

On all three existing E. coli truths: pooled co-membership AUPR/base (same-operon pairs dropped neutrally), TF-to-gene edge AUPR/base (undirected, known regulator x every other gene), per-TF median AUROC. Operators CLR and tcaCLR2 are NOT re-run.

## 3. Eigengene arm (EIG)

Screen (truth-free). Matrix = the expression matrix the registered pipeline uses, genes centred. Top 40 eigengenes (SVD). For each, R^2 on its best single measured gene, and on the best 3 genes by forward selection, with the eigengene recomputed after removing the selected genes and matched to the original by maximum absolute correlation (match correlation reported). Drop the eigengene if single-gene R^2 >= 0.8 or 3-gene R^2 >= 0.9; the dropped eigengene's observable is already a gene node. Kept eigengenes become nodes. (Table of all 40 reported; none relabelled afterwards.)

Graph. Gene-eigengene MI by the registered B-spline estimator. For a gene row, the eigengene columns are standardised with that gene row's mean and sd over its gene partners (so they are comparable with gene scores), then Stouffer-combined with the eigengene row's z of that gene (eigengene row standardised over its G gene values), clipped at 0. Candidates per gene = top-50 positive over genes plus kept eigengenes; each eigengene node's candidates = its top-50 positive genes. Attention = LOCAL rule (10 effective partners). Walk t = 9 on genes plus eigengenes. Second CLR and read-out on the gene-gene block only (eigengene rows and columns removed after the walk).

## 4. Descriptive readouts (no tests, no selection)

1. Per-regulon (RegulonDB regulons with at least 5 genes after the operon filter): positives = pairs with both genes in R; negatives = pairs with exactly one gene in R; pairs that share another regulon or complex are dropped; AP/base per regulon per arm. Tables: all regulons; paired ratio against LOCAL (median, wins/losses); size bins 5-9, 10-29, 30-99, 100+.
2. TF influence, symmetric over ALL TFs: leave-one-TF-out distribution of TF-to-gene AUPR for every arm (not b1921 selectively); TF-block bootstrap (1000 resamples, seed 1) of the arm/LOCAL ratio; per-TF paired AP comparison against LOCAL; FliZ (b1921) share of the top 100 TF-edge pairs for every arm, next to its per-regulon rows.
3. Tertiles of the TF row's V2 effective partners: TF-to-gene AP/base per tertile and arm (P2 of the PI memo).
4. Pooled co-membership split into pairs involving a TF and pairs not (P3).
5. Effective partners per gene for each arm (median, 10th/90th percentile).

## 5. Predictions (stated now)

1. HCU is within 10% of FLAT50 on pooled and TF-edge AUPR (adaptive width adds little over a flat top-50).
2. HCL is within 5% of HCU.
3. FLAT50 and the HC arms cut FliZ's share of the top-100 TF edges on M3D from 0.52 to below 0.30, and raise TF-to-gene AUPR over LOCAL on both compendia.
4. FLAT50 pooled co-membership is at least 0.9 x LOCAL on both compendia.
5. Per-regulon: FLAT50 against LOCAL has median paired ratio below 1 for regulons of 5-9 genes, and at or above 1 for 30 genes or more.
6. At most 3 of the 40 eigengenes are dropped by the screen; EIG is within 5% of LOCAL on pooled co-membership.

## 6. Carry rule (decided now, applied by reading, not tuned)

An arm among HCU, HCL, EIG is carried to the test datasets only if, on both M3D and EcoMAC, it is at least 0.95 x the better of LOCAL and V2 on pooled co-membership AUPR/base and on TF-to-gene AUPR/base, and it beats FLAT50 on at least one of those two metrics on both compendia. At most two arms are frozen, in a written plan committed before any test dataset is scored. FLAT50 is a control and is not carried as a new method.

## 7. Not done

No interval or test is reported from these truths. No test dataset. The Efron implementation is the project's own (locfdr is not installed). The eigengene screen uses one SVD and one forward-selection path.
