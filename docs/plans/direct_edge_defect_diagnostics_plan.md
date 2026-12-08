# Is local tcaCLR's loss to CLR on direct TF-to-gene edges a defect? Diagnostics D1 and D2 (E. coli, exploratory)

Written before any number of this study exists. EXPLORATORY and DESCRIPTIVE: all truths spent; M3D and EcoMAC are one E. coli compendium. Cached scores: `results/direct_edge_diag/cache`. Code: `analysis/direct_edge_defect/`; outputs: `results/direct_edge_defect/`. No test dataset, no B. subtilis. No TF is removed selectively: every TF-influence reading is symmetric over all TFs.

Names: CLR = plain CLR (Stouffer, clipped); local tcaCLR = registered operator; V2 = one global temperature (mean 10 effective partners per gene), descriptive only. Truths: RegulonDB strong/confirmed and RegulonDB all-evidence. Metric: TF-to-gene AUPR/base (average precision over the positive rate), undirected, known regulator x every other gene.

## D1. Is the gap robust to which TFs are in the truth?
Quantity: ratio local/CLR of TF-to-gene AUPR/base, both truths, both compendia.
1. TF-block bootstrap: resample TFs with replacement (1000 resamples, seed 1), keep each TF's whole target block; report median ratio, 2.5th/97.5th percentiles and the share of resamples with ratio below 1.
2. Leave-one-TF-out over ALL TFs: distribution of the ratio (min, 5th, median, 95th, max), plus the share of leave-outs with ratio below 1.
3. Sensitivity (reported next to, never instead of, the main rows): same-operon TF-target pairs dropped neutrally from the edge truth (neither positive nor negative), for CLR, local, V2.
Reading, fixed now (strong/confirmed truth is the primary): **design trade-off or evaluation artefact** if the M3D bootstrap interval covers 1; **defect** if the ratio is below 1 in at least 95% of resamples on both compendia; otherwise **inconclusive**.

## D2. Does local's head reward isolated modules (explanation: second CLR ranks by isolation)?
Label-free part. For each gene i: isolation_i = share of its off-diagonal P^9 row mass lying on its own top-50 candidates (registered local operator). Spearman correlations across genes of isolation with (a) the gene's maximum local tcaCLR pair score and (b) its maximum CLR pair score.
Label part (descriptive): mean isolation per RegulonDB regulon (size at least 5); the FlhDC and FliA regulons are named in advance and their genes' isolation percentile (among all genes) is reported next to every other regulon, not singled out afterwards.
Reading, fixed now: **explanation supported** if Spearman(isolation, max local) >= 0.5, is larger than Spearman(isolation, max CLR), and the median isolation percentile of FlhDC plus FliA genes is >= 0.90. **Refuted** if the max-local score tracks the max-CLR score better than isolation (Spearman with max CLR larger than with isolation). Otherwise inconclusive.

## Predictions (stated now)
- D1: the M3D interval covers 1 (so "trade-off or artefact"); EcoMAC ratio above 1 in most resamples.
- D1 sensitivity: the operon drop changes any ratio by less than 10%.
- D2: Spearman(isolation, max local) between 0.3 and 0.6; flagellar genes above the 0.90 percentile.

## Housekeeping checks run in the same job (each reported, none tuned)
- E1. The symmetrised-log second CLR (recipe-ladder S5x: mean of log P^9 over the two directions, row z, Stouffer) on both compendia: TF-to-gene AUPR/base, same bootstrap as D1 against CLR and local. Exploratory, not a method proposal.
- E2. Re-solve the global temperature on each permuted matrix (mean 10 effective partners) in the V2 edge-depth rule (`gt_lib.R`, currently reuses the observed tau); report old and new edge depth and, if the depth changes, the V2 edge-rule scores.
- E3. Per-TF median AUROC rule fixed at "TF has at least 3 known targets" everywhere. Change `analysis/direct_edge_diag/lib.R` (currently 5), recompute every table that uses it, list old and new values, and correct the definition wherever documents state it.
