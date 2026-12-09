# V2 as the candidate method for TF-to-gene edges: test on non-E. coli data, plus the 2007-style E. coli universe

Written before any number of this study exists. PI decision (8 Dec): TF-to-gene edges are the most important application, so V2 (tcaCLR with one global temperature, chosen so the mean effective partners per gene is 10; cap 50; t = 9) is the candidate method for that task. V2's rule was chosen after seeing the E. coli direct-edge results, so E. coli cannot test it. B. subtilis stays in reserve. Code `analysis/v2_tf_edge/`, outputs `results/v2_tf_edge/`.

## Part A. Test on non-E. coli datasets (pre-specified)
Datasets and truths: only TF-to-gene truths already present locally (no download). Human (K562 and HepG2 Perturb-seq data): DoRothEA A-B, DoRothEA A-C, CollecTRI (`data/human_truth`). Yeast and Kemmeren: a yeast TF-to-gene truth if one is present locally (for example a DREAM5 network 4 gold standard or YEASTRACT under `data/dream5` or `data/yeast`); if none is present, yeast is skipped and the report says so. ChIP-Atlas binding data are NOT used here.
Metric: TF-to-gene AUPR/base, undirected, every known regulator x every other measured gene, as for E. coli. No operon filter (no operon map outside E. coli). Per-TF median AUROC over TFs with at least 3 known targets.
Methods: CLR, tcaCLR local, tcaCLR V2 (V2 tau solved per dataset by the fixed rule, as in the global-temperature ladder; reuse its stored operators where they exist).
Primary test (H1): K562, DoRothEA A-B: log(V2 / local) of TF-to-gene AUPR/base > 0, with a 95% TF-block bootstrap interval (1000 resamples, seed 1) whose lower bound is above 0, AND the ratio stays above 1 after removing the single TF with the largest share of either method's top 100 edges (robustness condition written now; reported, not a second test).
Replication: HepG2, DoRothEA A-B, same reading. Secondary (descriptive): CollecTRI and DoRothEA A-C on both, yeast if available, V2 / CLR ratios, per-TF AUROC, leave-one-TF-out over ALL TFs.
Reading: V2 is supported as the TF-to-gene method if H1 passes and the HepG2 ratio point estimate is above 1. If H1 fails, V2 stays an E. coli finding.
Prediction: V2 / local above 1 on K562 DoRothEA A-B with the interval excluding 1 (moderate confidence); smaller gain than on E. coli.

## Part B. 2007-style universe on E. coli (descriptive)
Faith et al. 2007 counted precision only over predicted edges between genes with known RegulonDB connectivity. Re-score CLR, local, V2 and symmetrised-log on M3D and EcoMAC, both RegulonDB truths, restricted to pairs whose two genes both appear in at least one RegulonDB TF-to-gene interaction; with and without same-operon TF-target pairs dropped neutrally. Reuse the cached scores. AUPR/base and precision at the top 100, 500, 1000.

## Amendment (8 Dec, before any number was read by the lead)
PI rule, now made explicit: genes with no known edge in the truth are dropped from the evaluation universe, because sensitivity and specificity cannot be computed for them (the assumption that the truth is complete patently fails for genes it says nothing about). This matches Faith et al. 2007 (precision counted only over edges between genes with known connectivity). Therefore, in part A, the PRIMARY universe for H1, the HepG2 replication and all secondary rows is: known regulators x genes that have at least one known edge in that truth (as regulator or target). The broad universe (every known regulator x every measured gene) is reported alongside as a sensitivity. The readings and the robustness condition are unchanged, applied to the primary universe.

## Not done
No B. subtilis. No new truth downloaded. Human truths were used before for co-membership, never for V2 versus local TF-to-gene edges.
