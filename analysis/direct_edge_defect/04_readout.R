#!/usr/bin/env Rscript
# Read-out of D1, D2, E1, E2 (docs/plans/direct_edge_defect_diagnostics_plan.md) with the reading rules of the plan applied literally; writes results/direct_edge_defect/readout.txt (all numbers printed there).
#   Rscript analysis/direct_edge_defect/04_readout.R
O <- "results/direct_edge_defect"; rd <- function(f, ds) do.call(rbind, lapply(ds, function(d) utils::read.csv(file.path(O, sprintf("%s_%s.csv", f, d)), stringsAsFactors = FALSE))); DS <- c("m3d", "ecomac")
sink(file.path(O, "readout.txt"), split = TRUE); options(width = 250, digits = 4)
R <- rd("d1_ratios", DS); AV <- rd("d1_arm_values", DS); g <- rd("gate", DS)
cat("== GATE ==\n"); print(g[, c("dataset", "check", "recomputed", "expected", "pass")], row.names = FALSE, digits = 7)
cat("\n== D1: ratio local / CLR of TF-to-gene AUPR/base (point; TF-block bootstrap 1000 resamples: median, 2.5%, 97.5%, share below 1; leave-one-TF-out min, 5%, median, 95%, max, share below 1) ==\n")
cols <- c("dataset", "truth", "variant", "point", "boot_median", "boot_q025", "boot_q975", "boot_share_below_1", "loto_min", "loto_q05", "loto_median", "loto_q95", "loto_max", "loto_share_below_1", "n_loto")
print(R[R$ratio == "local / CLR", cols], row.names = FALSE)
cat("\n== D1 arm values (AUPR/base) ==\n"); print(reshape(AV[, c("dataset", "truth", "variant", "arm", "aupr_over_base")], idvar = c("dataset", "truth", "variant"), timevar = "arm", direction = "wide"), row.names = FALSE, digits = 4)
m <- R[R$ratio == "local / CLR" & R$variant == "main" & R$truth == "SC", ]; a <- m[m$dataset == "m3d", ]; b <- m[m$dataset == "ecomac", ]
covers <- a$boot_q025 <= 1 & a$boot_q975 >= 1; defect <- all(m$boot_share_below_1 >= 0.95)
cat(sprintf("\nD1 READING (strong/confirmed primary): M3D bootstrap interval [%.3f, %.3f] %s 1; share below 1: M3D %.3f, EcoMAC %.3f -> %s\n", a$boot_q025, a$boot_q975, if (covers) "covers" else "excludes", a$boot_share_below_1, b$boot_share_below_1,
  if (covers) "DESIGN TRADE-OFF OR EVALUATION ARTEFACT" else if (defect) "DEFECT" else "INCONCLUSIVE"))
s <- merge(AV[AV$variant == "main", ], AV[AV$variant == "same_operon_dropped", ], by = c("dataset", "truth", "arm"), suffixes = c("_main", "_drop")); s$rel_change <- s$aupr_over_base_drop / s$aupr_over_base_main - 1
rs <- merge(R[R$variant == "main", ], R[R$variant == "same_operon_dropped", ], by = c("dataset", "truth", "ratio"), suffixes = c("_main", "_drop")); rs$rel_change_ratio <- rs$point_drop / rs$point_main - 1
cat("\n== D1 sensitivity: relative change of every AUPR/base and of every ratio when same-operon pairs are dropped ==\n"); print(s[, c("dataset", "truth", "arm", "aupr_over_base_main", "aupr_over_base_drop", "rel_change")], row.names = FALSE)
print(rs[, c("dataset", "truth", "ratio", "point_main", "point_drop", "rel_change_ratio")], row.names = FALSE)
cat(sprintf("max |relative change| of a local/CLR ratio: %.3f; of any ratio %.3f; of any arm value %.3f -> prediction (below 10%%) %s\n", max(abs(rs$rel_change_ratio[rs$ratio == "local / CLR"])), max(abs(rs$rel_change_ratio)), max(abs(s$rel_change)), if (max(abs(rs$rel_change_ratio[rs$ratio == "local / CLR"])) < 0.1) "HELD" else "FAILED"))
cat("\n== E1: S5x (row z of the symmetrised log, Stouffer) ==\n"); print(R[R$ratio %in% c("S5x / CLR", "S5x / local") & R$variant == "main", c("dataset", "truth", "ratio", "point", "boot_median", "boot_q025", "boot_q975", "boot_share_below_1")], row.names = FALSE)
cat("\n== V2 / CLR (descriptive) ==\n"); print(R[R$ratio == "V2 / CLR" & R$variant == "main", cols[1:9]], row.names = FALSE)
cors <- rd("d2_correlations", DS); nm <- rd("d2_named", DS); rg <- rd("d2_regulons", DS)
cat("\n== D2 correlations (Spearman across genes) ==\n"); print(cors, row.names = FALSE)
cat("\n== D2 named regulons ==\n"); print(nm, row.names = FALSE); print(rg[rg$named_in_advance, ], row.names = FALSE)
for (d in DS) { c1 <- cors[cors$dataset == d, ]; n1 <- nm[nm$dataset == d & nm$regulon_set == "SC", ]
  sup <- c1$spearman_iso_maxlocal >= 0.5 && c1$spearman_iso_maxlocal > c1$spearman_iso_maxclr && n1$median_percentile_union >= 0.9; ref <- c1$spearman_iso_maxclr > c1$spearman_iso_maxlocal
  cat(sprintf("D2 READING %s: Spearman(isolation, max local) %.3f, (isolation, max CLR) %.3f; median isolation percentile of FlhDC+FliA genes (strong/confirmed regulon set) %.3f -> %s\n", d, c1$spearman_iso_maxlocal, c1$spearman_iso_maxclr, n1$median_percentile_union,
    if (sup) "EXPLANATION SUPPORTED" else if (ref) "REFUTED (max local tracks max CLR better than isolation)" else "INCONCLUSIVE")) }
cat("\n== E2 ==\n"); print(rd("e2_depth", DS), row.names = FALSE); e2 <- rd("e2_scores", DS); print(e2[e2$scope == "raw" & e2$metric %in% c("tf_aupr_ratio", "pooled_aupr_over_base", "tf_auroc_median"), c("dataset", "depth", "role", "truth", "metric", "value", "stored_RE_value")], row.names = FALSE, digits = 6)
sink()
