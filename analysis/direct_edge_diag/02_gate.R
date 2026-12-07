#!/usr/bin/env Rscript
# Gate: the original direct-edge numbers (tf_aupr_ratio, tf_auroc_median; truths SC and all; all eight methods) are reproduced from the rebuilt matrices to 1e-9
# against docs/whitepapers/figures/scoreboard_data.csv (CLR, aCLR = "Attention", tcaCLR = "a3r", GENIE3, PIDC, GRNBoost2, |r|) and results/tcaclr2_scoreboard/cells_tcaclr2_all.csv (tcaCLR2).
# The median AUROC uses the original rule (at least 3 targets). Writes results/direct_edge_diag/gate_direct_edge.csv (or gate_direct_edge_FAILED.csv); exit status 1 on failure.
source("analysis/direct_edge_diag/lib.R"); source("analysis/scoreboard/sb_lib.R")
SBD <- utils::read.csv(TSB$sb_csv, stringsAsFactors = FALSE); T2D <- utils::read.csv(file.path(TSB$out, "cells_tcaclr2_all.csv"), stringsAsFactors = FALSE)
rows <- list()
for (ds in c("m3d", "ecomac")) { K <- load_cache(ds); G <- K$G
  for (tr in names(K$U)) { u <- K$U[[tr]]
    for (m in METH) { S <- K$S[[m]]
      for (mt in c("tf_aupr_ratio", "tf_auroc_median")) {
        mine <- if (mt == "tf_aupr_ratio") orig_ratio(S, u) else sb_per_tf_median_auroc(S, u, G)
        src <- if (m == "tcaCLR2") T2D else SBD
        st <- src$enrichment_over_random[src$dataset == ds & src$truth == tr & src$metric == mt & src$scope == "raw" & src$method == SBKEY[[m]]]
        rows[[length(rows) + 1L]] <- data.frame(dataset = ds, truth = tr, method = m, metric = mt, recomputed = mine, stored = if (length(st) == 1L) st else NA_real_, stringsAsFactors = FALSE) } } } }
g <- do.call(rbind, rows); g$abs_diff <- abs(g$recomputed - g$stored); g$pass <- is.finite(g$abs_diff) & g$abs_diff <= 1e-9
print(g[g$truth == "SC", ], digits = 6, row.names = FALSE)
cat(sprintf("\n%d checks, max abs diff %.3g, %d failing\n", nrow(g), max(g$abs_diff, na.rm = TRUE), sum(!g$pass)))
ff <- file.path("results/direct_edge_diag", if (all(g$pass)) "gate_direct_edge.csv" else "gate_direct_edge_FAILED.csv"); utils::write.csv(g, ff, row.names = FALSE)
if (!all(g$pass)) quit(status = 1)
