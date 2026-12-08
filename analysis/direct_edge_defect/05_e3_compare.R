#!/usr/bin/env Rscript
# E3 read-out: old (per-TF rule: at least 5 targets) against new (at least 3 targets) values of every table that uses tf_rows. Writes results/direct_edge_defect/e3_old_vs_new.csv (long) and prints the headline.
O <- "results/direct_edge_defect"; E <- file.path(O, "e3"); rd <- function(...) utils::read.csv(file.path(...), stringsAsFactors = FALSE); rows <- list(); DS <- c("m3d", "ecomac")
add <- function(table, ds, truth, item, metric, old, new, n_old, n_new) rows[[length(rows) + 1L]] <<- data.frame(table = table, dataset = ds, truth = truth, item = item, metric = metric, old = old, new = new, n_tfs_old = n_old, n_tfs_new = n_new, stringsAsFactors = FALSE)
for (d in DS) { a <- rd("results/direct_edge_diag", sprintf("summary_size_class_%s.csv", d)); b <- rd(E, "direct_edge_diag", sprintf("summary_size_class_%s.csv", d))
  a <- a[a$size_class == "all (>=5)", ]; b <- b[b$size_class == "all (>=3)", ]
  for (tr in unique(a$truth)) for (m in unique(a$method)) for (mt in c("median_auroc", "mean_auroc", "median_ap_ratio", "n_beat_clr_auroc")) { x <- a[a$truth == tr & a$method == m, ]; y <- b[b$truth == tr & b$method == m, ]
    add("direct_edge_diag/summary_size_class", d, tr, m, mt, x[[mt]], y[[mt]], x$n_tfs, y$n_tfs) }
  a <- rd("results/recipe_ladder", sprintf("stage_metrics_%s.csv", d)); b <- rd(E, "recipe_ladder", sprintf("stage_metrics_%s.csv", d)); stopifnot(identical(paste(a$truth, a$stage), paste(b$truth, b$stage)))
  for (k in seq_len(nrow(a))) add("recipe_ladder/stage_metrics", d, a$truth[k], a$stage[k], "median_auroc", a$median_auroc[k], b$median_auroc[k], a$n_tfs_auroc[k], b$n_tfs_auroc[k])
  a <- rd("results/recipe_ladder", sprintf("variants_%s.csv", d)); b <- rd(E, "recipe_ladder", sprintf("variants_%s.csv", d)); stopifnot(identical(paste(a$truth, a$stage), paste(b$truth, b$stage)))
  for (k in seq_len(nrow(a))) add("recipe_ladder/variants", d, a$truth[k], a$stage[k], "median_auroc", a$median_auroc[k], b$median_auroc[k], a$n_tfs_auroc[k], b$n_tfs_auroc[k])
  a <- rd("results/hc_eig_scoring", sprintf("tf_per_tf_paired_%s.csv", d)); b <- rd(E, "hc_eig_scoring", sprintf("tf_per_tf_paired_%s.csv", d)); stopifnot(identical(paste(a$truth, a$arm), paste(b$truth, b$arm)))
  for (k in seq_len(nrow(a))) for (mt in c("median_auroc", "median_auroc_LOCAL", "median_ap_ratio_vs_LOCAL", "wins", "losses")) add("hc_eig_scoring/tf_per_tf_paired", d, a$truth[k], a$arm[k], mt, a[[mt]][k], b[[mt]][k], a$n_tfs[k], b$n_tfs[k]) }
X <- do.call(rbind, rows); X$abs_change <- X$new - X$old; utils::write.csv(X, file.path(O, "e3_old_vs_new.csv"), row.names = FALSE)
options(width = 250, digits = 4); h <- X[X$table == "direct_edge_diag/summary_size_class" & X$metric == "median_auroc" & X$item %in% c("CLR", "tcaCLR", "tcaCLR2", "GENIE3", "aCLR"), ]; print(h[, c("dataset", "truth", "item", "old", "new", "n_tfs_old", "n_tfs_new")], row.names = FALSE)
h <- X[X$table == "recipe_ladder/stage_metrics" & X$item %in% c("S2_CLR", "S5d_tcaCLR", "S6_tcaCLR2") & X$truth == "SC", ]; print(h[, c("dataset", "truth", "item", "old", "new", "n_tfs_old", "n_tfs_new")], row.names = FALSE)
h <- X[X$table == "hc_eig_scoring/tf_per_tf_paired" & X$metric %in% c("median_auroc", "median_auroc_LOCAL") & X$item %in% c("V2", "EIG"), ]; print(h[, c("dataset", "truth", "item", "metric", "old", "new", "n_tfs_old", "n_tfs_new")], row.names = FALSE)
cat(sprintf("\n%d old-vs-new cells; max |change| of any median AUROC %.4f; of any direct_edge_diag table cell %.4f\n", nrow(X), max(abs(X$abs_change[X$metric %in% c("median_auroc", "median_auroc_LOCAL")]), na.rm = TRUE), max(abs(X$abs_change[X$table == "direct_edge_diag/summary_size_class"]), na.rm = TRUE)))
