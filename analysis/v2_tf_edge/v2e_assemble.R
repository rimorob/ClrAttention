#!/usr/bin/env Rscript
# Assemble part A and part B tables (docs/plans/v2_tf_edge_test_plan.md + Amendment) into results/v2_tf_edge/{partA_table.csv, report_tables.txt}. Reads the per-dataset csv files only.
#   Rscript analysis/v2_tf_edge/v2e_assemble.R
OUT <- "results/v2_tf_edge"; rd <- function(f) { x <- Sys.glob(file.path(OUT, sprintf("%s_*.csv", f))); do.call(rbind, lapply(x, utils::read.csv, stringsAsFactors = FALSE)) }
AV <- rd("arm_values"); RR <- rd("ratios"); RB <- rd("robustness"); PB <- utils::read.csv(file.path(OUT, "partB_2007_universe.csv"), stringsAsFactors = FALSE)
key <- unique(AV[, c("dataset", "truth", "universe")]); f3 <- function(x) sprintf("%.3f", x)
A <- do.call(rbind, lapply(seq_len(nrow(key)), function(k) { s <- key[k, ]; av <- AV[AV$dataset == s$dataset & AV$truth == s$truth & AV$universe == s$universe, ]; g <- function(a, c) av[[c]][av$arm == a]
  rr <- function(r) RR[RR$dataset == s$dataset & RR$truth == s$truth & RR$universe == s$universe & RR$ratio == r, ]; vl <- rr("V2 / local"); vc <- rr("V2 / CLR")
  rb <- RB[RB$dataset == s$dataset & RB$truth == s$truth & RB$universe == s$universe, ]
  data.frame(s, n_tfs = av$n_tfs[1], n_pairs = av$n_pairs[1], n_pos = av$n_pos[1], CLR = g("CLR", "aupr_over_base"), tcaCLR_local = g("local", "aupr_over_base"), tcaCLR_V2 = g("V2", "aupr_over_base"),
    V2_over_local = vl$point, V2_over_local_q025 = vl$boot_q025, V2_over_local_q975 = vl$boot_q975, V2_over_CLR = vc$point, V2_over_CLR_q025 = vc$boot_q025, V2_over_CLR_q975 = vc$boot_q975,
    loto_V2_over_local_min = vl$loto_min, loto_V2_over_local_max = vl$loto_max, loto_share_below_1 = vl$loto_share_below_1,
    removed_tf = rb$removed_tf, V2_over_local_after_removal = rb$V2_over_local_after,
    auroc_CLR = g("CLR", "per_tf_median_auroc"), auroc_local = g("local", "per_tf_median_auroc"), auroc_V2 = g("V2", "per_tf_median_auroc"), n_tfs_auroc = g("V2", "n_tfs_auroc"), stringsAsFactors = FALSE) }))
ord <- order(A$universe != "primary", match(A$dataset, c("k562", "hepg2", "yeast", "kemmeren")), A$truth); A <- A[ord, ]; utils::write.csv(A, file.path(OUT, "partA_table.csv"), row.names = FALSE)
sink(file.path(OUT, "report_tables.txt"))
cat("PART A. TF-to-gene AUPR/base (average precision / positive rate; 1 = random). 95% TF-block bootstrap interval (1000 resamples, seed 1).\n")
for (un in c("primary", "broad")) { cat(sprintf("\n-- %s universe --\n", un)); x <- A[A$universe == un, ]
  print(data.frame(dataset = x$dataset, truth = x$truth, TFs = x$n_tfs, pairs = x$n_pairs, pos = x$n_pos, CLR = f3(x$CLR), tcaCLR_local = f3(x$tcaCLR_local), tcaCLR_V2 = f3(x$tcaCLR_V2),
    `V2/local [95%]` = sprintf("%s [%s, %s]", f3(x$V2_over_local), f3(x$V2_over_local_q025), f3(x$V2_over_local_q975)), `V2/CLR [95%]` = sprintf("%s [%s, %s]", f3(x$V2_over_CLR), f3(x$V2_over_CLR_q025), f3(x$V2_over_CLR_q975)),
    `removed TF -> V2/local` = sprintf("%s -> %s", x$removed_tf, f3(x$V2_over_local_after_removal)), `LOTO V2/local min-max` = sprintf("%s-%s", f3(x$loto_V2_over_local_min), f3(x$loto_V2_over_local_max)),
    `AUROC CLR/local/V2` = sprintf("%s/%s/%s (%d TFs)", f3(x$auroc_CLR), f3(x$auroc_local), f3(x$auroc_V2), x$n_tfs_auroc), check.names = FALSE), row.names = FALSE) }
cat("\nPART B. 2007-style universe (both genes with a known interaction in that truth); AUPR/base and precision at top k.\n")
PB$cell <- sprintf("%s | %s | %s | %s | %s", f3(PB$aupr_over_base), f3(PB$prec_top100), f3(PB$prec_top500), f3(PB$prec_top1000), f3(PB$aupr_over_base_full_universe_main))
print(PB[, c("dataset", "truth", "variant", "arm", "n_pairs", "n_pos", "cell")], row.names = FALSE); cat("cell = AUPR/base | precision top 100 | top 500 | top 1000 | AUPR/base on the full universe (main)\n")
sink(); cat(readLines(file.path(OUT, "report_tables.txt")), sep = "\n")
