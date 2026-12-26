# Sensitivity check chosen after seeing scores (docs/plans/all_partners_results.md): yeast co-membership with cytoplasmic ribosome pairs set aside.
suppressPackageStartupMessages(source("analysis/direct_edge_defect/lib.R"))
for (d in c("kemmeren", "yeast")) {
  CA <- readRDS(sprintf("results/all_partners/cache_%s.rds", d)); co <- CA$co
  g <- grep("ribosom", co$names, ignore.case = TRUE); cy <- g[!grepl("mitochond", co$names[g], ignore.case = TRUE)]
  if (!length(cy)) { sz <- apply(co$Mp, 2, identity); n <- tabulate(co$Mp[co$sig_of_pos, ], nbins = co$K + 1L)[seq_len(co$K)]; cy <- order(n, decreasing = TRUE)[1:2]; cat("largest groups by positive pairs:", paste(co$names[order(n, decreasing = TRUE)[1:3]], n[order(n, decreasing = TRUE)[1:3]], collapse = "; "), "\n") }
  cat("==", d, "groups set aside:", paste(co$names[cy], collapse = " | "), "\n")
  inrib <- apply(co$Mp, 1, function(r) any(r %in% cy))[co$sig_of_pos]
  drop <- co$pos_rows[inrib]; cat("share of positives set aside:", round(length(drop) / length(co$pos_rows), 3), "\n")
  for (a in c("local_top50", "local_all", "unit_top50", "unit_all_matched")) {
    ap <- function(k) { y <- co$label[k]; wap(wap_prep(co$V[[a]][k], y = y), rep(1, length(y))) }
    cat(sprintf("%-18s co-membership over base: all %.2f, without cytoplasmic ribosome %.2f\n", a, ap(seq_along(co$label)), ap(setdiff(seq_along(co$label), drop))))
  }
}
