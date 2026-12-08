#!/usr/bin/env Rscript
# E3 (docs/plans/direct_edge_defect_diagnostics_plan.md): recompute the per-TF tables of analysis/direct_edge_diag/03_diag.R (section 1: per_tf_<ds>_<truth>.csv, summary_size_class_<ds>.csv) with the per-TF rule
# "TF has at least 3 known targets" (tf_rows default now 3). Section 1 of 03_diag.R, copied line for line (only the size classes gain "3-4" and the pooled row is "all (>=3)", as in the patched 03_diag.R); output goes to
# results/direct_edge_defect/e3/direct_edge_diag/ so the old tables stay next to the new ones.   nice -n 19 Rscript analysis/direct_edge_defect/03_e3_per_tf_tables.R --matrix m3d|ecomac
source("analysis/direct_edge_diag/lib.R")
O <- tsb_args(list(matrix = "", out = "results/direct_edge_defect/e3/direct_edge_diag")); ds <- O$matrix; stopifnot(ds %in% c("m3d", "ecomac")); dir.create(O$out, recursive = TRUE, showWarnings = FALSE)
K <- load_cache(ds); G <- K$G; genes <- K$genes; S <- K$S
sizeclass <- function(n) cut(n, c(2, 4, 10, 30, 100, Inf), labels = c("3-4", "5-10", "11-30", "31-100", ">100")); summ <- list()
for (tr in names(K$U)) { u <- K$U[[tr]]
  pt <- lapply(FIVE, function(m) { x <- tf_rows(S[[m]], u, G); x$method <- m; x }); base <- pt[[1]][, c("tf_idx", "n_targets", "n_candidates", "base_rate")]
  wide <- cbind(tf = genes[base$tf_idx], base)
  for (k in seq_along(FIVE)) { x <- pt[[k]]; stopifnot(identical(x$tf_idx, base$tf_idx)); wide[[paste0("auroc_", FIVE[k])]] <- x$auroc; wide[[paste0("ap_", FIVE[k])]] <- x$ap; wide[[paste0("apratio_", FIVE[k])]] <- x$ap_ratio }
  wide <- wide[order(-wide$n_targets), ]; utils::write.csv(wide, file.path(O$out, sprintf("per_tf_%s_%s.csv", ds, tr)), row.names = FALSE)
  cls <- as.character(sizeclass(wide$n_targets))
  for (cl in c(levels(sizeclass(1)), "all (>=3)")) { sel <- if (cl == "all (>=3)") rep(TRUE, nrow(wide)) else cls == cl; if (!any(sel)) next
    for (m in FIVE) summ[[length(summ) + 1L]] <- data.frame(dataset = ds, truth = tr, size_class = cl, n_tfs = sum(sel), method = m,
      mean_ap_ratio = mean(wide[[paste0("apratio_", m)]][sel]), median_ap_ratio = stats::median(wide[[paste0("apratio_", m)]][sel]),
      mean_auroc = mean(wide[[paste0("auroc_", m)]][sel]), median_auroc = stats::median(wide[[paste0("auroc_", m)]][sel]),
      n_beat_clr_ap_ratio = if (m == "CLR") NA_integer_ else sum(wide[[paste0("apratio_", m)]][sel] > wide$apratio_CLR[sel]),
      n_beat_clr_auroc = if (m == "CLR") NA_integer_ else sum(wide[[paste0("auroc_", m)]][sel] > wide$auroc_CLR[sel]), stringsAsFactors = FALSE) }
  cat(sprintf("%s %s: %d TFs with at least 3 targets; median AUROC %s\n", ds, tr, nrow(wide), paste(sprintf("%s %.4f", FIVE, vapply(FIVE, function(m) stats::median(wide[[paste0("auroc_", m)]]), 0)), collapse = ", "))) }
utils::write.csv(do.call(rbind, summ), file.path(O$out, sprintf("summary_size_class_%s.csv", ds)), row.names = FALSE)
