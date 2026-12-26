#!/usr/bin/env Rscript
# Contrasts and the pre-set verdicts of docs/plans/all_partners_plan.md from the bootstrap files of analysis/signed_z/sz_boot.R.
out <- "results/all_partners"; dss <- c("m3d", "ecomac", "yeast", "kemmeren", "k562", "hepg2")
BT <- lapply(stats::setNames(dss, dss), function(d) readRDS(file.path(out, sprintf("boot_%s.rds", d))))
con <- list(c("unit family (decides)", "unit_all_matched", "unit_top50"), c("unit width 1 (descriptive)", "unit_all", "unit_top50"), c("local family (decides)", "local_all", "local_top50"))
metrics <- list(Q = c("tf", "co"), `TF-to-gene` = "tf", `co-membership` = "co"); rows <- list()
for (cn in con) for (m in names(metrics)) {
  lr <- function(d, type) Reduce(`+`, lapply(metrics[[m]], function(a) log(BT[[d]][[type]][[a]][cn[2], ] / BT[[d]][[type]][[a]][cn[3], ])))
  pt <- vapply(dss, function(d) { k <- c(tf = 1L, co = 2L)[metrics[[m]]]; sum(log(BT[[d]]$points[[cn[2]]][k] / BT[[d]]$points[[cn[3]]][k])) }, 0)
  R <- lapply(c(plain = "plain", cluster = "cluster"), function(type) sapply(dss, lr, type = type))
  for (d in c("mean of six", dss)) {
    ci <- lapply(R, function(x) unname(stats::quantile(if (d == "mean of six") rowMeans(x) else x[, d], c(0.025, 0.975))))
    use <- ci[[which.max(vapply(ci, diff, 0))]]
    rows[[length(rows) + 1L]] <- data.frame(contrast = cn[1], metric = m, dataset = d, log_ratio = if (d == "mean of six") mean(pt) else pt[[d]], lo = use[1], hi = use[2],
      lo_plain = ci$plain[1], hi_plain = ci$plain[2], lo_cluster = ci$cluster[1], hi_cluster = ci$cluster[2])
  }
}
res <- do.call(rbind, rows)
res$verdict <- ""; k <- which(res$dataset == "mean of six" & res$metric == "Q" & grepl("decides", res$contrast))
res$verdict[k] <- ifelse(res$lo[k] > -0.05, "remove the limit (shown no worse)", ifelse(res$hi[k] < 0 & res$log_ratio[k] < -0.05, "keep the limit", "remove the limit (not resolved; not shown no worse)"))
utils::write.csv(res, file.path(out, "contrasts.csv"), row.names = FALSE)
print(res[res$metric == "Q", c("contrast", "dataset", "log_ratio", "lo", "hi", "verdict")], row.names = FALSE, digits = 3)
