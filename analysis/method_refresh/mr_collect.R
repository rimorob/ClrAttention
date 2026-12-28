#!/usr/bin/env Rscript
# Contrasts, the pre-set verdict on the tail width, effects against both CLR comparisons, and yeast co-membership without cytoplasmic ribosome pairs.
out <- "results/method_refresh"; dss <- c("m3d", "ecomac", "yeast", "kemmeren", "k562", "hepg2"); stopifnot(all(vapply(dss, function(d) all(read.csv(file.path(out, sprintf("gate_%s.csv", d)))$pass), NA)))
BT <- lapply(stats::setNames(dss, dss), function(d) readRDS(file.path(out, sprintf("boot_%s.rds", d))))
con <- list(c("tail width vs unit width (decides)", "tail_all", "unit_all")); for (r in c("clr_euclidean", "clr_stouffer_signed")) for (m in c("unit_all", "local_all", "tail_all")) con <- c(con, list(c(paste(m, "vs", r), m, r)))
con <- c(con, list(c("clr_stouffer_signed vs clr_euclidean", "clr_stouffer_signed", "clr_euclidean"), c("local_all vs unit_all", "local_all", "unit_all")))
met <- list(Q = c("tf", "co"), `TF-to-gene` = "tf", `co-membership` = "co"); rows <- list()
for (cn in con) for (m in names(met)) { lr <- function(d, type) Reduce(`+`, lapply(met[[m]], function(a) log(BT[[d]][[type]][[a]][cn[2], ] / BT[[d]][[type]][[a]][cn[3], ])))
  pt <- vapply(dss, function(d) { k <- c(tf = 1L, co = 2L)[met[[m]]]; sum(log(BT[[d]]$points[[cn[2]]][k] / BT[[d]]$points[[cn[3]]][k])) }, 0); R <- lapply(c(plain = "plain", cluster = "cluster"), function(type) sapply(dss, lr, type = type))
  for (d in c("mean of six", dss)) { ci <- lapply(R, function(x) unname(stats::quantile(if (d == "mean of six") rowMeans(x) else x[, d], c(0.025, 0.975)))); use <- ci[[which.max(vapply(ci, diff, 0))]]
    rows[[length(rows) + 1L]] <- data.frame(contrast = cn[1], metric = m, dataset = d, log_ratio = if (d == "mean of six") mean(pt) else pt[[d]], lo = use[1], hi = use[2]) } }
res <- do.call(rbind, rows); res$verdict <- ""; k <- which(res$dataset == "mean of six" & res$metric == "Q" & grepl("decides", res$contrast)); stopifnot(length(k) == 1L)
res$verdict[k] <- if (res$hi[k] < 0) "keep width 1 (tail width worse)" else if (res$lo[k] > log(0.9)) "adopt the tail width" else "keep width 1 (not resolved)"
utils::write.csv(res, file.path(out, "contrasts.csv"), row.names = FALSE); options(width = 200); print(res[res$metric == "Q" | grepl("decides", res$contrast), ], row.names = FALSE, digits = 3)
suppressPackageStartupMessages(source("analysis/direct_edge_defect/lib.R")); rb <- NULL
for (d in c("yeast", "kemmeren")) { CA <- readRDS(file.path(out, sprintf("cache_%s.rds", d))); co <- CA$co; g <- grep("ribosom", co$names, ignore.case = TRUE); cy <- g[!grepl("mitochond", co$names[g], ignore.case = TRUE)]
  if (!length(cy)) { n <- tabulate(co$Mp[co$sig_of_pos, ], nbins = co$K + 1L)[seq_len(co$K)]; cy <- order(n, decreasing = TRUE)[1:2] }   # as ap_ribosome_check.R
  drop <- co$pos_rows[apply(co$Mp, 1, function(r) any(r %in% cy))[co$sig_of_pos]]; for (a in CA$ids) { ap <- function(k) { y <- co$label[k]; wap(wap_prep(co$V[[a]][k], y = y), rep(1, length(y))) }
    rb <- rbind(rb, data.frame(dataset = d, method = a, co_membership = ap(seq_along(co$label)), without_ribosome = ap(setdiff(seq_along(co$label), drop)))) } }
utils::write.csv(rb, file.path(out, "yeast_without_ribosome.csv"), row.names = FALSE); print(rb, row.names = FALSE, digits = 4)
print(do.call(rbind, lapply(dss, function(d) read.csv(file.path(out, sprintf("effective_partners_%s.csv", d))))), row.names = FALSE, digits = 3)
