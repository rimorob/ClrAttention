#!/usr/bin/env Rscript
# Pilot 2 tables from the replicate caches: results/dial_pilots/pilot2_replicates.csv and pilot2_intervals.csv (5th-95th percentile, width in octaves, kill rule per quantity and dataset).
suppressPackageStartupMessages(source("analysis/dial_pilots/dp_lib.R"))
rows <- list(); ints <- list()
for (ds in c("m3d", "ecomac")) {
  fs <- file.path(DP$cache, sprintf("p2_%s_b%02d.csv", ds, 0:DP$B)); stopifnot(all(file.exists(fs)))
  d <- do.call(rbind, lapply(fs, utils::read.csv)); rows[[ds]] <- d; u <- d[d$b == 0, ]; r <- d[d$b > 0, ]; stopifnot(nrow(r) == DP$B)
  for (q in c("eff1", "t2")) { x <- r[[q]]; xs <- x[is.finite(x)]; qq <- stats::quantile(xs, c(0.05, 0.5, 0.95), type = 7, names = FALSE)
    ints[[length(ints) + 1L]] <- data.frame(dataset = ds, quantity = if (q == "eff1") "(a) mean effective partners per gene at unit temperature" else "(b) walk depth t2 of the registered edge rule",
      unresampled = u[[q]], stored_gate_value = if (q == "eff1") utils::read.csv("results/global_temp_ladder/effective_partners.csv")$eff_mean[utils::read.csv("results/global_temp_ladder/effective_partners.csv")$dataset == ds & utils::read.csv("results/global_temp_ladder/effective_partners.csv")$op == "T+0.00"] else wl_read_t2(ds)$t2,
      replicates = DP$B, replicates_used = length(xs), replicates_without_depth_rule = sum(!is.finite(x)), q05 = qq[1], median = qq[2], q95 = qq[3], width_octaves = log2(qq[3] / qq[1]), min = min(xs), max = max(xs),
      fail_over_2_octaves = log2(qq[3] / qq[1]) > 2, stringsAsFactors = FALSE) } }
iv <- do.call(rbind, ints); dp_wcsv(iv, file.path(DP$out, "pilot2_intervals.csv")); dp_wcsv(do.call(rbind, rows), file.path(DP$out, "pilot2_replicates.csv")); print(iv, digits = 5, row.names = FALSE)
