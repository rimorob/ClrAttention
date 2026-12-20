#!/usr/bin/env Rscript
# Pilot 4 tables from the 20 compendium caches: pilot4_seed_table.csv (per n and seed) and pilot4_summary.csv (per n), rules as written in analysis/dial_pilots/sim_spec.md.
suppressPackageStartupMessages(source("analysis/dial_pilots/dp4_lib.R"))
fs <- sprintf("results/dial_pilots/cache/p4_n%d_s%02d.csv", rep(DP4$ns, each = length(DP4$seeds)), rep(DP4$seeds, 2L)); stopifnot(all(file.exists(fs)))
d <- do.call(rbind, lapply(fs, utils::read.csv));
best <- function(z) { z <- z[order(z$k), ]; z[which.max(z$aupr_over_base), ] }   # first maximum = lowest k on an exact tie
tab <- list()
for (n in DP4$ns) for (s in DP4$seeds) { z <- d[d$n == n & d$seed == s, ]; r <- data.frame(n = n, seed = s)
  for (ro in c("star", "comembership", "clique", "module")) { zz <- z[z$readout == ro, ]; L <- zz[grepl("^T", zz$op), ]; L$k <- as.numeric(sub("^T", "", L$op)); b <- best(L); tag <- c(star = "direct_edge", comembership = "comembership", clique = "cliques", module = "modules")[[ro]]
    r[[paste0("best_log2_tau_", tag)]] <- b$k; r[[paste0("best_score_", tag)]] <- b$aupr_over_base; r[[paste0("unit_score_", tag)]] <- L$aupr_over_base[L$k == 0]
    r[[paste0("unit_over_best_", tag)]] <- L$aupr_over_base[L$k == 0] / b$aupr_over_base
    r[[paste0("CLR_over_best_", tag)]] <- zz$aupr_over_base[zz$op == "CLR"] / b$aupr_over_base; r[[paste0("local_over_best_", tag)]] <- zz$aupr_over_base[zz$op == "local"] / b$aupr_over_base }
  r$octaves_direct_below_comembership <- r$best_log2_tau_comembership - r$best_log2_tau_direct_edge
  r$separates_primary <- r$octaves_direct_below_comembership >= 1
  r$separates_strict <- (r$best_log2_tau_cliques - r$best_log2_tau_direct_edge >= 1) & (r$best_log2_tau_modules - r$best_log2_tau_direct_edge >= 1)
  r$unit_within_10pct_both <- r$unit_over_best_direct_edge >= 0.9 & r$unit_over_best_comembership >= 0.9; tab[[length(tab) + 1L]] <- r }
T <- do.call(rbind, tab); dp_wcsv(T, file.path(DP4$out, "pilot4_seed_table.csv"))
S <- do.call(rbind, lapply(DP4$ns, function(n) { z <- T[T$n == n, ]; data.frame(n = n, seeds = nrow(z), seeds_direct_edge_at_least_one_octave_below_comembership = sum(z$separates_primary), seeds_strict_reading = sum(z$separates_strict),
  median_best_log2_tau_direct_edge = median(z$best_log2_tau_direct_edge), median_best_log2_tau_comembership = median(z$best_log2_tau_comembership), median_best_log2_tau_cliques = median(z$best_log2_tau_cliques), median_best_log2_tau_modules = median(z$best_log2_tau_modules),
  seeds_unit_within_10pct_both = sum(z$unit_within_10pct_both), seeds_unit_within_10pct_direct_edge = sum(z$unit_over_best_direct_edge >= 0.9), seeds_unit_within_10pct_comembership = sum(z$unit_over_best_comembership >= 0.9),
  median_unit_over_best_direct_edge = median(z$unit_over_best_direct_edge), median_unit_over_best_comembership = median(z$unit_over_best_comembership), median_CLR_over_best_direct_edge = median(z$CLR_over_best_direct_edge),
  median_CLR_over_best_comembership = median(z$CLR_over_best_comembership), median_local_over_best_direct_edge = median(z$local_over_best_direct_edge), median_local_over_best_comembership = median(z$local_over_best_comembership),
  pass_primary = sum(z$separates_primary) >= 8, stringsAsFactors = FALSE) }))
S$fail_rule_both_n_needed <- !all(S$pass_primary); dp_wcsv(S, file.path(DP4$out, "pilot4_summary.csv")); print(t(S), digits = 4)
