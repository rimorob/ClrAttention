#!/usr/bin/env Rscript
# Pilot 3 tables from the control caches: pilot3_null.csv (one row per dataset and control), pilot3_summary.csv (shares). Definitions: results/dial_pilots/log.md (written before any control).
suppressPackageStartupMessages(source("analysis/dial_pilots/dp_lib.R"))
per <- list(); sm <- list()
for (ds in c("m3d", "ecomac")) {
  fs <- file.path(DP$cache, sprintf("p3_%s_p%02d.csv", ds, seq_len(DP$perms_p3))); stopifnot(all(file.exists(fs))); d <- do.call(rbind, lapply(fs, utils::read.csv))
  stopifnot(all(abs(d$eigenvalue[d$rank == 1] - 1) < 1e-6))   # the trivial eigenvalue is 1 in every control
  l2 <- d$eigenvalue[d$rank == 2]; ctl <- d$control[d$rank == 2]; st <- utils::read.delim(wl_read_t2_path <- WLD[[ds]]$edge, stringsAsFactors = FALSE)
  r <- do.call(rbind, lapply(seq_along(ctl), function(k) { oth <- l2[-k]; ob <- d$eigenvalue[d$control == ctl[k] & d$rank >= 2]
    data.frame(dataset = ds, control = ctl[k], lambda2 = l2[k], n_nontrivial = length(ob), edge_max_others = max(oth), edge_mean_others = mean(oth), n_above_max = sum(ob > max(oth)), n_above_mean = sum(ob > mean(oth)),
      perm_p = (1 + sum(oth >= l2[k])) / (length(oth) + 1), n_above_registered_edge_max = sum(ob > st$edge_max), n_above_registered_edge_mean = sum(ob > st$edge), eff_partners_tau1 = d$eff1[d$control == ctl[k]][1], stringsAsFactors = FALSE) }))
  r$no_structure_primary <- r$n_above_max == 0L; per[[ds]] <- r
  sm[[ds]] <- data.frame(dataset = ds, controls = nrow(r), share_no_structure_primary = mean(r$no_structure_primary), share_no_structure_vs_mean_of_others = mean(r$n_above_mean == 0L), share_perm_p_gt_0.05 = mean(r$perm_p > 0.05),
    share_no_structure_vs_registered_edge_max = mean(r$n_above_registered_edge_max == 0L), share_no_structure_vs_registered_edge_mean = mean(r$n_above_registered_edge_mean == 0L), registered_edge_mean = st$edge, registered_edge_max = st$edge_max,
    lambda2_mean = mean(r$lambda2), lambda2_min = min(r$lambda2), lambda2_max = max(r$lambda2), mean_eff_partners_tau1 = mean(r$eff_partners_tau1), min_eff_partners_tau1 = min(r$eff_partners_tau1), max_eff_partners_tau1 = max(r$eff_partners_tau1),
    observed_eff_partners_tau1 = utils::read.csv("results/global_temp_ladder/effective_partners.csv")$eff_mean[utils::read.csv("results/global_temp_ladder/effective_partners.csv")$dataset == ds & utils::read.csv("results/global_temp_ladder/effective_partners.csv")$op == "T+0.00"],
    fail_primary_below_95pct = mean(r$no_structure_primary) < 0.95, stringsAsFactors = FALSE) }
dp_wcsv(do.call(rbind, per), file.path(DP$out, "pilot3_null.csv")); S <- do.call(rbind, sm); dp_wcsv(S, file.path(DP$out, "pilot3_summary.csv")); print(t(S), digits = 5)
