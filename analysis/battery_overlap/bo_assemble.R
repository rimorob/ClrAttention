#!/usr/bin/env Rscript
# Regulator overlap (docs/plans/heldout_battery_overlap_addendum.md): standard errors of the plain and the cluster block bootstrap on the six spent datasets, their ratio,
# the comparison with the ratios predicted by each effective-N measure, the re-reading of the bridging-check tests with the cluster standard error, and the scenario table
# (effective N of the planned datasets) that bo_power.R reads.  Rule for the effective N carried into the power scenarios (fixed before the bootstrap was run):
#   the measure whose predicted ratio has the smallest mean absolute log error against the measured ratio over the six spent datasets and the two contrasts.
# Run: nice -n 19 Rscript analysis/battery_overlap/bo_assemble.R
root <- "/home/boris/Projects/ClrAttention"; out <- file.path(root, "results/battery_overlap"); setwd(root)
load(file.path(root, "results/battery_power/inputs.RData"))     # pts (spent estimates, plain bootstrap sd), prof_var, reml, dtype, dsets, full_n
ov <- read.csv(file.path(out, "overlap_summary.csv"), check.names = FALSE)
MEAS <- c(design_effect = "N_design_effect", design_effect_chance_corrected = "N_design_effect_chance_corrected", eigenvalue = "N_eigenvalue", cluster_J0.25 = "N_cluster_J0.25", cluster_J0.10 = "N_cluster_J0.10", cluster_J0.50 = "N_cluster_J0.50",
          cluster_size_weighted_J0.25 = "N_cluster_size_weighted_J0.25")   # last one added after the first look (disclosed); not eligible for the selection rule
lab <- c(A1 = "unit temperature, sign kept", A5 = "local attention + symmetrised-log")
sdl <- function(x) sd(x)
rows <- list(); axr <- list()
for (d in dsets) {
  R <- readRDS(file.path(out, sprintf("boot_%s.rds", d))); lg <- function(M, a) log(M[a, ])
  contr <- function(tfM, coM, a, b, n) { n <- min(n, ncol(tfM), ncol(coM)); (lg(tfM, a) - lg(tfM, b))[seq_len(n)] + (lg(coM, a) - lg(coM, b))[seq_len(n)] }
  pt <- function(a, b) sum(log(R$points[[a]][1:2])) - sum(log(R$points[[b]][1:2]))
  ovt <- ov[ov$truth == d & grepl("^regulators", ov$axis), ]; ovc <- ov[ov$truth == d & grepl("^groups", ov$axis), ]
  for (cn_ in list(c("A1", "A3"), c("A5", "A3"), c("A1", "A5"))) {
    a <- cn_[1]; b <- cn_[2]
    ax <- function(M, a, b) lg(M, a) - lg(M, b)
    sd_tf_p <- sdl(ax(R$tf_plain, a, b)); sd_co_p <- sdl(ax(R$co_plain, a, b)); sd_p <- sdl(contr(R$tf_plain, R$co_plain, a, b, 1e9))
    r <- data.frame(dataset = d, type = dtype[[d]], contrast = sprintf("%s vs %s", a, b), point = pt(a, b), B = R$B, se_plain = sd_p, se_plain_tf_axis = sd_tf_p, se_plain_group_axis = sd_co_p)
    for (nm in names(R$tf_cluster)) {
      tfc <- R$tf_cluster[[nm]]; coc <- R$co_cluster[[nm]]
      s_tf <- sdl(ax(tfc, a, b)); s_co <- sdl(ax(coc, a, b)); s_both <- sdl(contr(tfc, coc, a, b, 1e9))
      s_tfonly <- sqrt(s_tf^2 + sd_co_p^2); s_coonly <- sqrt(sd_tf_p^2 + s_co^2)
      r[[paste0("se_cluster_", nm)]] <- s_both; r[[paste0("ratio_", nm)]] <- s_both / sd_p
      r[[paste0("ratio_regulator_axis_only_", nm)]] <- s_tfonly / sd_p; r[[paste0("ratio_group_axis_only_", nm)]] <- s_coonly / sd_p
      r[[paste0("ratio_tf_axis_", nm)]] <- s_tf / sd_tf_p; r[[paste0("ratio_group_axis_", nm)]] <- s_co / sd_co_p }
    r$ratio_mc_rel_error <- sqrt(1 / (2 * (R$B - 1)) + 1 / (2 * (R$B - 1)))
    # predicted combined ratio from each effective-N measure: variance of the contrast = v_tf x (N / N_eff) + v_co x (K / K_eff)
    for (m in names(MEAS)) r[[paste0("pred_", m)]] <- sqrt((sd_tf_p^2 * ovt$N / ovt[[MEAS[[m]]]] + sd_co_p^2 * ovc$N / ovc[[MEAS[[m]]]]) / (sd_tf_p^2 + sd_co_p^2))
    # one-sided z for the contrast (point / se) and the percentile p of the bootstrap distribution about the point
    r$z_plain <- r$point / r$se_plain; r$z_cluster <- r$point / r$se_cluster_primary; r$p_plain <- pnorm(-r$z_plain); r$p_cluster <- pnorm(-r$z_cluster)
    rows[[length(rows) + 1]] <- r }
}
T <- do.call(rbind, rows); write.csv(T, file.path(out, "bootstrap_se_plain_vs_cluster.csv"), row.names = FALSE)
## ---- summary: measured ratio by type and overall; error of each predictor ---------------------------------------------------------------------------------------------
pri <- T[T$contrast %in% c("A1 vs A3", "A5 vs A3"), ]
sm <- do.call(rbind, lapply(c("all six", "growth/deletion", "pseudobulk"), function(ty) { x <- if (ty == "all six") pri else pri[pri$type == ty, ]
  data.frame(set = ty, n_rows = nrow(x), ratio_median = median(x$ratio_primary), ratio_min = min(x$ratio_primary), ratio_max = max(x$ratio_primary),
    ratio_unit_temperature_median = median(x$ratio_primary[x$contrast == "A1 vs A3"]), ratio_local_symlog_median = median(x$ratio_primary[x$contrast == "A5 vs A3"]),
    ratio_loose_median = median(x$ratio_loose), ratio_strict_median = median(x$ratio_strict),
    ratio_regulator_axis_only_median = median(x$ratio_regulator_axis_only_primary), ratio_group_axis_only_median = median(x$ratio_group_axis_only_primary)) }))
write.csv(sm, file.path(out, "ratio_summary.csv"), row.names = FALSE)
err <- data.frame(measure = names(MEAS), mean_abs_log_error = sapply(names(MEAS), function(m) mean(abs(log(pri[[paste0("pred_", m)]] / pri$ratio_primary)))),
  mean_signed_log_error = sapply(names(MEAS), function(m) mean(log(pri[[paste0("pred_", m)]] / pri$ratio_primary))),
  correlation_with_measured = sapply(names(MEAS), function(m) cor(pri[[paste0("pred_", m)]], pri$ratio_primary)))
err$eligible_for_selection <- err$measure != "cluster_size_weighted_J0.25"; err <- err[order(err$mean_abs_log_error), ]; write.csv(err, file.path(out, "predictor_error.csv"), row.names = FALSE)
best <- err$measure[err$eligible_for_selection][1]
## ---- bridging-check conclusions with the cluster standard error ---------------------------------------------------------------------------------------------------------
br <- T[, c("dataset", "contrast", "point", "se_plain", "se_cluster_primary", "ratio_primary", "z_plain", "z_cluster", "p_plain", "p_cluster")]
write.csv(br, file.path(out, "bridging_tests_plain_vs_cluster.csv"), row.names = FALSE)
## ---- between-dataset spread with the cluster standard error --------------------------------------------------------------------------------------------------------------
vprof <- sapply(1:2, function(j) sapply(dsets, function(d) prof_var(d, j, full_n[[d]])))
tau <- do.call(rbind, lapply(1:2, function(j) { y <- if (j == 1) pts$y1 else pts$y5; cn_ <- if (j == 1) "A1 vs A3" else "A5 vs A3"
  vb <- (if (j == 1) pts$sd_boot1 else pts$sd_boot5)^2; vc <- sapply(dsets, function(d) T$se_cluster_primary[T$dataset == d & T$contrast == cn_])^2
  tp <- as.numeric(pts$type == "pseudobulk")
  data.frame(contrast = cn[j], tau_plain_plus_profile = sqrt(reml(y, vb + vprof[, j])), tau_cluster_plus_profile = sqrt(reml(y, vc + vprof[, j])),
    tau_plain_only = sqrt(reml(y, vb)), tau_cluster_only = sqrt(reml(y, vc)), check_plain_se_equals_stored_max_rel_diff = max(abs(T$se_plain[T$contrast == cn_][match(dsets, T$dataset[T$contrast == cn_])] / sqrt(vb) - 1))) }))
write.csv(tau, file.path(out, "tau_with_cluster_se.csv"), row.names = FALSE)
## ---- scenario table for the power run ------------------------------------------------------------------------------------------------------------------------------
oa <- ov[grepl("^Arabidopsis DAP-seq, primary", ov$truth), ]
neff_ath <- c(oa[[MEAS[[best]]]], families = 43, sapply(names(MEAS), function(m) oa[[MEAS[[m]]]]))
cat("best predictor:", best, "\n"); print(err); print(sm); print(tau); print(round(T[T$contrast %in% c("A1 vs A3", "A5 vs A3"), c("dataset", "contrast", "se_plain", "se_cluster_primary", "ratio_primary", "ratio_regulator_axis_only_primary", "pred_design_effect", "pred_eigenvalue", "pred_cluster_J0.25")][, -(1:2)], 3), row.names = FALSE)
saveRDS(list(best = best, err = err, summary = sm, neff_ath = neff_ath, T = T), file.path(out, "scenario_inputs.rds"))
