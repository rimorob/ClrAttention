#!/usr/bin/env Rscript
# Basin reliability probe, one dataset x arm (docs/plans/basin_reliability_probe_plan.md). TRUTH-FREE: no truth file is read.
#   Rscript analysis/basin_probe/bp_run.R --ds m3d|ecomac|k562|hepg2 --arm full|half|perm [--threads 4] [--tag ""]
suppressPackageStartupMessages(source("analysis/basin_probe/bp_lib.R"))
O <- gl_options(commandArgs(TRUE), list(ds = "", arm = "", threads = 4L, tag = "")); ds <- O$ds; arm <- O$arm; stopifnot(ds %in% BP$dss, arm %in% c("full", "half", "perm"))
dir.create(BP$cache, recursive = TRUE, showWarnings = FALSE); say <- gl_say(file.path(BP$out, sprintf("run_%s_%s%s.log", ds, arm, O$tag))); T0 <- Sys.time()
X <- bp_matrix(ds); G <- nrow(X); genes <- rownames(X); say(sprintf("%s arm %s: %d genes x %d experiments, %d threads", ds, arm, G, ncol(X), O$threads))
fit_C <- function(M) { set.seed(BP$fit_seed); f <- ad_fit(M, O$threads); C <- f$clr_scores; f$release(); rm(f); invisible(gc(verbose = FALSE)); C }
cand <- function(C) { Tm <- gt_topmat(C, BP$cap); bb <- bp_b_all(Tm$sc); list(Tm = Tm, b = bb) }
summ <- function(bb, lab) say(sprintf("  %s: b present %d, fewer than 5 candidates %d, flat %d, no elbow %d; median b %.1f", lab, sum(bb[, "cause"] == 0), sum(bb[, "cause"] == 1), sum(bb[, "cause"] == 2), sum(bb[, "cause"] == 3), stats::median(bb[bb[, "cause"] == 0, "b"])))
f_out <- function(name) file.path(BP$out, sprintf("%s_%s%s", name, ds, O$tag))
if (arm == "full") {
  C <- fit_C(X); rm(X); say(sprintf("fit done, peak RSS %.2f GB", gl_vmhwm_gb()))
  K <- cand(C); Tm <- K$Tm; summ(K$b, "full")
  Tm50 <- list(idx = Tm$idx[, seq_len(BP$cap_att), drop = FALSE], sc = Tm$sc[, seq_len(BP$cap_att), drop = FALSE]); Tm50$rowmax <- Tm$rowmax
  chk <- gt_topmat(C, BP$cap_att); stopifnot(identical(chk$idx, Tm50$idx), identical(chk$sc, Tm50$sc)); rm(chk)
  rowmax <- Tm$rowmax; rowmax[!is.finite(rowmax)] <- NA_real_
  w <- gt_w(Tm50, 1); eff <- rep(NA_real_, G); has <- rowSums(w) > 0; eff[has] <- gt_effv(Tm50, 1); rm(w)
  Pu <- gt_make_P(Tm50, 1); say(sprintf("unit-temperature operator built, peak RSS %.2f GB", gl_vmhwm_gb())); pu <- bp_pi(Pu); rm(Pu); invisible(gc(verbose = FALSE))
  say(sprintf("pi unit: %d squarings (2^k steps), final change %.2e, residual %.2e, converged %s, %d genes at or below %.0e", pu$iters, pu$change, pu$residual, pu$converged, pu$n_below_floor, BP$pi_floor))
  Pl <- gl_make_P(C, 10, BP$cap_att); rm(C); invisible(gc(verbose = FALSE)); pl <- bp_pi(Pl); rm(Pl)
  say(sprintf("pi local: %d squarings (2^k steps), final change %.2e, residual %.2e, converged %s, %d genes at or below %.0e", pl$iters, pl$change, pl$residual, pl$converged, pl$n_below_floor, BP$pi_floor))
  bp_wcsv(data.frame(gene = genes, b = K$b[, "b"], n_cand = K$b[, "n_cand"], cause = bp_cause(K$b[, "cause"]), rowmax = rowmax, eff_unit = eff, pi_unit = pu$pi, pi_local = pl$pi), paste0(f_out("b_full"), ".csv"))
  bp_wcsv(data.frame(dataset = ds, op = c("unit", "local"), iters = c(pu$iters, pl$iters), final_change = c(pu$change, pl$change), residual = c(pu$residual, pl$residual), converged = c(pu$converged, pl$converged), n_at_or_below_floor = c(pu$n_below_floor, pl$n_below_floor), pi_sum = c(sum(pu$pi), sum(pl$pi))), paste0(f_out("pi_info"), ".csv"))
  saveRDS(Tm$sc, paste0(file.path(BP$cache, sprintf("sc200_%s%s", ds, O$tag)), ".rds"))
}
if (arm == "half") {
  h <- bp_halves(ds, X); say(sprintf("halves (seed %d): %d and %d experiments", BP$split_seed, sum(h == 1L), sum(h == 2L)))
  if (ds == "m3d") { lab <- dp_blocks(ds, X); say(sprintf("laboratories: %d; split across halves: %d", length(unique(lab)), sum(vapply(split(h, lab), function(v) length(unique(v)) > 1L, NA)))) }
  if (ds == "ecomac") { say("platform x half: "); print(table(dp_blocks(ds, X), h)) }
  bp_wcsv(data.frame(experiment = colnames(X), half = h), paste0(f_out("halves"), ".csv")); res <- list()
  for (k in 1:2) { C <- fit_C(X[, h == k, drop = FALSE]); K <- cand(C); rm(C); res[[k]] <- K$b; summ(K$b, sprintf("half %d", k)); say(sprintf("  peak RSS %.2f GB", gl_vmhwm_gb())) }
  bp_wcsv(data.frame(gene = genes, b_h1 = res[[1]][, "b"], n_cand_h1 = res[[1]][, "n_cand"], cause_h1 = bp_cause(res[[1]][, "cause"]), b_h2 = res[[2]][, "b"], n_cand_h2 = res[[2]][, "n_cand"], cause_h2 = bp_cause(res[[2]][, "cause"])), paste0(f_out("b_half"), ".csv"))
}
if (arm == "perm") {
  out <- data.frame(gene = genes)
  for (s in BP$perm_seeds) { C <- fit_C(ad_permute_genes(X, s)); K <- cand(C); summ(K$b, sprintf("permutation %d", s))
    saveRDS(bp_tail(C), paste0(file.path(BP$cache, sprintf("tail_%s_p%d%s", ds, s, O$tag)), ".rds")); rm(C); invisible(gc(verbose = FALSE))
    out[[sprintf("b_p%d", s)]] <- K$b[, "b"]; out[[sprintf("n_cand_p%d", s)]] <- K$b[, "n_cand"]; out[[sprintf("cause_p%d", s)]] <- bp_cause(K$b[, "cause"]); say(sprintf("  peak RSS %.2f GB", gl_vmhwm_gb())) }
  bp_wcsv(out, paste0(f_out("b_perm"), ".csv"))
}
r <- data.frame(dataset = ds, arm = arm, genes = G, wall_s = as.numeric(difftime(Sys.time(), T0, units = "secs")), peak_rss_gb = gl_vmhwm_gb(), threads = O$threads)
bp_wcsv(r, paste0(f_out(sprintf("run_%s", arm)), ".csv")); say(sprintf("done: %.0f s, peak RSS %.2f GB", r$wall_s, r$peak_rss_gb))
