#!/usr/bin/env Rscript
# Pilot 2, one replicate: --ds m3d|ecomac --b 0..50 (b = 0: the unresampled matrix, the reuse gate) [--threads 2] [--tag _smoke] [--perms 10]
# Writes results/dial_pilots/cache/p2_<ds>_b<NN>.csv: eff1 (mean effective partners at tau = 1, quantity a), edge, t2 (quantity b), timings.
suppressPackageStartupMessages(source("analysis/dial_pilots/dp_lib.R"))
O <- gl_options(commandArgs(TRUE), list(ds = "", b = 0L, threads = 2L, perms = ED$perms, tag = "")); ds <- O$ds; b <- O$b
say <- gl_say(file.path(DP$cache, sprintf("p2_%s_b%02d%s.log", ds, b, O$tag))); T0 <- Sys.time()
X0 <- dp_matrix(ds); blocks <- dp_blocks(ds, X0); X <- if (b == 0L) X0 else X0[, dp_rep_cols(blocks, b), drop = FALSE]
say(sprintf("%s replicate %d: %d genes x %d experiments, %d distinct experiments, %d distinct blocks", ds, b, nrow(X), ncol(X), length(unique(colnames(X))) , length(unique(blocks[match(colnames(X), colnames(X0))]))))
t1 <- Sys.time(); f <- ad_fit(X, O$threads); C <- f$clr_scores; f$release(); rm(f); eff <- dp_eff1(C); rm(C); invisible(gc(verbose = FALSE))
say(sprintf("mean effective partners at tau = 1: %.8f (%.0f s)", eff, as.numeric(difftime(Sys.time(), t1, units = "secs"))))
t1 <- Sys.time(); e <- dp_edge(X, O$threads, O$perms, say)
r <- data.frame(dataset = ds, b = b, n_exp = ncol(X), eff1 = eff, edge = e$edge, edge_min = e$edge_min, edge_max = e$edge_max, t2 = e$t2, tstar = e$tstar, top_min = e$top_min, perms = O$perms,
  fit_s = NA, edge_s = as.numeric(difftime(Sys.time(), t1, units = "secs")), total_s = as.numeric(difftime(Sys.time(), T0, units = "secs")), peak_rss_gb = gl_vmhwm_gb())
dp_wcsv(r, file.path(DP$cache, sprintf("p2_%s_b%02d%s.csv", ds, b, O$tag))); print(r, digits = 8)
say(sprintf("done: %.0f s, peak RSS %.2f GB", r$total_s, r$peak_rss_gb))
if (b == 0L && !nzchar(O$tag)) {   # reuse gate: the unresampled values equal the stored ones (effective partners at tau = 1: results/global_temp_ladder/effective_partners.csv T+0.00; edge, t2: the stored edge file)
  ep <- utils::read.csv("results/global_temp_ladder/effective_partners.csv", stringsAsFactors = FALSE); e1 <- ep$eff_mean[ep$dataset == ds & ep$op == "T+0.00"]; st <- wl_read_t2(ds)
  g <- data.frame(dataset = ds, check = c("effective partners at tau 1", "edge (mean of 10 permutations)", "t2"), recomputed = c(eff, e$edge, e$t2), stored = c(e1, st$edge, st$t2), tol = c(1e-6, 1e-6, 0))
  g$abs_diff <- abs(g$recomputed - g$stored); g$pass <- g$abs_diff <= g$tol; dp_wcsv(g, file.path(DP$out, sprintf("gate_pilot2_%s.csv", ds))); print(g, digits = 10, row.names = FALSE)
  if (!all(g$pass)) { say("PILOT 2 REUSE GATE FAILED"); quit(status = 1) }; say("PILOT 2 REUSE GATE PASSED") }
