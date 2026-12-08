#!/usr/bin/env Rscript
# E2 of docs/plans/direct_edge_defect_diagnostics_plan.md (EXPLORATORY, DESCRIPTIVE). The V2 edge-depth rule of analysis/global_temp_ladder builds the permuted-data operator with the temperature solved
# on the REAL data (gt_edges: "the same global tau, not re-solved"). Here V2's temperature is re-solved on every permuted matrix (gt_tau_for_eff: mean 10 effective partners), everything else unchanged
# (same 10 permutations: seeds ED seed + 7000 + p; edge = 2nd eigenvalue of the symmetrised lazy operator; depth t = wl_t_from_edge(mean edge)). The old edge is recomputed at the observed tau as a gate against
# results/global_temp_ladder/<ds>/edge_perm.csv. If the new depth differs from the old one, V2 is scored at the new depth (wl_eval, all metrics of the ladder) next to its stored edge-rule row and a recomputed one.
#   nice -n 19 Rscript analysis/direct_edge_defect/02_e2_v2_depth.R --ds m3d|ecomac [--threads 8]
source("analysis/direct_edge_defect/lib.R")
O <- dd_args(list(ds = "", threads = 8L, perms = 10L, out = DD$out)); ds <- O$ds; stopifnot(ds %in% c("m3d", "ecomac")); dir.create(O$out, recursive = TRUE, showWarnings = FALSE)
say <- dd_say(file.path(O$out, sprintf("e2_%s.log", ds))); W <- function(x, f) utils::write.csv(x, file.path(O$out, sprintf("%s_%s.csv", f, ds)), row.names = FALSE); T0 <- Sys.time()
GT <- file.path("results/global_temp_ladder", ds); tau_obs <- utils::read.csv(file.path(GT, "tau_table.csv"))$tau[1]; stopifnot(utils::read.csv(file.path(GT, "tau_table.csv"))$op[1] == "V2")
old_perm <- utils::read.csv(file.path(GT, "edge_perm.csv")); old_perm <- old_perm[old_perm$op == "V2", ]; old_tab <- utils::read.delim(file.path(GT, "edge.tsv")); old_tab <- old_tab[old_tab$op == "V2", ]
X <- wl_matrix(ds); say(sprintf("%s: %d genes x %d experiments; observed V2 tau %.8f", ds, nrow(X), ncol(X), tau_obs))
edge_of <- function(P) ad_eigs(ad_Psym(P), ED$kvals)$values[2L]
rows <- lapply(seq_len(O$perms), function(p) { t1 <- Sys.time(); f <- ad_fit(ad_permute_genes(X, ED$seed + 7000L + p), O$threads); C <- f$clr_scores; f$release(); rm(f); Tm <- gt_topmat(C); tau_p <- gt_tau_for_eff(Tm)
  r <- data.frame(dataset = ds, perm = p, tau_observed = tau_obs, tau_resolved = tau_p, eff_mean_at_observed_tau = mean(gt_effv(Tm, tau_obs)), eff_mean_at_resolved_tau = mean(gt_effv(Tm, tau_p)),
                  edge_old = edge_of(gt_make_P(Tm, tau_obs)), edge_new = edge_of(gt_make_P(Tm, tau_p)), stringsAsFactors = FALSE); invisible(gc(verbose = FALSE))
  say(sprintf("perm %d: tau %.6f -> %.6f, edge %.6f -> %.6f (%.0f s)", p, tau_obs, tau_p, r$edge_old, r$edge_new, as.numeric(difftime(Sys.time(), t1, units = "secs")))); r })
PM <- do.call(rbind, rows); PM$edge_old_stored <- old_perm$edge[match(PM$perm, old_perm$perm)]; PM$abs_diff_old <- abs(PM$edge_old - PM$edge_old_stored); W(PM, "e2_perm")
td_old <- wl_t_from_edge(mean(PM$edge_old)); td_new <- wl_t_from_edge(mean(PM$edge_new))
dep <- data.frame(dataset = ds, tau_observed = tau_obs, tau_resolved_mean = mean(PM$tau_resolved), tau_resolved_min = min(PM$tau_resolved), tau_resolved_max = max(PM$tau_resolved),
  edge_old = mean(PM$edge_old), edge_old_stored = old_tab$edge, edge_new = mean(PM$edge_new), edge_new_min = min(PM$edge_new), edge_new_max = max(PM$edge_new),
  t_old = as.integer(td_old[["t"]]), t_old_stored = old_tab$t, t_new = as.integer(td_new[["t"]]), tstar_old = td_old[["tstar"]], tstar_new = td_new[["tstar"]], capped_new = as.integer(td_new[["capped"]]), max_abs_diff_edge_old_vs_stored = max(PM$abs_diff_old), stringsAsFactors = FALSE)
W(dep, "e2_depth"); print(t(dep)); say(sprintf("E2 gate: old edge reproduces the stored per-permutation edges to %.3g; recomputed old depth %d vs stored %d", max(PM$abs_diff_old), dep$t_old, dep$t_old_stored))
if (max(PM$abs_diff_old) > 1e-6 || dep$t_old != dep$t_old_stored) { say("E2 GATE FAILED (old edge / depth not reproduced); no scoring"); quit(status = 1) }
## ---- V2 edge-rule scores at the old and the new depth ------------------------------------------------------------------------------------------------------------------
rm(X); D <- wl_load(ds); G <- D$G; f <- gl_fit(D$X, O$threads); C <- f$clr_scores; f$release(); D$X <- NULL; rm(f); invisible(gc(verbose = FALSE))
Pr <- gl_make_P(C, GTL$ref$keff, GTL$ref$cap); q <- rz_stationary(Pr); D$H <- outer(q, q, "+"); rm(Pr, q)
Tm <- gt_topmat(C); tau2 <- gt_tau_for_eff(Tm); say(sprintf("real-data V2 tau %.8f (stored %.8f)", tau2, tau_obs)); stopifnot(abs(tau2 / tau_obs - 1) < 1e-9)
depths <- sort(unique(c(GTL$t_fixed, dep$t_old, dep$t_new))); res <- list()
gl_walk(gt_make_P(Tm, tau2), depths, function(t, Pt) { m <- wl_eval(wl_tca_vec(Pt, D$U), D); m$depth <- t; res[[as.character(t)]] <<- m; say(sprintf("V2 scored at t = %d", t)) })
R <- do.call(rbind, res); R$dataset <- ds; R$role <- ifelse(R$depth == dep$t_new & R$depth == dep$t_old, "old and new edge depth", ifelse(R$depth == dep$t_new, "new edge depth (tau re-solved per permutation)", ifelse(R$depth == dep$t_old, "old edge depth (observed tau)", "t = 9 fixed")))
cl <- utils::read.csv(file.path(GT, "cells.csv"), stringsAsFactors = FALSE); cl <- cl[cl$score == "V2" & cl$rule == "RE", ]
R$stored_RE_value <- ifelse(R$depth == dep$t_old, cl$value[match(paste(R$truth, R$scope, R$metric), paste(cl$truth, cl$scope, cl$metric))], NA_real_); R$abs_diff_vs_stored <- abs(R$value - R$stored_RE_value)
W(R, "e2_scores"); print(R[R$scope == "raw" & R$metric %in% c("tf_aupr_ratio", "pooled_aupr_over_base", "tf_auroc_median"), c("depth", "role", "truth", "metric", "value", "stored_RE_value", "abs_diff_vs_stored")], digits = 6, row.names = FALSE)
if (any(R$abs_diff_vs_stored > 1e-9, na.rm = TRUE)) say("WARNING: V2 at the old depth differs from the stored RE row") else say("V2 at the old depth reproduces the stored RE row")
say(sprintf("done: %.0f s, peak RSS %.2f GB", as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb()))
