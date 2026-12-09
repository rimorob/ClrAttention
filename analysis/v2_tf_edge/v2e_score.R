#!/usr/bin/env Rscript
# Part A score stage (docs/plans/v2_tf_edge_test_plan.md): fit, CLR / tcaCLR local / tcaCLR V2 at t = 9, gates, TF-to-gene universe scores and per-TF AUROC; caches for v2e_read.R.
#   Rscript analysis/v2_tf_edge/v2e_score.R --ds k562|hepg2|yeast|kemmeren [--threads 8]
# Gates (stop on failure, nothing cached): V2 tau equals results/global_temp_ladder/<ds>/tau_table.csv (relative 1e-9); pooled co-membership cells of CLR, tcaCLR (R9) and V2 (R9)
# equal results/global_temp_ladder/surface_all.csv (absolute 1e-9). No fork in this job (fit in the parent; BLAS threads only).
source("analysis/v2_tf_edge/v2e_lib.R")
O <- gl_options(commandArgs(TRUE), list(ds = "", threads = 8L, out = V2E$out)); ds <- O$ds; stopifnot(ds %in% c("k562", "hepg2", "yeast", "kemmeren"))
dir.create(file.path(O$out, "cache"), recursive = TRUE, showWarnings = FALSE); say <- gl_say(file.path(O$out, sprintf("score_%s.log", ds))); T0 <- Sys.time()
W <- function(x, f) utils::write.csv(x, file.path(O$out, sprintf("%s_%s.csv", f, ds)), row.names = FALSE)
D <- wl_load(ds); G <- D$G; genes <- D$genes; U <- D$U; say(sprintf("%s: %d genes x %d experiments", ds, G, ncol(D$X)))
f <- gl_fit(D$X, O$threads); C <- f$clr_scores; f$release(); D$X <- NULL; rm(f); invisible(gc(verbose = FALSE)); say(sprintf("fit %.0f s", as.numeric(difftime(Sys.time(), T0, units = "secs"))))
Tm <- gt_topmat(C); tau2 <- gt_tau_for_eff(Tm)
if (D$hub) { Pr <- gl_make_P(C, GTL$ref$keff, GTL$ref$cap); q <- rz_stationary(Pr); D$H <- outer(q, q, "+"); rm(Pr, q) }   # as gt_run.R (hub-attenuated pooled cells, K562)
VEC <- list(CLR = C[U$ut])
gl_walk(gl_make_P(C, GTL$ref$keff, GTL$ref$cap), GTL$t_fixed, function(t, Pt) VEC$local <<- wl_tca_vec(Pt, U)); invisible(gc(verbose = FALSE))
gl_walk(gt_make_P(Tm, tau2), GTL$t_fixed, function(t, Pt) VEC$V2 <<- wl_tca_vec(Pt, U)); rm(C, Tm); invisible(gc(verbose = FALSE)); say("scores built")
## ---- gate ----------------------------------------------------------------------------------------------------------------------------------------------
tt <- utils::read.csv(sprintf("results/global_temp_ladder/%s/tau_table.csv", ds)); ts <- tt$tau[tt$op == "V2"]
g <- list(data.frame(check = "V2 tau = global_temp_ladder tau_table.csv", truth = "-", scope = "-", recomputed = tau2, expected = ts, abs_diff = abs(tau2 / ts - 1), tol = 1e-9))
SA <- utils::read.csv("results/global_temp_ladder/surface_all.csv", stringsAsFactors = FALSE, check.names = FALSE); SA <- SA[SA$dataset == ds & SA$rule == "R9" & SA$metric == "pooled_aupr_over_base", ]
for (a in ARMS) { m <- wl_eval(VEC[[a]], D); m <- m[m$metric == "pooled_aupr_over_base", ]; col <- c(CLR = "CLR", local = "tcaCLR", V2 = "V2")[[a]]
  j <- match(paste(SA$truth, SA$scope), paste(m$truth, m$scope))
  g[[length(g) + 1L]] <- data.frame(check = paste("pooled co-membership cell, surface_all column", col), truth = SA$truth, scope = SA$scope, recomputed = m$value[j], expected = SA[[col]], abs_diff = abs(m$value[j] - SA[[col]]), tol = 1e-9) }
g <- do.call(rbind, g); g$pass <- is.finite(g$abs_diff) & g$abs_diff <= g$tol; g$dataset <- ds; W(g, "gate"); print(g, digits = 10, row.names = FALSE)
if (!all(g$pass) || nrow(g) < 4L) { say("GATE FAILED: nothing cached"); quit(status = 1) }; say(sprintf("GATE PASSED: %d checks, max abs diff %.3g", nrow(g), max(g$abs_diff)))
## ---- TF-to-gene universes and per-TF AUROC ----------------------------------------------------------------------------------------------------------------
UN <- lapply(stats::setNames(v2e_truths(ds), v2e_truths(ds)), function(tr) v2e_universe(tr, genes))
for (tr in names(UN)) { u <- UN[[tr]]; say(sprintf("%s: %d regulators, %d known genes; broad universe %d pairs (%d positive), primary universe %d pairs (%d positive)", tr, length(u$tfs), length(u$known),
  length(u$label), sum(u$label), sum(u$primary), sum(u$label[u$primary]))) }
EV <- lapply(UN, function(u) list()); AU <- list(); chk <- list()
for (a in ARMS) { S <- wl_unpack(VEC[[a]], D); diag(S) <- 0
  for (tr in names(UN)) { u <- UN[[tr]]; EV[[tr]][[a]] <- S[cbind(u$i, u$j)]; kn <- logical(G); kn[u$known] <- TRUE
    b <- v2e_per_tf_auroc(S, u, G); p <- v2e_per_tf_auroc(S, u, G, kn); chk[[length(chk) + 1L]] <- abs(stats::median(b, na.rm = TRUE) - sb_per_tf_median_auroc(S, u, G))
    AU[[length(AU) + 1L]] <- data.frame(dataset = ds, truth = tr, arm = a, tf = genes[as.integer(names(u$targets))], auroc_broad = unname(b), auroc_primary = unname(p), stringsAsFactors = FALSE) }
  rm(S); invisible(gc(verbose = FALSE)) }
stopifnot(max(unlist(chk)) < 1e-12); AU <- do.call(rbind, AU); W(AU, "per_tf_auroc")
saveRDS(list(ds = ds, G = G, genes = genes, tau2 = tau2, UN = lapply(UN, function(u) u[c("i", "j", "label", "tfs", "known", "primary")]), EV = EV), file.path(O$out, "cache", sprintf("edge_%s.rds", ds)))
say(sprintf("done: %.0f s, peak RSS %.2f GB", as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb()))
