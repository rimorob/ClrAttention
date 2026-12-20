#!/usr/bin/env Rscript
# Pilot 4 reuse gate: the pilot's scorer path (gl_fit, clipped CLR score, registered local operator gl_make_P keff 10 cap 50, t = 9, wl_tca_vec, ap_fast) reproduces the stored planted-module
# simulation result results/sim_planted/units/N150_gaussian_identity_s01.rds (analysis/sim_planted: aupr_T1 of "clr" and "tcaclr") on the same regenerated compendium (sim_structure(1), sim_data N = 150).
# Not a simulated score of the pilot's own generator. Tolerance 1e-9. Writes results/dial_pilots/gate_pilot4.csv; exit status 1 on failure.
suppressPackageStartupMessages({ source("analysis/dial_pilots/dp4_lib.R"); source("analysis/sim_planted/sim_lib.R") })
say <- gl_say(); st <- sim_structure(1L); X <- sim_data(st, 150L, "gaussian", "identity", 1L); G <- st$G; U <- gl_ut(G); stopifnot(G == 3000L)
lab <- logical(G * (G - 1) / 2); for (m in st$members) lab[within_pos(m)] <- TRUE   # sim_truth()$bin > 0 (module pairs); gl_ut order = which(upper.tri) order
f <- gl_fit(X, 4L); C <- f$clr_scores; f$release(); P <- gl_make_P(C, 10, 50L); v9 <- NULL; gl_walk(P, 9L, function(t, Pt) v9 <<- wl_tca_vec(Pt, U))
stored <- readRDS("results/sim_planted/units/N150_gaussian_identity_s01.rds")$metrics; sv <- function(m) stored$value[stored$metric == "aupr_T1" & stored$method == m]
g <- data.frame(check = c("CLR aupr_T1", "tcaCLR (t = 9) aupr_T1"), recomputed = c(ap_fast(C[U$ut], lab), ap_fast(v9, lab)), stored = c(sv("clr"), sv("tcaclr")), tol = 1e-9)
g$abs_diff <- abs(g$recomputed - g$stored); g$pass <- g$abs_diff <= g$tol; print(g, digits = 12, row.names = FALSE); gl_wcsv(g, "results/dial_pilots/gate_pilot4.csv")
if (!all(g$pass)) { say("PILOT 4 REUSE GATE FAILED"); quit(status = 1) }; say("PILOT 4 REUSE GATE PASSED")
