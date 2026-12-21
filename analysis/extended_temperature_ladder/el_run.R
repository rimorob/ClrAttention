#!/usr/bin/env Rscript
# Extended global-temperature ladder (docs/plans/extended_temperature_ladder_plan.md). DESCRIPTIVE ONLY; spent truths; nothing selected.
# Same code path as the stored ladder (gt_topmat / gt_make_P / gl_walk / wl_tca_vec, t = 9) and the same truths, universes and score definitions as
# analysis/pareto/pa_ecoli.R (M3D, EcoMAC) and analysis/pareto/pa_human_ext.R (K562, HepG2); no scorer is rewritten.
# Gate (stops the run before any new point is written): log2 tau = +2 reproduces the stored G_T+2.00 point and CLR the stored CLR point, TF-to-gene and co-membership, to 1e-9.
#   Rscript analysis/extended_temperature_ladder/el_run.R --ds m3d|ecomac|k562|hepg2 [--log2taus 3,4,5,6,8] [--threads 8] [--tag ""] [--out results/pareto_extended_ladder]
source("analysis/pareto/pa_lib.R")
O <- gl_options(commandArgs(TRUE), list(ds = "", log2taus = "3,4,5,6,8", threads = 8L, tag = "", out = "results/pareto_extended_ladder")); ds <- O$ds
stopifnot(ds %in% c("m3d", "ecomac", "k562", "hepg2")); dir.create(O$out, recursive = TRUE, showWarnings = FALSE); T0 <- Sys.time()
new <- as.numeric(strsplit(O$log2taus, ",")[[1]]); l2 <- unique(c(2, new))   # +2 is the gate point
if (ds %in% c("m3d", "ecomac")) {
  D <- hc_data(ds, 0L, FALSE); X <- D$X; D$X <- NULL; G <- D$G; U <- D$U; u <- D$edge$SC; pl <- D$pooled$SC
  rs <- pa_restrict(u, G); eI <- u$i[rs]; eJ <- u$j[rs]; ey <- u$label[rs]; e_pidx <- pa_pidx(eI, eJ)
  pt <- function(v) c(pa_ratio(v[e_pidx], ey), pa_ratio(v[pl$pidx], pl$label))
} else {
  D <- wl_load(ds); X <- D$X; D$X <- NULL; G <- D$G; U <- D$U
  say <- gl_say(file.path(O$out, sprintf("run_%s%s.log", ds, O$tag))); TR <- pa_human_truths(ds, D, say); pt <- function(v) pa_pt_vec(v, TR)[1:2]
}
say <- gl_say(file.path(O$out, sprintf("run_%s%s.log", ds, O$tag))); say(sprintf("%s: %d genes, log2 tau %s, %d threads", ds, G, paste(l2, collapse = ","), O$threads))
f <- gl_fit(X, O$threads); C <- f$clr_scores; f$release(); rm(X, f); invisible(gc(verbose = FALSE))
Tm <- gt_topmat(C); clr <- pt(C[U$ut]); rm(C); invisible(gc(verbose = FALSE))
walk9 <- function(P) { v <- NULL; gl_walk(P, GTL$t_fixed, function(t, Pt) v <<- wl_tca_vec(Pt, U)); v }
sp <- function(id) pa_stored_point(ds, id)
gate <- list(pa_gate("TF-to-gene CLR vs pareto_points.csv", clr[1], sp("CLR")[1]), pa_gate("co-membership CLR vs pareto_points.csv", clr[2], sp("CLR")[2]))
rows <- list()
for (a in l2) { t1 <- Sys.time(); tau <- 2^a; r <- pt(walk9(gt_make_P(Tm, tau))); invisible(gc(verbose = FALSE)); e <- gt_effv(Tm, tau)
  rows[[length(rows) + 1L]] <- data.frame(dataset = ds, log2_tau = a, tau = tau, tf_gene_aupr_over_base = r[1], comembership_aupr_over_base = r[2], effective_partners_mean = mean(e),
                                         role = if (a == 2) "gate (stored point recomputed)" else "new", stringsAsFactors = FALSE)
  if (a == 2) gate <- c(gate, list(pa_gate("TF-to-gene log2 tau +2 vs stored G_T+2.00", r[1], sp("G_T+2.00")[1]), pa_gate("co-membership log2 tau +2 vs stored G_T+2.00", r[2], sp("G_T+2.00")[2])))
  say(sprintf("log2 tau %+d: TF-to-gene %.4f, co-membership %.4f, effective partners %.2f (%.0f s, peak RSS %.1f GB)", a, r[1], r[2], mean(e), as.numeric(difftime(Sys.time(), t1, units = "secs")), gl_vmhwm_gb()))
  if (a == 2) { g <- do.call(rbind, gate); g$abs_diff <- abs(g$recomputed - g$expected); g$pass <- is.finite(g$abs_diff) & g$abs_diff <= g$tol; g$dataset <- ds; print(g, digits = 12, row.names = FALSE)
    if (!all(g$pass)) { gl_wcsv(g, file.path(O$out, sprintf("gate_%s%s_FAILED.csv", ds, O$tag))); say("GATE FAILED: no new point computed"); quit(status = 1) }
    gl_wcsv(g, file.path(O$out, sprintf("gate_%s%s.csv", ds, O$tag))); say(sprintf("GATE PASSED: %d checks, max abs diff %.3g", nrow(g), max(g$abs_diff))) } }
P <- do.call(rbind, rows); gl_wcsv(P, file.path(O$out, sprintf("points_%s%s.csv", ds, O$tag))); print(P, digits = 5, row.names = FALSE)
say(sprintf("done: %.0f s, peak RSS %.2f GB", as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb()))
