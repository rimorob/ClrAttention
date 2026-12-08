#!/usr/bin/env Rscript
# Symmetrised-log second CLR (docs/plans/symmetrised_log_arm_plan.md). EXPLORATORY; spent E. coli truths; no test dataset, no B. subtilis. Run from the repo root.
#   Rscript analysis/symlog_arm/sl_run.R --ds m3d|ecomac [--threads 24] [--genes 0] [--tag ""] [--out results/symlog_arm]
# Arms: CLR (plain, clipped Stouffer), LOCAL (registered tcaCLR, P^9, per-gene temperature), SYMLOG (S5a log P^9 symmetrised by the mean of the finite entries, unreachable both ways = min - 1;
# S5x: row z of that matrix without clipping, Stouffer (z_ij + z_ji)/sqrt(2); the recipe-ladder lines 75-79 of 01_ladder.R through the same gl_zmat call as analysis/direct_edge_defect/01_d1_d2_e1.R).
# Reuse gate first (stops on failure): CLR / LOCAL reproduce the lead's TF-edge numbers (3 decimals) and the stored pooled / TF-edge cells (1e-9); SYMLOG reproduces recipe-ladder S5x.
suppressPackageStartupMessages(source("analysis/direct_edge_defect/lib.R"))
SL <- list(out = "results/symlog_arm")
O <- gl_options(commandArgs(TRUE), list(ds = "", threads = 24L, genes = 0L, tag = "", out = SL$out)); ds <- O$ds; stopifnot(ds %in% c("m3d", "ecomac")); smoke <- O$genes > 0L
dir.create(file.path(O$out, "cache"), recursive = TRUE, showWarnings = FALSE); say <- gl_say(file.path(O$out, sprintf("run_%s%s.log", ds, O$tag))); say("options: ", paste(names(O), unlist(O), sep = "=", collapse = " ")); T0 <- Sys.time()
fn <- function(x, ext = "csv") file.path(O$out, sprintf("%s_%s%s.%s", x, ds, O$tag, ext))
D <- hc_data(ds, O$genes, FALSE); X <- D$X; G <- D$G; U <- D$U
say(sprintf("%s: %d genes x %d experiments%s", ds, G, ncol(X), if (smoke) " [SMOKE SUBSET, synthetic truths, gate skipped]" else ""))
f <- gl_fit(X, O$threads); C <- f$clr_scores; f$release(); rm(f); invisible(gc(verbose = FALSE)); diag(C) <- 0
vclr <- C[U$ut]
P <- gl_make_P(C, HCE$keff, HCE$cap); q <- rz_stationary(P); D$H <- outer(q, q, "+"); rm(q)   # wl_eval also scores the hub-attenuated read-out (ignored here, as hc_run.R)
vloc <- NULL; vsym <- NULL; unreach <- NA_real_
gl_walk(P, HCE$t, function(t, Pt) {
  vloc <<- wl_tca_vec(Pt, U)
  L <- log(Pt); L[!is.finite(L)] <- NA_real_; diag(L) <- NA_real_; fin <- !is.na(L); unreach <<- mean(!fin[row(fin) != col(fin)])
  A1 <- L; A1[!fin] <- 0; nn <- fin + t(fin); a <- (A1 + t(A1)) / nn; a[nn == 0] <- NA_real_; mn <- min(a, na.rm = TRUE); a[is.na(a)] <- mn - 1; rm(A1, nn, fin, L)   # S5a
  Zs <- gl_zmat(exp(a)); Sx <- (Zs + t(Zs)) / sqrt(2); diag(Sx) <- 0; vsym <<- Sx[U$ut]; rm(Zs, a, Sx) })                                                              # S5x
rm(P); invisible(gc(verbose = FALSE)); say(sprintf("unreachable off-diagonal share of P^9: %.5f", unreach))
VEC <- list(CLR = vclr, LOCAL = vloc, SYMLOG = vsym)
CELLS <- list(); for (a in names(VEC)) { m <- wl_eval(VEC[[a]], D); m$arm <- a; m$dataset <- ds; CELLS[[a]] <- m
  say(sprintf("arm %-6s %s", a, paste(sprintf("%s %s %.3f", m$truth, sub("_aupr_over_base|_aupr_ratio", "", m$metric), m$value)[m$metric != "tf_auroc_median"], collapse = ", "))) }
cells <- do.call(rbind, CELLS); rownames(cells) <- NULL
## ---- gate ----------------------------------------------------------------------------------------------------------------------------------------
if (!smoke) {
  L0 <- utils::read.csv(sprintf("results/global_temp_ladder/%s/cells.csv", ds), stringsAsFactors = FALSE); L0 <- L0[L0$scope == "raw" & L0$metric != "tf_auroc_median", ]
  gl <- list(); for (a in c("CLR", "LOCAL")) { st <- if (a == "CLR") L0[L0$score == "CLR" & L0$rule == "both", ] else L0[L0$score == "tcaCLR" & L0$rule == "R9", ]; m <- cells[cells$arm == a & cells$scope == "raw", ]
    j <- match(paste(st$truth, st$metric), paste(m$truth, m$metric)); gl[[a]] <- data.frame(check = "stored cell (results/global_temp_ladder cells.csv)", arm = a, truth = st$truth, metric = st$metric, recomputed = m$value[j], expected = st$value, tol = 1e-9) }
  sm <- utils::read.csv(sprintf("results/recipe_ladder/stage_metrics_%s.csv", ds), stringsAsFactors = FALSE); sm <- sm[sm$stage == "S5x_symlog_rowz", ]; m <- cells[cells$arm == "SYMLOG" & cells$metric == "tf_aupr_ratio" & cells$scope == "raw", ]
  gl$S5x <- data.frame(check = "recipe_ladder S5x_symlog_rowz ratio", arm = "SYMLOG", truth = m$truth, metric = m$metric, recomputed = m$value, expected = sm$ratio[match(m$truth, sm$truth)], tol = 1e-9)
  lead <- list(m3d = list(c("CLR", "SC", "tf_aupr_ratio", 6.752), c("LOCAL", "SC", "tf_aupr_ratio", 5.840), c("CLR", "SC", "pooled_aupr_over_base", 1.441), c("LOCAL", "SC", "pooled_aupr_over_base", 1.721), c("CLR", "complexes", "pooled_aupr_over_base", 21.81), c("LOCAL", "complexes", "pooled_aupr_over_base", 26.10)),
               ecomac = list(c("CLR", "SC", "tf_aupr_ratio", 5.168), c("LOCAL", "SC", "tf_aupr_ratio", 5.558)))[[ds]]
  gl$lead <- do.call(rbind, lapply(lead, function(z) { v <- cells$value[cells$arm == z[1] & cells$truth == z[2] & cells$metric == z[3] & cells$scope == "raw"]; dg <- nchar(sub("^[0-9]*\\.?", "", z[4]))
    data.frame(check = sprintf("lead value (%d decimals)", dg), arm = z[1], truth = z[2], metric = z[3], recomputed = v, expected = as.numeric(z[4]), tol = 0.5 * 10^-dg) }))
  gate <- do.call(rbind, gl); rownames(gate) <- NULL; gate$abs_diff <- abs(gate$recomputed - gate$expected); gate$pass <- is.finite(gate$abs_diff) & gate$abs_diff <= gate$tol; gate$dataset <- ds
  utils::write.csv(gate, fn("gate"), row.names = FALSE); print(gate[gate$check != "stored cell (results/global_temp_ladder cells.csv)" | gate$metric == "tf_aupr_ratio", ], digits = 7, row.names = FALSE)
  if (!all(gate$pass)) { say("GATE FAILED: stopping before anything is cached"); quit(status = 1) }
  say(sprintf("GATE PASSED: %d checks, max abs diff %.3g", nrow(gate), max(gate$abs_diff))) }
utils::write.csv(cells[, c("dataset", "arm", "truth", "scope", "metric", "value")], fn("cells"), row.names = FALSE)
saveRDS(list(ds = ds, G = G, VEC = VEC), file.path(O$out, "cache", sprintf("scores_%s%s.rds", ds, O$tag)))
say(sprintf("done: %.0f s, peak RSS %.2f GB", as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb()))
