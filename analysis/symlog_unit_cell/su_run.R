#!/usr/bin/env Rscript
# Unit temperature x symmetrised-log read-out: the missing cell of the 2 x 2 design (docs/plans/unit_temperature_symlog_cell_plan.md). DESCRIPTIVE; spent truths; nothing selected.
# No operator or scorer is rewritten: attention = gl_make_P (registered local, keff 10, cap 50) or gt_make_P(gt_topmat(C), tau = 1); walk gl_walk to depth 9 (lazy 0.5);
# registered read-out = wl_tca_vec; symmetrised-log read-out = the S5a / S5x lines of analysis/symlog_arm/sl_run.R, verbatim (moved into a function); truths, restricted universe and
# scorers as analysis/extended_temperature_ladder/el_run.R (analysis/pareto/pa_lib.R, pa_human_truths).
# Gates (stop before the new cell is written), 1e-9 against results/pareto/pareto_points.csv: (a) global tau 1 + registered read-out = G_T+0.00; (b) local + symmetrised-log = symlog, local + registered = local.
#   Rscript analysis/symlog_unit_cell/su_run.R --ds m3d|ecomac|k562|hepg2 [--mode full|gate] [--threads 8] [--tag ""] [--out results/symlog_unit_cell]
source("analysis/pareto/pa_lib.R")
O <- gl_options(commandArgs(TRUE), list(ds = "", mode = "full", threads = 8L, tag = "", out = "results/symlog_unit_cell")); ds <- O$ds
stopifnot(ds %in% c("m3d", "ecomac", "k562", "hepg2"), O$mode %in% c("full", "gate")); dir.create(O$out, recursive = TRUE, showWarnings = FALSE); T0 <- Sys.time(); human <- ds %in% c("k562", "hepg2")
if (!human) {
  D <- hc_data(ds, 0L, FALSE); X <- D$X; D$X <- NULL; G <- D$G; U <- D$U; u <- D$edge$SC; pl <- D$pooled$SC
  rs <- pa_restrict(u, G); eI <- u$i[rs]; eJ <- u$j[rs]; ey <- u$label[rs]; e_pidx <- pa_pidx(eI, eJ)
  pt <- function(v) c(pa_ratio(v[e_pidx], ey), pa_ratio(v[pl$pidx], pl$label), NA_real_)
  say <- gl_say(file.path(O$out, sprintf("run_%s%s.log", ds, O$tag)))
} else {
  D <- wl_load(ds); X <- D$X; D$X <- NULL; G <- D$G; U <- D$U
  say <- gl_say(file.path(O$out, sprintf("run_%s%s.log", ds, O$tag))); TR <- pa_human_truths(ds, D, say); pt <- function(v) pa_pt_vec(v, TR)
}
say <- gl_say(file.path(O$out, sprintf("run_%s%s.log", ds, O$tag))); say(sprintf("%s: %d genes, mode %s, %d threads", ds, G, O$mode, O$threads))
f <- gl_fit(X, O$threads); C <- f$clr_scores; f$release(); rm(X, f); invisible(gc(verbose = FALSE))
Tm <- gt_topmat(C); diag(C) <- 0; Ploc <- gl_make_P(C, HCE$keff, HCE$cap); rm(C); invisible(gc(verbose = FALSE))   # diag(C) <- 0 as sl_run.R / pa_human_ext.R (symlog); the candidate matrix is built before, as el_run.R
# symmetrised-log read-out of P^9: sl_run.R lines (S5a, S5x), unchanged
symlog_vec <- function(Pt) {
  L <- log(Pt); L[!is.finite(L)] <- NA_real_; diag(L) <- NA_real_; fin <- !is.na(L)
  A1 <- L; A1[!fin] <- 0; nn <- fin + t(fin); a <- (A1 + t(A1)) / nn; a[nn == 0] <- NA_real_; mn <- min(a, na.rm = TRUE); a[is.na(a)] <- mn - 1; rm(A1, nn, fin, L)   # S5a
  Zs <- gl_zmat(exp(a)); Sx <- (Zs + t(Zs)) / sqrt(2); diag(Sx) <- 0; v <- Sx[U$ut]; rm(Zs, a, Sx); v }                                                             # S5x
R <- list(); full <- O$mode == "full"
gl_walk(Ploc, HCE$t, function(t, Pt) { R$local_reg <<- pt(wl_tca_vec(Pt, U)); R$local_sl <<- pt(symlog_vec(Pt)) }); rm(Ploc); invisible(gc(verbose = FALSE))
say(sprintf("local done (peak RSS %.1f GB)", gl_vmhwm_gb()))
Pg <- gt_make_P(Tm, 1); rm(Tm); invisible(gc(verbose = FALSE))   # log2 tau = 0
gl_walk(Pg, GTL$t_fixed, function(t, Pt) { R$glob_reg <<- pt(wl_tca_vec(Pt, U)); if (full) R$glob_sl <<- pt(symlog_vec(Pt)) }); rm(Pg); invisible(gc(verbose = FALSE))
## ---- gates ------------------------------------------------------------------------------------------------------------------------------------------------
SP <- utils::read.csv(file.path(PA$out, "pareto_points.csv"), stringsAsFactors = FALSE)
stored <- function(id) { p <- SP[SP$dataset == ds & SP$method_id == id, ]; stopifnot(nrow(p) == 1L); c(p$tf_gene_aupr_over_base, p$comembership_aupr_over_base, if (human) p$complexes_aupr_over_base else NA_real_) }
nm <- c("TF-to-gene", "co-membership", "complexes"); gate <- list()
for (z in list(c("glob_reg", "G_T+0.00", "(a) global tau 1 + registered read-out vs stored G_T+0.00"), c("local_sl", "symlog", "(b) local + symmetrised-log vs stored symlog"), c("local_reg", "local", "(b) local + registered read-out vs stored local")))
  { s <- stored(z[2]); for (k in 1:(if (human) 3 else 2)) gate[[length(gate) + 1L]] <- pa_gate(paste(z[3], "-", nm[k]), R[[z[1]]][k], s[k]) }
g <- do.call(rbind, gate); g$abs_diff <- abs(g$recomputed - g$expected); g$pass <- is.finite(g$abs_diff) & g$abs_diff <= g$tol; g$dataset <- ds; print(g, digits = 12, row.names = FALSE)
gl_wcsv(g, file.path(O$out, sprintf("gate_%s%s.csv", ds, O$tag)))
if (!all(g$pass)) { say("GATE FAILED: the new cell is not written"); file.rename(file.path(O$out, sprintf("gate_%s%s.csv", ds, O$tag)), file.path(O$out, sprintf("gate_%s%s_FAILED.csv", ds, O$tag))); quit(status = 1) }
say(sprintf("GATE PASSED: %d checks, max abs diff %.3g", nrow(g), max(g$abs_diff)))
if (full) { r <- R$glob_sl
  P <- data.frame(dataset = ds, method_id = "G_T+0.00_symlog", method_label = "Unit temperature attention with symmetrised-log read-out", tf_gene_aupr_over_base = r[1], comembership_aupr_over_base = r[2], complexes_aupr_over_base = r[3],
                  source_file = "analysis/symlog_unit_cell/su_run.R", stringsAsFactors = FALSE); gl_wcsv(P, file.path(O$out, sprintf("points_%s%s.csv", ds, O$tag))); print(P, digits = 8, row.names = FALSE) }
say(sprintf("done: %.0f s, peak RSS %.2f GB", as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb()))
