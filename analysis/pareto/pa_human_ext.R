#!/usr/bin/env Rscript
# Pareto figure, human extension (docs/plans/pareto_human_extension_plan.md). DESCRIPTIVE ONLY. Builds the K562 / HepG2 points missing from the figure, one operator family
# per run, with the existing operator code only (no new operator), and scores every point on three read-outs: restricted TF-to-gene (DoRothEA A-B), DoRothEA A-B regulon
# co-membership, complexes (K562 CORUM; HepG2 the global-temperature ladder's complex truth). Truths: pa_lib.R pa_human_truths (the lines pa_human.R used).
#   symlog : tcaCLR symmetrised-log = analysis/symlog_arm/sl_run.R lines (diag(C) <- 0; registered operator keff 10 cap 50, P^9; S5a symmetrised log, S5x row z +
#            Stouffer without clipping; the recipe-ladder S5x), copied verbatim; tcaCLR local from the same walk (gate)
#   flat50 : flat attention over each gene's top-50 positive CLR candidates = analysis/hc_eig_scoring/hc_run.R FLAT50 line (verbatim), t = 9; V2 from the same candidate set (gate)
#   global : global-temperature ladder, 13 temperatures log2 tau -4..+2 (GTL$taus), t = 9: gt_topmat / gt_make_P / gl_walk / wl_tca_vec, as analysis/nested_cv_width/nc_build.R
#   local  : local width ladder, keff 2..128 (WL$widths = results/nested_cv_width grid), cap min(4 keff, G - 1), t = 9: wl_ops / gl_make_P, as nc_build.R; registered operator (gate)
# Gate (stops on failure: writes gate_<ds>_<family>_FAILED.csv and no points): CLR, and local / V2 where built, reproduce results/pareto/pareto_points.csv (TF-to-gene and
# co-membership) and results/global_temp_ladder/surface_all.csv complexes (R9, raw) to 1e-9; global ladder: V2 tau = tau_table.csv and every rung reproduces the stored
# surface_all.csv cells (R9, raw: K562 DoRothEA_AB co-membership and CORUM; HepG2 complexes_main; HepG2 has no stored DoRothEA co-membership); local ladder: the same against
# results/width_ladder/surface_all.csv.
#   Rscript analysis/pareto/pa_human_ext.R --ds k562|hepg2 --family symlog|flat50|global|local [--threads 8]
source("analysis/pareto/pa_lib.R")
O <- gl_options(commandArgs(TRUE), list(ds = "", family = "", threads = 8L, out = PA$out)); ds <- O$ds; fam <- O$family
stopifnot(ds %in% c("k562", "hepg2"), fam %in% c("symlog", "flat50", "global", "local")); dir.create(O$out, recursive = TRUE, showWarnings = FALSE)
T0 <- Sys.time(); tag <- sprintf("%s_%s", ds, fam)
D <- wl_load(ds); G <- D$G; U <- D$U
say <- gl_say(file.path(O$out, sprintf("human_%s.log", tag)))   # after wl_load: the K562 set-up (ideas47_lib.R) defines its own say
say(sprintf("%s, family %s: %d genes x %d experiments, %d threads", ds, fam, G, ncol(D$X), O$threads))
TR <- pa_human_truths(ds, D, say)
f <- gl_fit(D$X, O$threads); C <- f$clr_scores; f$release(); D$X <- NULL; rm(f); invisible(gc(verbose = FALSE)); say(sprintf("fit %.0f s", as.numeric(difftime(Sys.time(), T0, units = "secs"))))
src <- sprintf("rebuilt in analysis/pareto/pa_human_ext.R (%s expression, existing code: %s)", ds, c(symlog = "analysis/symlog_arm/sl_run.R S5a/S5x", flat50 = "analysis/hc_eig_scoring/hc_run.R FLAT50",
  global = "analysis/global_temp_ladder/gt_lib.R gt_make_P, t = 9", local = "analysis/width_ladder/wl_lib.R wl_ops / gl_make_P, t = 9")[[fam]])
walk9 <- function(P) { v <- NULL; gl_walk(P, GTL$t_fixed, function(t, Pt) v <<- wl_tca_vec(Pt, U)); v }
R <- list(); R$CLR <- pa_pt_vec(C[U$ut], TR); LAD <- list(); gx <- list()
sc <- pa_surface(PA_SURF[["global"]], ds, PA_CX[[ds]]); stopifnot(!is.null(sc))
ref_gate <- function(id, col) { s <- pa_stored_point(ds, id)   # x, y vs pareto_points.csv; complexes vs surface_all.csv (global ladder file) column `col`
  gx[[length(gx) + 1L]] <<- pa_gate(paste(c("TF-to-gene", "co-membership", "complexes"), id, c("vs pareto_points.csv", "vs pareto_points.csv", sprintf("vs surface_all.csv R9 %s raw %s", PA_CX[[ds]], col))),
                                    R[[id]], c(s, sc[[col]])) }
ref_gate("CLR", "CLR")

if (fam == "symlog") {   ## ---- analysis/symlog_arm/sl_run.R, verbatim lines (HCE: keff 10, cap 50, t 9) ------------------------------------------------------------
  diag(C) <- 0; P <- gl_make_P(C, HCE$keff, HCE$cap); rm(C); invisible(gc(verbose = FALSE)); unreach <- NA_real_
  gl_walk(P, HCE$t, function(t, Pt) {
    R$local <<- pa_pt_vec(wl_tca_vec(Pt, U), TR)
    L <- log(Pt); L[!is.finite(L)] <- NA_real_; diag(L) <- NA_real_; fin <- !is.na(L); unreach <<- mean(!fin[row(fin) != col(fin)])
    A1 <- L; A1[!fin] <- 0; nn <- fin + t(fin); a <- (A1 + t(A1)) / nn; a[nn == 0] <- NA_real_; mn <- min(a, na.rm = TRUE); a[is.na(a)] <- mn - 1; rm(A1, nn, fin, L)   # S5a
    Zs <- gl_zmat(exp(a)); Sx <- (Zs + t(Zs)) / sqrt(2); diag(Sx) <- 0; R$symlog <<- pa_pt_vec(Sx[U$ut], TR); rm(Zs, a, Sx) })                                       # S5x
  rm(P); say(sprintf("unreachable off-diagonal share of P^9: %.5f", unreach)); ref_gate("local", "tcaCLR")
} else if (fam == "flat50") {   ## ---- analysis/hc_eig_scoring/hc_run.R: V2 (gate) and the FLAT50 line verbatim -------------------------------------------------------
  Tm <- gt_topmat(C); rm(C); invisible(gc(verbose = FALSE)); tau2 <- gt_tau_for_eff(Tm); say(sprintf("genes with a positive candidate: %d of %d; V2 tau %.8f", sum(!is.na(Tm$idx[, 1])), G, tau2))
  R$V2 <- pa_pt_vec(walk9(gt_make_P(Tm, tau2)), TR); ref_gate("V2", "V2")
  Wf <- !is.na(Tm$idx) * 1; Wf <- Wf / pmax(rowSums(Wf), 1); A <- A_from_sets(Tm$idx, Wf); e <- eff_rows(A); R$FLAT50 <- pa_pt_vec(walk9(P_from_A(A)), TR); rm(A, Wf)
  say(sprintf("FLAT50 effective partners: median %.1f (rows with partners %d)", stats::median(e, na.rm = TRUE), sum(is.finite(e))))
} else {   ## ---- ladders (as nc_build.R, t = 9) --------------------------------------------------------------------------------------------------------------------
  sf <- PA_SURF[[fam]]; scm <- pa_surface(sf, ds, "DoRothEA_AB"); scx <- pa_surface(sf, ds, PA_CX[[ds]]); stopifnot(!is.null(scx))
  if (fam == "global") {
    Tm <- gt_topmat(C); rm(C); invisible(gc(verbose = FALSE)); tau2 <- gt_tau_for_eff(Tm); tt <- utils::read.csv(sprintf("results/global_temp_ladder/%s/tau_table.csv", ds))
    gx[[length(gx) + 1L]] <- pa_gate("V2 tau (relative) vs global_temp_ladder tau_table.csv", tau2 / tt$tau[tt$op == "V2"], 1)
    ops <- lapply(GTL$taus, function(tau) list(id = paste0("G_", gt_tau_id(tau)), col = gt_tau_id(tau), value = tau, build = function() gt_make_P(Tm, tau)))
  } else {
    gm <- utils::read.csv("results/nested_cv_width/m3d/grid_meta.csv", stringsAsFactors = FALSE); stopifnot(identical(as.numeric(WL$widths), as.numeric(gm$value[gm$grid == "local" & gm$id != "L_ref"])))
    ops <- lapply(wl_ops(G, WL$widths, ref = TRUE), function(o) list(id = if (o$ref) "local" else paste0("L_", o$id), col = o$id, value = o$keff, build = function() gl_make_P(C, o$keff, o$cap)))
  }
  for (o in ops) { t1 <- Sys.time(); r <- pa_pt_vec(walk9(o$build()), TR); invisible(gc(verbose = FALSE))
    if (o$id == "local") { R$local <- r; ref_gate("local", "tcaCLR") } else {
      LAD[[o$id]] <- list(value = o$value, r = r)
      if (!is.null(scm)) gx[[length(gx) + 1L]] <- pa_gate(sprintf("co-membership %s vs %s R9 DoRothEA_AB raw %s", o$id, sf, o$col), r[2], scm[[o$col]])
      gx[[length(gx) + 1L]] <- pa_gate(sprintf("complexes %s vs %s R9 %s raw %s", o$id, sf, PA_CX[[ds]], o$col), r[3], scx[[o$col]]) }
    say(sprintf("%s: TF-to-gene %.4f, co-membership %.4f, complexes %.4f (%.0f s, peak RSS %.1f GB)", o$id, r[1], r[2], r[3], as.numeric(difftime(Sys.time(), t1, units = "secs")), gl_vmhwm_gb())) }
  if (fam == "local") rm(C)
}

## ---- gate, then points ---------------------------------------------------------------------------------------------------------------------------------
pa_gate_finish(do.call(rbind, gx), ds, tag, say)
new <- setdiff(names(R), c("CLR", "local", "V2"))   # gate-only points (CLR, local, V2) are written by pa_human.R
rows <- lapply(new, function(a) pa_hrow(ds, a, PA_LABEL[[a]], PA_FAMILY[[a]], "", NA_real_, R[[a]], src))
gr <- if (fam == "global") "global-temperature ladder" else "local width ladder"
rows <- c(rows, lapply(names(LAD), function(id) { v <- LAD[[id]]$value
  pa_hrow(ds, id, if (fam == "local") sprintf("Local width ladder, effective partners %g", v) else sprintf("Global-temperature ladder, log2 temperature %+.1f", log2(v)), gr, gr, v, LAD[[id]]$r, src) }))
P <- pa_hfinish(do.call(rbind, rows), TR); gl_wcsv(P, file.path(O$out, sprintf("points_%s.csv", tag)))
print(P[, c("method_id", "tf_gene_aupr_over_base", "comembership_aupr_over_base", "complexes_aupr_over_base")], digits = 4, row.names = FALSE)
say(sprintf("done: %d points, %.0f s, peak RSS %.2f GB", nrow(P), as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb()))
