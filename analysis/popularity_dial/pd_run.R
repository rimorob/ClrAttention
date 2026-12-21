#!/usr/bin/env Rscript
# Popularity dial (docs/plans/popularity_dial_plan.md). DESCRIPTIVE; spent truths; nothing selected; B. subtilis not touched.
# Operators, walk, read-out arithmetic and scorers are the existing code (analysis/symlog_unit_cell/su_run.R path); the new code is the stationary vector and the column scaling.
#   Rscript analysis/popularity_dial/pd_run.R --ds m3d|ecomac|k562|hepg2 [--mode full|gate] [--threads 8] [--tag ""] [--out results/popularity_dial]
source("analysis/pareto/pa_lib.R"); source("analysis/popularity_dial/pd_lib.R")
O <- gl_options(commandArgs(TRUE), list(ds = "", mode = "full", threads = 8L, tag = "", out = "results/popularity_dial")); ds <- O$ds
stopifnot(ds %in% c("m3d", "ecomac", "k562", "hepg2"), O$mode %in% c("full", "gate")); dir.create(O$out, recursive = TRUE, showWarnings = FALSE); T0 <- Sys.time(); human <- ds %in% c("k562", "hepg2"); full <- O$mode == "full"
say <- gl_say(file.path(O$out, sprintf("run_%s%s.log", ds, O$tag)))
if (!human) {
  D <- hc_data(ds, 0L, FALSE); X <- D$X; D$X <- NULL; G <- D$G; U <- D$U; u <- D$edge$SC; pl <- D$pooled$SC
  rs <- pa_restrict(u, G); eI <- u$i[rs]; eJ <- u$j[rs]; ey <- u$label[rs]; e_pidx <- pa_pidx(eI, eJ)
  pt <- function(v) c(pa_ratio(v[e_pidx], ey), pa_ratio(v[pl$pidx], pl$label), NA_real_); SETS <- list(tf_gene = e_pidx, comembership = pl$pidx)
} else {
  D <- wl_load(ds); X <- D$X; D$X <- NULL; G <- D$G; U <- D$U; TR <- pa_human_truths(ds, D, say); pt <- function(v) pa_pt_vec(v, TR); SETS <- list(tf_gene = TR$e$pidx, comembership = TR$pl$pidx, complexes = TR$cx$pidx) }
SETS$union <- sort(unique(unlist(SETS))); say(sprintf("%s: %d genes, mode %s, %d threads", ds, G, O$mode, O$threads))
f <- gl_fit(X, O$threads); C <- f$clr_scores; f$release(); rm(X, f); invisible(gc(verbose = FALSE))
rowmaxC <- vapply(seq_len(G), function(i) max(C[i, -i]), 0)                       # largest off-diagonal entry of each row of the first CLR score
Tm <- gt_topmat(C); diag(C) <- 0; Ploc <- gl_make_P(C, HCE$keff, HCE$cap); rm(C); invisible(gc(verbose = FALSE))   # order as su_run.R
Pg <- gt_make_P(Tm, 1); rm(Tm); invisible(gc(verbose = FALSE))                      # log2 tau = 0
ATT <- list(local = list(P = Ploc, depth = HCE$t, label = "local"), unit = list(P = Pg, depth = GTL$t_fixed, label = "unit temperature")); rm(Ploc, Pg)
## ---- stationary vectors ----------------------------------------------------------------------------------------------------------------------------
PI <- list(); CONV <- list()
for (a in names(ATT)) { t1 <- Sys.time(); r <- pd_pi_direct(ATT[[a]]$P); PI[[a]] <- r$pi; ATT[[a]]$inA <- (Matrix::colSums(ATT[[a]]$P) - 0.5) / 0.5; t2 <- Sys.time()
  pw <- if (full) pd_pi(ATT[[a]]$P, maxit = 300000L) else list(iterations = NA_integer_, converged = NA, final_change = NA_real_, rate = NA_real_, error_bound = NA_real_, pi = r$pi)   # (full mode only) power iteration from the uniform start, recorded as a cross-check (and as the record that it is too slow for unit temperature)
  CONV[[a]] <- data.frame(dataset = ds, attention = ATT[[a]]$label, method = r$method, residual_L1 = r$residual, n_closed_classes = r$n_closed_classes, largest_closed_class = r$largest_closed_class, n_transient_genes = r$n_transient, n_genes_pi_zero = r$n_pi_zero,
    eigs_max_abs_diff_largest_class = r$eigs_max_abs_diff_largest_class, seconds_direct = as.numeric(difftime(t2, t1, units = "secs")), power_iterations = pw$iterations, power_converged_1e12 = pw$converged, power_final_change_L1 = pw$final_change, power_contraction_rate = pw$rate,
    power_error_bound = pw$error_bound, power_vs_direct_max_abs_diff = max(abs(pw$pi - r$pi)), power_vs_direct_L1 = sum(abs(pw$pi - r$pi)), stringsAsFactors = FALSE)
  say(sprintf("pi %s: %s, residual %.2e, closed classes %d (largest %d), transient %d, pi = 0 for %d genes, eigs diff %.2e; power iteration (cap 300000): %d iterations, converged %s, final change %.2e, rate %.7f, max abs diff to direct %.2e", a, r$method, r$residual, r$n_closed_classes, r$largest_closed_class, r$n_transient, r$n_pi_zero,
    r$eigs_max_abs_diff_largest_class, pw$iterations, pw$converged, pw$final_change, pw$rate, max(abs(pw$pi - r$pi)))); rm(pw) }
CONV <- do.call(rbind, CONV); gl_wcsv(CONV, file.path(O$out, sprintf("pi_convergence_%s%s.csv", ds, O$tag)))
if (full) gl_wcsv(data.frame(gene_index = seq_len(G), pi_local = PI$local, pi_unit_temperature = PI$unit), file.path(O$out, sprintf("pi_%s%s.csv", ds, O$tag)))
## ---- walk: dial cells, gate vectors, diagnostics (one callback per attention rule) ------------------------------------------------------------------
symlog_vec <- function(Pt) {   # symmetrised-log read-out, the lines of su_run.R (= sl_run.R S5a / S5x), unchanged
  L <- log(Pt); L[!is.finite(L)] <- NA_real_; diag(L) <- NA_real_; fin <- !is.na(L)
  A1 <- L; A1[!fin] <- 0; nn <- fin + t(fin); a <- (A1 + t(A1)) / nn; a[nn == 0] <- NA_real_; mn <- min(a, na.rm = TRUE); a[is.na(a)] <- mn - 1; rm(A1, nn, fin, L)
  Zs <- gl_zmat(exp(a)); Sx <- (Zs + t(Zs)) / sqrt(2); diag(Sx) <- 0; v <- Sx[U$ut]; rm(Zs, a, Sx); v }
ALPHAS <- if (full) c(0, 0.5, 1) else c(0, 0.5); CELLS <- list(); GATEPT <- list(); G2 <- list(); DIAG <- list()
for (a in names(ATT)) {
  gl_walk(ATT[[a]]$P, ATT[[a]]$depth, function(t, Pt) {
    pi <- PI[[a]]; lpi <- ifelse(pi > 0, log(pi), NA_real_); keepv <- NULL
    for (al in ALPHAS) {
      Q <- pd_scale(Pt, pi, al); nf <- !is.finite(Q); diag(nf) <- FALSE; unr <- sum(nf) / (G * (G - 1)); rm(nf)
      Z <- gl_zmat(Q); rm(Q); V <- pd_vecs(Z, U)
      if (al == 0) { rc <- pd_rowcor(Z, Pt, pi); GATEPT[[paste0(a, "_reg")]] <<- pt(V$yes) }
      rm(Z); invisible(gc(verbose = FALSE))
      for (cl in c("yes", "no")) { if (!full && !(al == 0 || cl == "no")) next
        r <- pt(V[[cl]]); CELLS[[length(CELLS) + 1L]] <<- data.frame(dataset = ds, attention = ATT[[a]]$label, alpha = al, clip = cl, tf_gene = r[1], comembership = r[2], complexes = r[3], unreachable_share = unr, n_genes_pi_zero = sum(pi == 0), stringsAsFactors = FALSE) }
      if (al == 0.5) keepv <- V$no; rm(V); say(sprintf("%s alpha %.1f done (peak RSS %.1f GB)", a, al, gl_vmhwm_gb())) }
    ## G2: dial (alpha 0.5, no clip) against the symmetrised-log read-out of the same walk
    sv <- symlog_vec(Pt); GATEPT[[paste0(a, "_sl")]] <<- pt(sv)
    for (s in c(names(SETS), "all_pairs")) { ix <- if (s == "all_pairs") NULL else SETS[[s]]; x <- if (is.null(ix)) keepv else keepv[ix]; y <- if (is.null(ix)) sv else sv[ix]
      G2[[length(G2) + 1L]] <<- data.frame(dataset = ds, attention = ATT[[a]]$label, pair_set = s, n_pairs = length(x), pearson = stats::cor(x, y), spearman = if (s == "all_pairs") NA_real_ else stats::cor(x, y, method = "spearman"), stringsAsFactors = FALSE) }
    rm(keepv, sv); invisible(gc(verbose = FALSE))
    ## truth-free diagnostics
    pa <- Pt[U$ut]; pb <- Pt[U$utT]; both <- pa > 0 & pb > 0; npair <- length(pa); sh_both <- sum(both) / npair; sh_one <- sum(xor(pa > 0, pb > 0)) / npair; sh_none <- sum(pa == 0 & pb == 0) / npair
    ok <- both & is.finite(lpi[U$ri]) & is.finite(lpi[U$cj]); d1 <- log(pa[ok]) - log(pb[ok]); d2 <- lpi[U$cj[ok]] - lpi[U$ri[ok]]; rm(pa, pb, both)
    pos <- is.finite(lpi); inA <- ATT[[a]]$inA
    DIAG[[a]] <<- data.frame(dataset = ds, attention = ATT[[a]]$label, n_genes = G, n_pairs_both_ways_used = length(d1), asym_vs_logpi_pearson = stats::cor(d1, d2), asym_vs_logpi_spearman = stats::cor(d1, d2, method = "spearman"), asym_vs_logpi_slope = stats::cov(d1, d2) / stats::var(d2),
      sd_log_pi = stats::sd(lpi[pos]), log_pi_p01 = unname(stats::quantile(lpi[pos], 0.01)), log_pi_p99 = unname(stats::quantile(lpi[pos], 0.99)), log_pi_median = stats::median(lpi[pos]),
      logpi_vs_rowmax_clr_pearson = stats::cor(lpi[pos], rowmaxC[pos]), logpi_vs_rowmax_clr_spearman = stats::cor(lpi[pos], rowmaxC[pos], method = "spearman"),
      logpi_vs_in_attention_pearson = stats::cor(lpi[pos], inA[pos]), logpi_vs_in_attention_spearman = stats::cor(lpi[pos], inA[pos], method = "spearman"),
      share_pairs_reachable_both_ways = sh_both, share_pairs_reachable_one_way_only = sh_one, share_pairs_reachable_neither_way = sh_none,
      mean_within_row_cor_z_logpi = rc[["mean"]], n_rows_within_row_cor = rc[["n_rows"]], stringsAsFactors = FALSE)
    rm(d1, d2, ok); invisible(gc(verbose = FALSE)) })
  ATT[[a]]$P <- NULL; invisible(gc(verbose = FALSE)); say(sprintf("%s done (peak RSS %.1f GB)", a, gl_vmhwm_gb())) }
## ---- gates ------------------------------------------------------------------------------------------------------------------------------------------
SP <- utils::read.csv(file.path(PA$out, "pareto_points.csv"), stringsAsFactors = FALSE); SU <- utils::read.csv(sprintf("results/symlog_unit_cell/points_%s.csv", ds), stringsAsFactors = FALSE)
stored <- function(id) { p <- if (id == "G_T+0.00_symlog") SU else SP[SP$dataset == ds & SP$method_id == id, ]; stopifnot(nrow(p) == 1L); c(p$tf_gene_aupr_over_base, p$comembership_aupr_over_base, if (human) p$complexes_aupr_over_base else NA_real_) }
nm <- c("TF-to-gene", "co-membership", "complexes"); gate <- list()
for (z in list(c("local_reg", "local", "G1a alpha 0, clip yes, local vs stored local"), c("unit_reg", "G_T+0.00", "G1b alpha 0, clip yes, unit temperature vs stored G_T+0.00"),
               c("local_sl", "symlog", "G1c symmetrised-log read-out, local vs stored symlog"), c("unit_sl", "G_T+0.00_symlog", "G1c symmetrised-log read-out, unit temperature vs stored G_T+0.00_symlog"))) {
  s <- stored(z[2]); for (k in 1:(if (human) 3 else 2)) gate[[length(gate) + 1L]] <- pa_gate(paste(z[3], "-", nm[k]), GATEPT[[z[1]]][k], s[k]) }
g <- do.call(rbind, gate); g$abs_diff <- abs(g$recomputed - g$expected); g$pass <- is.finite(g$abs_diff) & g$abs_diff <= g$tol; g$dataset <- ds; print(g, digits = 12, row.names = FALSE)
G2 <- do.call(rbind, G2); G2$criterion_met <- ifelse(G2$pair_set == "union", G2$pearson >= 0.99 & G2$spearman >= 0.99, NA); print(G2, digits = 6, row.names = FALSE)
gl_wcsv(G2, file.path(O$out, sprintf("gate_g2_%s%s.csv", ds, O$tag))); gl_wcsv(do.call(rbind, DIAG), file.path(O$out, sprintf("diagnostics_%s%s.csv", ds, O$tag)))
gl_wcsv(g, file.path(O$out, sprintf("gate_g1_%s%s.csv", ds, O$tag)))
if (!all(g$pass)) { say("GATE G1 FAILED: the dial cells are not written"); file.rename(file.path(O$out, sprintf("gate_g1_%s%s.csv", ds, O$tag)), file.path(O$out, sprintf("gate_g1_%s%s_FAILED.csv", ds, O$tag))); quit(status = 1) }
say(sprintf("GATE G1 PASSED: %d checks, max abs diff %.3g", nrow(g), max(g$abs_diff)))
if (full) { cells <- do.call(rbind, CELLS); gl_wcsv(cells, file.path(O$out, sprintf("cells_%s%s.csv", ds, O$tag))); print(cells, digits = 7, row.names = FALSE) }
say(sprintf("done: %.0f s, peak RSS %.2f GB", as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb()))
