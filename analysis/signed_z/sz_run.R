#!/usr/bin/env Rscript
# Signed first score and empirical-distribution z (docs/plans/signed_z_and_ecdf_plan.md + amendment 1). Exploratory; spent truths; B. subtilis not touched.
# One dataset: continuity arms first (must reproduce the stored bridging-check scores, gate), then the eight arms and three comparators; effective partners; cache of the
# pair scores on the truth pairs for the bootstrap (sz_boot.R). Operators, walk and read-outs are the existing code (bc_run.R paths); the truth block is bc_run.R's.
#   Rscript analysis/signed_z/sz_run.R --ds m3d|ecomac|k562|hepg2|yeast|kemmeren [--mode full|smoke] [--threads 8] [--out results/signed_z]
source("analysis/pareto/pa_lib.R"); source("analysis/popularity_dial/pd_lib.R"); source("analysis/human_truths.R"); source("analysis/signed_z/sz_lib.R")
O <- gl_options(commandArgs(TRUE), list(ds = "", mode = "full", threads = 8L, out = "results/signed_z")); ds <- O$ds
stopifnot(ds %in% c("m3d", "ecomac", "k562", "hepg2", "yeast", "kemmeren"), O$mode %in% c("full", "smoke"))
dir.create(O$out, recursive = TRUE, showWarnings = FALSE); T0 <- Sys.time(); human <- ds %in% c("k562", "hepg2"); ecoli <- ds %in% c("m3d", "ecomac")
sfx <- if (O$mode == "full") "" else "_smoke"
say <- gl_say(file.path(O$out, sprintf("run_%s%s.log", ds, sfx)))
stopifnot(all(utils::read.csv(file.path(O$out, "gate_synthetic.csv"))$pass))
none <- stats::setNames(character(0), character(0))
## ---- truths (the block of analysis/bridging_check/bc_run.R) ------------------------------------------------------------------------------------------
if (ecoli) {
  D <- hc_data(ds, 0L, FALSE); X <- D$X; D$X <- NULL; G <- D$G; U <- D$U; u <- D$edge$SC; pl <- D$pooled$SC; genes <- D$genes
  rs <- pa_restrict(u, G); E <- list(i = u$i[rs], j = u$j[rs], label = u$label[rs]); E$pidx <- pa_pidx(E$i, E$j); tfs <- u$tfs
  Ec <- sb_load_ecoli(ds); stopifnot(identical(Ec$genes, genes)); reg <- Ec$bench$SC$reg; grp <- reg$members; cp <- comembership_pairs(reg, Ec$bench$SC$operon, genes); rm(Ec)
  pt <- function(v) c(pa_ratio(v[E$pidx], E$label), pa_ratio(v[pl$pidx], pl$label), NA_real_); cmname <- "RegulonDB regulons (strong, confirmed), same-operon pairs removed"; tfname <- "RegulonDB strong and confirmed"
} else if (human) {
  D <- wl_load(ds); X <- D$X; D$X <- NULL; G <- D$G; U <- D$U; genes <- D$genes; TR <- pa_human_truths(ds, D, say); E <- TR$e; pl <- TR$pl; tfs <- TR$un$tfs
  reg <- dorothea_sets(genes, c("A", "B")); grp <- reg$members; cp <- comembership_pairs(reg, none, genes)
  pt <- function(v) pa_pt_vec(v, TR); cmname <- "DoRothEA A-B regulons"; tfname <- "DoRothEA A-B"
} else {
  D <- wl_load(ds); X <- D$X; D$X <- NULL; G <- D$G; U <- D$U; genes <- D$genes
  un <- v2e_universe("DREAM5_net4", genes); rs <- un$primary; E <- list(i = un$i[rs], j = un$j[rs], label = un$label[rs]); E$pidx <- pa_pidx(E$i, E$j); tfs <- un$tfs; pl <- D$pooled$complexes_main
  spec <- GT[[WLD[[ds]]$gt]]
  if (ds == "yeast") { dd <- "docs/complex_confirm_selections"; tc_hash_guard(file.path(dd, "yeast_complexes.sha256"), c("yeast_complexes_members.tsv", "yeast_complexes_excluded_pairs.tsv"))
    tr <- tc_read_truth(file.path(dd, "yeast_complexes_members.tsv"), file.path(dd, "yeast_complexes_excluded_pairs.tsv")); Tm0 <- tc_build_truths(tr, genes, "net4")$main
  } else { tc_hash_guard(file.path(spec$dir, spec$sha), c(spec$members, spec$excluded)); tr <- tc_read_truth(file.path(spec$dir, spec$members), file.path(spec$dir, spec$excluded)); Tm0 <- tc_build_truths(tr, genes, "plan")$main }
  grp <- Tm0$sets; cp <- Tm0; rm(Tm0, tr)
  pt <- function(v) c(pa_ratio(v[E$pidx], E$label), pa_ratio(v[pl$pidx], pl$label), NA_real_)
  cmname <- if (ds == "yeast") "Complex Portal yeast complexes (merged)" else "CYC2008 complexes"; tfname <- "DREAM5 network 4 gold standard"
}
k1 <- pa_pidx(pmin(cp$i, cp$j), pmax(cp$i, cp$j)); mm <- match(pl$pidx, k1)
stopifnot(length(k1) == length(pl$pidx), !anyNA(mm), all(as.integer(cp$label[mm]) == as.integer(pl$label)))
say(sprintf("%s: %d genes, mode %s; TF-to-gene %d pairs, %d positive, %d regulator blocks; co-membership %d pairs, %d positive, %d groups", ds, G, O$mode, length(E$label), sum(E$label), length(tfs), length(pl$label), sum(pl$label), length(grp)))
isTF <- logical(G); isTF[tfs] <- TRUE; own <- ifelse(isTF[E$i], E$i, E$j); ownpos <- match(own, tfs); stopifnot(!anyNA(ownpos))
n_reg_pos <- length(unique(ownpos[E$label == 1L]))
pos_rows <- which(pl$label == 1L); rr <- vector("list", length(grp)); gg <- vector("list", length(grp))
for (g in seq_along(grp)) { m <- sort(unique(grp[[g]])); if (length(m) < 2L) next; ix <- which(upper.tri(matrix(TRUE, length(m), length(m))), arr.ind = TRUE)
  key <- pa_pidx(m[ix[, 1]], m[ix[, 2]]); r <- match(key, pl$pidx); ok <- !is.na(r); rr[[g]] <- r[ok]; gg[[g]] <- rep.int(g, sum(ok)) }
rr <- unlist(rr); gg <- unlist(gg); stopifnot(all(pl$label[rr] == 1L), all(pos_rows %in% rr)); o <- order(rr); rr <- rr[o]; gg <- gg[o]; rm(o)
sigs <- vapply(split(gg, rr), function(z) paste(z, collapse = ","), ""); stopifnot(identical(as.integer(names(sigs)), pos_rows))
usig <- unique(sigs); sig_of_pos <- match(sigs, usig); K <- length(grp); Kp <- max(lengths(strsplit(usig, ",", fixed = TRUE)))
Mp <- matrix(K + 1L, length(usig), Kp); sl <- strsplit(usig, ",", fixed = TRUE); for (k in seq_along(sl)) { v <- as.integer(sl[[k]]); Mp[k, seq_along(v)] <- v }
genes_in <- sort(unique(unlist(grp))); gl_l <- lapply(genes_in, function(a) integer(0)); gi_pos <- integer(G); gi_pos[genes_in] <- seq_along(genes_in)
for (g in seq_along(grp)) for (a in unique(grp[[g]])) gl_l[[gi_pos[a]]] <- c(gl_l[[gi_pos[a]]], g)
Kg <- max(lengths(gl_l)); Mg <- matrix(K + 1L, length(genes_in), Kg); for (k in seq_along(gl_l)) Mg[k, seq_along(gl_l[[k]])] <- gl_l[[k]]
stopifnot(all(pl$i %in% genes_in), all(pl$j %in% genes_in)); tf_names <- genes[tfs]; group_names <- names(grp); rm(rr, gg, sigs, sl, gl_l, cp); invisible(gc(verbose = FALSE))
## ---- fit and helpers -----------------------------------------------------------------------------------------------------------------------------------
f <- gl_fit(X, O$threads); C <- f$clr_scores; M <- f$mi; f$release(); rm(X, f); invisible(gc(verbose = FALSE))
say(sprintf("fit done (peak RSS %.1f GB); mutual information symmetric: %s", gl_vmhwm_gb(), isSymmetric(unname(M))))
VT <- list(); VC <- list(); PTS <- list(); EFF <- list(); Z_INFO <- list()
keep <- function(id, v, quiet = FALSE) { v[!is.finite(v)] <- 0; PTS[[id]] <<- pt(v); VT[[id]] <<- v[E$pidx]; VC[[id]] <<- v[pl$pidx]
  if (!quiet) say(sprintf("%-26s TF-to-gene %.6f co-membership %.6f Q %.4f", id, PTS[[id]][1], PTS[[id]][2], PTS[[id]][1] * PTS[[id]][2])) }
symlog_vec <- function(Pt) {   # symmetrised-log read-out, the lines of su_run.R (= sl_run.R S5a / S5x), unchanged
  L <- log(Pt); L[!is.finite(L)] <- NA_real_; diag(L) <- NA_real_; fin <- !is.na(L)
  A1 <- L; A1[!fin] <- 0; nn <- fin + t(fin); a <- (A1 + t(A1)) / nn; a[nn == 0] <- NA_real_; mn <- min(a, na.rm = TRUE); a[is.na(a)] <- mn - 1; rm(A1, nn, fin, L)
  Zs <- gl_zmat(exp(a)); Sx <- (Zs + t(Zs)) / sqrt(2); diag(Sx) <- 0; v <- Sx[U$ut]; rm(Zs, a, Sx); v }
sets_of <- function(Tm) lapply(seq_len(nrow(Tm$idx)), function(g) { x <- Tm$idx[g, ]; sort(x[!is.na(x)]) })
SETS_CLIP <- NULL
eff_stats <- function(id, e, Tm, tau) { n <- rowSums(!is.na(Tm$idx))
  EFF[[id]] <<- data.frame(dataset = ds, arm = id, width = tau, mean_effective_partners = mean(e), q10 = unname(stats::quantile(e, 0.1)), q25 = unname(stats::quantile(e, 0.25)), median = stats::median(e),
    q75 = unname(stats::quantile(e, 0.75)), q90 = unname(stats::quantile(e, 0.9)), max = max(e), n_genes = G, n_genes_fewer_than_50_candidates = sum(n < 50), n_genes_no_candidate = sum(n == 0),
    share_partner_sets_differing_from_clipped = mean(!mapply(identical, sets_of(Tm), SETS_CLIP)), stringsAsFactors = FALSE) }
unit_arm <- function(id, Tm, tau, quiet = FALSE) {   # one global width, sign kept at the read-out
  eff_stats(id, gt_effv(Tm, tau), Tm, tau); P <- gt_make_P(Tm, tau)
  gl_walk(P, GTL$t_fixed, function(t, Pt) { Z <- gl_zmat(Pt); v <- pd_vecs(Z, U)$no; rm(Z); keep(id, v, quiet) }); rm(P); invisible(gc(verbose = FALSE)) }
local_arm <- function(id, S, Tm, quiet = FALSE) {   # 10 effective partners per gene, symmetrised-log read-out
  A <- gl_operator_A(S, HCE$keff, HCE$cap); has <- rowSums(!is.na(Tm$idx)) > 0
  e <- exp(-rowSums(A * log(pmax(A, 1e-300))))[has]; eff_stats(id, e, Tm, NA_real_)
  P <- Matrix::Diagonal(G, 1 - GL$alpha) + GL$alpha * Matrix::Matrix(A, sparse = TRUE); rm(A)   # = gl_make_P
  gl_walk(P, HCE$t, function(t, Pt) keep(id, symlog_vec(Pt), quiet)); rm(P); invisible(gc(verbose = FALSE)) }
stouffer <- function(Z) { S <- (Z + t(Z)) * (1 / sqrt(2)); diag(S) <- 0; S }
## ---- continuity arms (clipped first score): gate before anything else is read --------------------------------------------------------------------------
Tm <- gt_topmat(C); SETS_CLIP <- sets_of(Tm)
keep("clr_stouffer_clipped", C[U$ut], TRUE); unit_arm("unit_clipped_first", Tm, 1, TRUE); local_arm("local_symlog_clipped_first", C, Tm, TRUE); rm(Tm); invisible(gc(verbose = FALSE))
BS <- utils::read.csv("results/bridging_check/scores.csv", stringsAsFactors = FALSE); gate <- list(); nm <- c("TF-to-gene", "co-membership", "complexes")
for (p in list(c("unit_clipped_first", "A1"), c("local_symlog_clipped_first", "A5"), c("clr_stouffer_clipped", "A3"))) {
  s <- BS[BS$dataset == ds & BS$arm == p[2], ]; stopifnot(nrow(s) == 1L); ex <- c(s$tf_gene_aupr_over_base, s$comembership_aupr_over_base, s$complexes_aupr_over_base)
  for (k in seq_len(if (human) 3 else 2)) gate[[length(gate) + 1L]] <- data.frame(dataset = ds, check = paste(p[1], "vs stored bridging check -", nm[k]), recomputed = PTS[[p[1]]][k], expected = ex[k], tol = 1e-6, rel_diff = abs(PTS[[p[1]]][k] / ex[k] - 1)) }
g <- do.call(rbind, gate); g$pass <- is.finite(g$rel_diff) & g$rel_diff <= g$tol; gl_wcsv(g, file.path(O$out, sprintf("gate_continuity_%s%s.csv", ds, sfx)))
if (!all(g$pass)) { print(g, digits = 10); say("CONTINUITY GATE FAILED: nothing else is computed"); quit(status = 1) }
say(sprintf("CONTINUITY GATE PASSED: %d checks, max relative diff %.3g (peak RSS %.1f GB)", nrow(g), max(g$rel_diff), gl_vmhwm_gb()))
## ---- normal z: comparators and the two co-primaries ----------------------------------------------------------------------------------------------------
Zn <- sz_normal_z(M)
chk <- max(abs(stouffer(pmax(Zn, 0)) - C)); stopifnot(chk < 1e-9); rm(C)   # clipping this z gives the package's score
say(sprintf("clipping the normal z reproduces the package score: max abs diff %.3g", chk))
keep("clr_euclidean", sqrt(pmax(Zn[U$ut], 0)^2 + pmax(Zn[U$utT], 0)^2))
S <- stouffer(Zn); rm(Zn); keep("clr_stouffer_signed", S[U$ut])
Tm <- gt_topmat(S); target <- mean(gt_effv(Tm, 1)); unit_arm("unit_signed", Tm, 1); local_arm("local_symlog_signed", S, Tm); rm(S, Tm); invisible(gc(verbose = FALSE))
say(sprintf("normal z done: mean effective partners at unit width %.3f (peak RSS %.1f GB)", target, gl_vmhwm_gb()))
matched <- function(Tm) { tau <- gt_tau_for_eff(Tm, target); stopifnot(abs(mean(gt_effv(Tm, tau)) / target - 1) < 1e-6); tau }
## ---- empirical z ------------------------------------------------------------------------------------------------------------------------------------
Ze <- sz_emp_z(M); S <- stouffer(Ze); rm(Ze); Tm <- gt_topmat(S)
unit_arm("emp_unit", Tm, 1); tau <- matched(Tm); unit_arm("emp_matched", Tm, tau); local_arm("emp_local_symlog", S, Tm); rm(S, Tm); invisible(gc(verbose = FALSE))
say(sprintf("empirical z done: matched width %.4f (peak RSS %.1f GB)", tau, gl_vmhwm_gb()))
## ---- smoothed and leave-one-out adaptive smoothed z ----------------------------------------------------------------------------------------------------
set.seed(1); gate_genes <- sort(sample.int(G, 200L)); zg <- list()
for (kind in c("smooth", "adaptive")) {
  t1 <- Sys.time(); Zk <- if (kind == "smooth") sz_smooth_z(M, O$threads) else sz_adaptive(M, O$threads)
  secs <- as.numeric(difftime(Sys.time(), t1, units = "secs"))
  t1 <- Sys.time(); gz <- sz_gate_z(M, Zk, if (kind == "smooth") sz_smooth_exact else sz_adaptive_exact, gate_genes)
  zg[[kind]] <- data.frame(dataset = ds, z = kind, n_genes = gz[["n_genes"]], n_entries_z_above_2 = gz[["n_entries"]], max_abs_diff = gz[["max_abs_diff"]], tol = 0.01, pass = gz[["max_abs_diff"]] <= 0.01,
    bandwidth_fallbacks = attr(Zk, "fallback"), median_bandwidth = stats::median(attr(Zk, "h")), max_z = max(Zk), share_entries_z_above_2 = sum(Zk > 2) / (G * (G - 1)), seconds_compute = secs, seconds_gate = as.numeric(difftime(Sys.time(), t1, units = "secs")))
  print(zg[[kind]], row.names = FALSE); gl_wcsv(do.call(rbind, zg), file.path(O$out, sprintf("gate_z_%s%s.csv", ds, sfx)))
  if (!zg[[kind]]$pass) { say(paste("Z ACCURACY GATE FAILED:", kind)); quit(status = 1) }
  S <- stouffer(Zk); rm(Zk); invisible(gc(verbose = FALSE)); Tm <- gt_topmat(S); rm(S); tau <- matched(Tm)
  if (kind == "smooth") { unit_arm("smooth_unit", Tm, 1); unit_arm("smooth_matched", Tm, tau) } else unit_arm("adaptive_matched", Tm, tau)
  rm(Tm); invisible(gc(verbose = FALSE)); say(sprintf("%s z done: matched width %.4f (peak RSS %.1f GB)", kind, tau, gl_vmhwm_gb())) }
## ---- original kernel-density CLR (archival comparator) -------------------------------------------------------------------------------------------------
A <- sz_clrm_kde(M, O$threads); rm(M); invisible(gc(verbose = FALSE))
kde <- data.frame(dataset = ds, pairs_from_minus_infinity = attr(A, "n_minus_inf"), pairs_positive_set_to_zero = attr(A, "n_positive"), rows_bandwidth_fallback = attr(A, "n_bw_fallback"), pairs_at_top_score_zero = sum(A[U$ut] == 0))
gl_wcsv(kde, file.path(O$out, sprintf("kde_%s%s.csv", ds, sfx))); print(kde, row.names = FALSE); keep("clr_kde", A[U$ut]); rm(A)
## ---- outputs ------------------------------------------------------------------------------------------------------------------------------------------
ids <- c("unit_signed", "local_symlog_signed", "emp_unit", "emp_matched", "emp_local_symlog", "smooth_unit", "smooth_matched", "adaptive_matched", "clr_stouffer_signed", "clr_euclidean", "clr_kde",
         "unit_clipped_first", "local_symlog_clipped_first", "clr_stouffer_clipped")
stopifnot(setequal(ids, names(PTS)))
SC <- do.call(rbind, lapply(ids, function(a) data.frame(dataset = ds, arm = a, tf_gene_aupr_over_base = PTS[[a]][1], comembership_aupr_over_base = PTS[[a]][2], complexes_aupr_over_base = PTS[[a]][3], Q = PTS[[a]][1] * PTS[[a]][2], stringsAsFactors = FALSE)))
gl_wcsv(SC, file.path(O$out, sprintf("scores_%s%s.csv", ds, sfx))); gl_wcsv(do.call(rbind, EFF), file.path(O$out, sprintf("effective_partners_%s%s.csv", ds, sfx)))
CA <- list(ds = ds, G = G, ids = ids, tf = list(label = E$label, ownpos = ownpos, n_tf = length(tfs), n_reg_pos = n_reg_pos, names = tf_names, V = VT[ids]),
           co = list(label = as.integer(pl$label), i = pl$i, j = pl$j, pos_rows = pos_rows, sig_of_pos = sig_of_pos, Mp = Mp, genes_in = genes_in, Mg = Mg, K = K, names = group_names, V = VC[ids]), points = PTS[ids])
tmp <- file.path(O$out, sprintf("cache_%s%s.rds.part", ds, sfx)); saveRDS(CA, tmp); file.rename(tmp, file.path(O$out, sprintf("cache_%s%s.rds", ds, sfx)))
say(sprintf("done: %.0f s, peak RSS %.2f GB", as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb()))
