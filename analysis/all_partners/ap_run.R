#!/usr/bin/env Rscript
# Top-50 partners against every gene as a partner (docs/plans/all_partners_plan.md). Exploratory; spent truths; B. subtilis not touched.
# Truths, fit, read-outs and cache format are those of analysis/signed_z/sz_run.R, whose code up to its first scored arm is run unchanged.
#   Rscript analysis/all_partners/ap_run.R --ds m3d|ecomac|k562|hepg2|yeast|kemmeren --threads 8 --out results/all_partners
src <- readLines("analysis/signed_z/sz_run.R"); cut <- grep("^## ---- continuity arms", src); stopifnot(length(cut) == 1L)
eval(parse(text = src[seq_len(cut - 1L)])); stopifnot(O$out == "results/all_partners")
rm(C); S <- stouffer(sz_normal_z(M)); rm(M); invisible(gc(verbose = FALSE))
alpha <- GL$alpha; stopifnot(HCE$t == GTL$t_fixed, HCE$t == 9L)
ZERO <- list()
walk <- function(id, P, read) gl_walk(P, 9L, function(t, Pt) {
  off <- G * (G - 1); z <- sum(Pt == 0) - sum(diag(Pt) == 0); pz <- Pt[cbind(E$i, E$j)] == 0 & Pt[cbind(E$j, E$i)] == 0
  ZERO[[id]] <<- data.frame(dataset = ds, arm = id, share_exact_zero = z / off, tf_pairs_zero_both_ways = mean(pz), tf_positives_zero_both_ways = mean(pz[E$label == 1L]))
  keep(id, read(Pt)) })
read_unit <- function(Pt) pd_vecs(gl_zmat(Pt), U)$no
lazy_dense <- function(A) { P <- alpha * A; diag(P) <- diag(P) + (1 - alpha); P }
dense_A <- function(Tm, tau) { w <- gt_w(Tm, tau); w <- w / rowSums(w); A <- matrix(0, G, G); A[cbind(as.vector(row(Tm$idx)), as.vector(Tm$idx))] <- as.vector(w); A }
EFFA <- list(); eff <- function(id, e, tau) EFFA[[id]] <<- data.frame(dataset = ds, arm = id, width = tau, mean_effective_partners = mean(e), median = stats::median(e), q10 = unname(stats::quantile(e, 0.1)), q90 = unname(stats::quantile(e, 0.9)))
## unit width, top 50 (the operator of sz_run.R)
Tm <- gt_topmat(S); target <- mean(gt_effv(Tm, 1)); eff("unit_top50", gt_effv(Tm, 1), 1)
walk("unit_top50", gt_make_P(Tm, 1), read_unit); rm(Tm); invisible(gc(verbose = FALSE))
## every gene, unit width and matched width
idx <- matrix(0L, G, G - 1L); sc <- matrix(0, G, G - 1L)
for (g in seq_len(G)) { o <- seq_len(G)[-g]; idx[g, ] <- o; sc[g, ] <- S[g, o] }
All <- list(idx = idx, sc = sc, rowmax = apply(sc, 1, max)); rm(idx, sc)
eff("unit_all", gt_effv(All, 1), 1); walk("unit_all", lazy_dense(dense_A(All, 1)), read_unit); invisible(gc(verbose = FALSE))
tau <- gt_tau_for_eff(All, target); stopifnot(abs(mean(gt_effv(All, tau)) / target - 1) < 1e-6)
say(sprintf("matched width over every gene %.4f (target mean effective partners %.3f)", tau, target))
eff("unit_all_matched", gt_effv(All, tau), tau); walk("unit_all_matched", lazy_dense(dense_A(All, tau)), read_unit); rm(All); invisible(gc(verbose = FALSE))
## local width: 10 effective partners per gene, symmetrised-log
row_eff <- function(A) exp(-rowSums(A * log(pmax(A, 1e-300))))
A <- gl_operator_A(S, HCE$keff, HCE$cap); eff("local_top50", row_eff(A), NA_real_)
walk("local_top50", Matrix::Diagonal(G, 1 - alpha) + alpha * Matrix::Matrix(A, sparse = TRUE), symlog_vec); rm(A); invisible(gc(verbose = FALSE))
A <- gl_operator_A(S, HCE$keff, G - 1L); eff("local_all", row_eff(A), NA_real_)
walk("local_all", lazy_dense(A), symlog_vec); rm(A, S); invisible(gc(verbose = FALSE))
## gate: the two top-50 arms reproduce the stored signed-z scores
ST <- utils::read.csv(sprintf("results/signed_z/scores_%s.csv", ds), stringsAsFactors = FALSE); gate <- list()
for (p in list(c("unit_top50", "unit_signed"), c("local_top50", "local_symlog_signed"))) {
  s <- ST[ST$arm == p[2], ]; stopifnot(nrow(s) == 1L); ex <- c(s$tf_gene_aupr_over_base, s$comembership_aupr_over_base)
  gate[[p[1]]] <- data.frame(dataset = ds, arm = p[1], metric = c("TF-to-gene", "co-membership"), recomputed = PTS[[p[1]]][1:2], expected = ex, rel_diff = abs(PTS[[p[1]]][1:2] / ex - 1)) }
g <- do.call(rbind, gate); g$pass <- g$rel_diff <= 1e-6; gl_wcsv(g, file.path(O$out, sprintf("gate_%s.csv", ds)))
if (!all(g$pass)) { print(g, digits = 10); say("GATE FAILED"); quit(status = 1) }
say(sprintf("GATE PASSED: max relative diff %.3g", max(g$rel_diff)))
ids <- c("unit_top50", "unit_all_matched", "unit_all", "local_top50", "local_all"); stopifnot(setequal(ids, names(PTS)))
SC <- do.call(rbind, lapply(ids, function(a) data.frame(dataset = ds, arm = a, tf_gene_aupr_over_base = PTS[[a]][1], comembership_aupr_over_base = PTS[[a]][2], Q = PTS[[a]][1] * PTS[[a]][2])))
gl_wcsv(SC, file.path(O$out, sprintf("scores_%s.csv", ds))); gl_wcsv(do.call(rbind, EFFA), file.path(O$out, sprintf("effective_partners_%s.csv", ds))); gl_wcsv(do.call(rbind, ZERO), file.path(O$out, sprintf("zeros_%s.csv", ds)))
CA <- list(ds = ds, G = G, ids = ids, tf = list(label = E$label, ownpos = ownpos, n_tf = length(tfs), n_reg_pos = n_reg_pos, names = tf_names, V = VT[ids]),
           co = list(label = as.integer(pl$label), i = pl$i, j = pl$j, pos_rows = pos_rows, sig_of_pos = sig_of_pos, Mp = Mp, genes_in = genes_in, Mg = Mg, K = K, names = group_names, V = VC[ids]), points = PTS[ids])
saveRDS(CA, file.path(O$out, sprintf("cache_%s.rds", ds)))
say(sprintf("done: %.0f s, peak RSS %.2f GB", as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb()))
