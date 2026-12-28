#!/usr/bin/env Rscript
# Full-size scores of the final methods (docs/plans/method_refresh_plan.md). Exploratory; spent truths; B. subtilis not touched.
#   Rscript analysis/method_refresh/mr_run.R --ds m3d|... --threads 8 --out results/method_refresh
src <- readLines("analysis/signed_z/sz_run.R"); cut <- grep("^## ---- continuity arms", src); stopifnot(length(cut) == 1L)
eval(parse(text = src[seq_len(cut - 1L)])); stopifnot(O$out == "results/method_refresh"); source("analysis/method_refresh/mr_lib.R")
stopifnot(HCE$t == GTL$t_fixed, HCE$t == 9L, GL$alpha == 0.5)
EF <- list(); note <- function(id, A, w) { e <- mr_eff(A); q <- function(v) unname(stats::quantile(v, c(.1, .5, .9))); EF[[id]] <<- data.frame(dataset = ds, method = id, width_q10 = q(w + 0)[1], width_median = q(w)[2], width_q90 = q(w)[3], eff_q10 = q(e)[1], eff_median = q(e)[2], eff_q90 = q(e)[3]) }
note0 <- note; note <- function(id, A, w) if (anyNA(w)) note0(id, A, -1) else note0(id, A, w)
mr_methods(M, U, keep, symlog_vec, note)
## legacy comparators: clipped first score, top 50, positive partners only (since package 0.2.0 the fit returns signed scores, so the clip is applied here)
C <- mr_stouffer(pmax(sz_normal_z(M), 0)); rm(M); invisible(gc(verbose = FALSE))
Tm <- gt_topmat(C); P <- gt_make_P(Tm, 1); rm(Tm); gl_walk(P, 9L, function(t, Pt) keep("legacy_unit_clipped", pd_vecs(gl_zmat(Pt), U)$yes)); rm(P)
diag(C) <- 0; A <- gl_finish_A(clr:::.softmax_rows(C, keff = HCE$keff, cap = as.integer(HCE$cap), positive = TRUE)); rm(C); P <- Matrix::Diagonal(G, 1 - GL$alpha) + GL$alpha * Matrix::Matrix(A, sparse = TRUE); rm(A); gl_walk(P, 9L, function(t, Pt) keep("legacy_local_registered", wl_tca_vec(Pt, U))); rm(P); invisible(gc(verbose = FALSE))
rd <- function(f, d = NULL) { x <- utils::read.csv(f, stringsAsFactors = FALSE); x[x$dataset == ds, ] }
AP <- rd(sprintf("results/all_partners/scores_%s.csv", ds)); SZ <- rd(sprintf("results/signed_z/scores_%s.csv", ds)); BC <- rd("results/bridging_check/scores.csv")
gate <- do.call(rbind, Map(function(id, R, a) { s <- R[R$arm == a, ]; stopifnot(nrow(s) == 1L); ex <- c(s$tf_gene_aupr_over_base, s$comembership_aupr_over_base)
  data.frame(dataset = ds, method = id, metric = c("TF-to-gene", "co-membership"), recomputed = PTS[[id]][1:2], expected = ex, rel_diff = abs(PTS[[id]][1:2] / ex - 1)) },
  c("unit_all", "local_all", "clr_euclidean", "clr_stouffer_signed", "legacy_unit_clipped", "legacy_local_registered"), list(AP, AP, SZ, SZ, BC, BC), c("unit_all", "local_all", "clr_euclidean", "clr_stouffer_signed", "A2", "A4")))
gate$pass <- gate$rel_diff <= 1e-6; gl_wcsv(gate, file.path(O$out, sprintf("gate_%s.csv", ds))); if (!all(gate$pass)) { print(gate, digits = 10); say("GATE FAILED"); quit(status = 1) }
say(sprintf("GATE PASSED: max relative diff %.3g", max(gate$rel_diff)))
ids <- c("unit_all", "tail_all", "local_all", "clr_euclidean", "clr_stouffer_signed", "legacy_unit_clipped", "legacy_local_registered"); stopifnot(setequal(ids, names(PTS)))
gl_wcsv(do.call(rbind, lapply(ids, function(a) data.frame(dataset = ds, arm = a, tf_gene_aupr_over_base = PTS[[a]][1], comembership_aupr_over_base = PTS[[a]][2], Q = PTS[[a]][1] * PTS[[a]][2]))), file.path(O$out, sprintf("scores_%s.csv", ds)))
gl_wcsv(do.call(rbind, EF), file.path(O$out, sprintf("effective_partners_%s.csv", ds)))
CA <- list(ds = ds, G = G, ids = ids, tf = list(label = E$label, ownpos = ownpos, n_tf = length(tfs), n_reg_pos = n_reg_pos, names = tf_names, V = VT[ids]),
           co = list(label = as.integer(pl$label), i = pl$i, j = pl$j, pos_rows = pos_rows, sig_of_pos = sig_of_pos, Mp = Mp, genes_in = genes_in, Mg = Mg, K = K, names = group_names, V = VC[ids]), points = PTS[ids])
saveRDS(CA, file.path(O$out, sprintf("cache_%s.rds", ds)))
say(sprintf("done: %.0f s, peak RSS %.2f GB", as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb()))
