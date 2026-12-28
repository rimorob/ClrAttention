#!/usr/bin/env Rscript
# Final methods on the profile subsets of the learning curves (same draws; docs/plans/method_refresh_plan.md). Options as lc_run.R, with --out results/method_refresh.
src <- readLines("analysis/learning_curves/lc_run.R"); a <- grep("^## ---- the five arms", src); b <- grep("^## ---- grid", src); stopifnot(length(a) == 1L, length(b) == 1L)
eval(parse(text = src[seq_len(a - 1L)])); stopifnot(O$out == "results/method_refresh", O$kind != "full"); source("analysis/signed_z/sz_lib.R"); source("analysis/method_refresh/mr_lib.R")
k <- grep("^symlog_vec <- function", src); eval(parse(text = src[k:(k + 3L)]))
STORED <- utils::read.csv("results/learning_curves/subset_scores.csv", stringsAsFactors = FALSE); STORED <- STORED[STORED$dataset == ds & STORED$kind == O$kind & STORED$arm == "A3", ]
arms <- function(Xs) { PTS <- list(); keep <- function(id, v) { v[!is.finite(v)] <- 0; PTS[[id]] <<- pt(v) }
  f <- gl_fit(Xs, O$threads); M <- f$mi; f$release(); keep("clr_stouffer_clipped", mr_stouffer(pmax(sz_normal_z(M), 0))[U$ut]); rm(f); mr_methods(M, U, keep, symlog_vec)
  s <- STORED[STORED$n == get("n", globalenv()) & STORED$rep == get("r", globalenv()), ]; stopifnot(nrow(s) == 1L)
  d <- max(abs(PTS$clr_stouffer_clipped / c(s$tf_gene_aupr_over_base, s$comembership_aupr_over_base) - 1)); if (d > 1e-6) stop("subset gate failed: relative difference ", d); PTS }
eval(parse(text = src[b:length(src)]))
