#!/usr/bin/env Rscript
# Stage A of docs/plans/depth_per_dataset_plan.md, one dataset: both co-primary operators at all depths; point scores, sink diagnostics, pair-score cache for the bootstrap.
# Gate: the t = 9 scores must reproduce results/signed_z point scores, else nothing is written but the gate table.
#   Rscript analysis/depth_per_dataset/dp_scores.R --ds yeast|kemmeren|m3d|ecomac|k562|hepg2 [--threads 8] [--out results/depth_per_dataset]
source("analysis/depth_per_dataset/dp_lib.R")
O <- gl_options(commandArgs(TRUE), list(ds = "", threads = 8L, out = DP$out)); ds <- O$ds; stopifnot(ds %in% DP$ds)
dir.create(O$out, recursive = TRUE, showWarnings = FALSE); T0 <- Sys.time(); say <- gl_say(file.path(O$out, sprintf("scores_%s.log", ds)))
D <- wl_load(ds); X <- D$X; D$X <- NULL; G <- D$G; U <- D$U; TR <- dp_truth(ds, D); genes <- D$genes
say(sprintf("%s: %d genes; TF-to-gene %d pairs; co-membership %d pairs", ds, G, length(TR$tf$label), length(TR$co$label)))
f <- gl_fit(X, O$threads); C <- f$clr_scores; M <- f$mi; f$release(); rm(X, f); invisible(gc(verbose = FALSE))
S <- stouffer(sz_normal_z(M)); chk <- max(abs(S - C)); stopifnot(chk < 1e-9); rm(M, C); invisible(gc(verbose = FALSE))
say(sprintf("signed score equals the package score: max abs diff %.3g", chk))
nd <- length(DP$depths); VT <- list(); VC <- list(); curves <- list(); sinks <- list()
for (op in DP$ops) {
  P <- dp_P(op, S); pi <- gl_stationary(P); top3 <- order(pi, decreasing = TRUE)[1:3]
  VT[[op]] <- matrix(0, length(TR$tf$label), nd); VC[[op]] <- matrix(0, length(TR$co$label), nd)
  gl_walk(P, DP$depths, function(t, Pt) {
    k <- match(t, DP$depths)
    Q <- Pt * log(Pt); Q[!is.finite(Q)] <- 0; perp <- exp(-rowSums(Q)); rm(Q)
    sinks[[length(sinks) + 1L]] <<- data.frame(dataset = ds, op = op, t = t, median_perplexity = stats::median(perp), mean_top3_share = mean(rowSums(Pt[, top3, drop = FALSE])))
    v <- dp_read(op, Pt, U); VT[[op]][, k] <<- v[TR$E$pidx]; VC[[op]][, k] <<- v[TR$pl$pidx]
    curves[[length(curves) + 1L]] <<- data.frame(dataset = ds, op = op, t = t, tf_gene = pa_ratio(v[TR$E$pidx], TR$E$label), comembership = pa_ratio(v[TR$pl$pidx], TR$pl$label))
    say(sprintf("%s t = %d done", op, t)) })
  rm(P); invisible(gc(verbose = FALSE))
}
curves <- do.call(rbind, curves); curves$Q <- curves$tf_gene * curves$comembership; sinks <- do.call(rbind, sinks)
## ---- gate at t = 9 ---------------------------------------------------------------------------------------------------------------
ref <- utils::read.csv(sprintf("results/signed_z/scores_%s.csv", ds))
gate <- do.call(rbind, lapply(DP$ops, function(op) { a <- ref[ref$arm == DP$arm[[op]], ]; b <- curves[curves$op == op & curves$t == 9L, ]; stopifnot(nrow(a) == 1L, nrow(b) == 1L)
  data.frame(dataset = ds, arm = DP$arm[[op]], quantity = c("TF-to-gene", "co-membership", "Q"), recomputed = c(b$tf_gene, b$comembership, b$Q), stored = c(a$tf_gene_aupr_over_base, a$comembership_aupr_over_base, a$Q)) }))
gate$rel_diff <- abs(gate$recomputed / gate$stored - 1); gate$pass <- is.finite(gate$rel_diff) & gate$rel_diff <= 1e-6
gl_wcsv(gate, file.path(O$out, sprintf("gate_%s.csv", ds)))
if (!all(gate$pass)) { print(gate, digits = 10); say("GATE FAILED: nothing else is written"); quit(status = 1) }
say(sprintf("GATE PASSED: %d checks, max relative diff %.3g", nrow(gate), max(gate$rel_diff)))
gl_wcsv(curves, file.path(O$out, sprintf("curves_%s.csv", ds))); gl_wcsv(sinks, file.path(O$out, sprintf("sinks_%s.csv", ds)))
tf <- TR$tf; co <- TR$co
CA <- list(ds = ds, G = G, genes = genes, depths = DP$depths, tf = c(tf, list(V = VT)), co = c(co, list(V = VC)), curves = curves)
tmp <- file.path(O$out, sprintf("cache_%s.rds.part", ds)); saveRDS(CA, tmp, compress = FALSE); file.rename(tmp, file.path(O$out, sprintf("cache_%s.rds", ds)))
say(sprintf("done: %.0f s, peak RSS %.1f GB", as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb()))
