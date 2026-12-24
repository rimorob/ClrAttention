#!/usr/bin/env Rscript
# Label-free quantities of stage B (docs/plans/depth_per_dataset_plan.md, amendments 1-6). NO truth is used: only the expression matrix of the dataset.
#   --part split : per split, direction, operator and depth: average precision of the half's walk mass for the other half's top 1% CLR pairs (rule behind t = 9),
#                  log-likelihood C3 (descriptive), null-adjusted split-half reproducibility C2_adj. One csv per split (restartable).
#   --part edge  : permuted-data eigenvalue edge (5 permutations) and the specific heat of the symmetrised operator's full spectrum.
#   Rscript analysis/depth_per_dataset/dp_labelfree.R --ds yeast|... --part split|edge [--threads 8] [--out results/depth_per_dataset] [--genes 0] [--nsplit 8] [--splits 2,3]
source("analysis/depth_per_dataset/dp_lib.R")
O <- gl_options(commandArgs(TRUE), list(ds = "", part = "", threads = 8L, out = DP$out, genes = 0L, nsplit = DP$nsplit, splits = "")); ds <- O$ds; stopifnot(ds %in% DP$ds, O$part %in% c("split", "edge"))
dir.create(O$out, recursive = TRUE, showWarnings = FALSE); T0 <- Sys.time(); say <- gl_say(file.path(O$out, sprintf("%s_%s.log", O$part, ds)))
X <- wl_load(ds)$X; stopifnot(!anyNA(X))
if (O$genes > 0L) { set.seed(1); X <- X[sort(sample(nrow(X), O$genes)), ] }   # smoke test only
G <- nrow(X); N <- ncol(X); U <- gl_ut(G); say(sprintf("%s: %d genes x %d experiments", ds, G, N))

if (O$part == "split") {
  ## ---- blocks and halves (amendment 1) ------------------------------------------------------------------------------------------
  if (ds == "m3d") { sa <- utils::read.csv("results/lab_splits/split_assignments.csv", check.names = FALSE, stringsAsFactors = FALSE); stopifnot(all(colnames(X) %in% sa$experiment), !anyDuplicated(sa$experiment))
    sa <- sa[match(colnames(X), sa$experiment), ]; unit <- sa$lab; splits <- lapply(seq_len(O$nsplit), function(s) sa[[sprintf("split_%02d", s)]])
  } else {
    if (ds == "ecomac") { smp <- utils::read.delim("data/ecomac/samples.tsv", check.names = FALSE, stringsAsFactors = FALSE); stopifnot(nrow(smp) == N)
      a <- trimws(smp[["Author"]]); unit <- ifelse(is.na(a) | !nzchar(a), paste0("series:", smp[["GEO accession"]]), a)
    } else if (ds == "yeast") { cf <- utils::read.delim("data/dream5/synapse/net4/net4_chip_features.tsv", check.names = FALSE, comment.char = "", stringsAsFactors = FALSE); stopifnot(nrow(cf) == N); unit <- paste0("exp", cf[["#Experiment"]])
    } else unit <- paste0("p", seq_len(N))
    splits <- lapply(seq_len(O$nsplit), function(s) ad_bal_split(unit, DP$seed + s)) }
  say(sprintf("%d blocks; half sizes per split: %s", length(unique(unit)), paste(vapply(splits, function(h) paste(table(h), collapse = "/"), ""), collapse = " ")))
  todo <- if (nzchar(O$splits)) as.integer(strsplit(O$splits, ",")[[1]]) else seq_len(O$nsplit); stopifnot(todo %in% seq_len(O$nsplit))
  for (s in todo) {
    fo <- file.path(O$out, sprintf("split_%s_%02d.csv", ds, s)); if (file.exists(fo)) next
    h <- splits[[s]]; set.seed(DP$seed + 1000L + s)
    S <- lapply(1:2, function(d) { f <- ad_fit(X[, h == d], O$threads); C <- f$clr_scores; f$release(); C }); invisible(gc(verbose = FALSE))
    tc <- lapply(1:2, function(d) { v <- S[[d]][U$ut]; gl_top(v, gl_sorted(v), positive_only = FALSE) })
    rows <- list()
    for (op in DP$ops) {
      P <- lapply(S, function(x) dp_P(op, x))
      sur <- lapply(P, function(p) { pi <- gl_stationary(p); dp_read(op, matrix(pi, G, G, byrow = TRUE), U) })
      ss <- lapply(sur, gl_sorted)
      null <- c(gl_ap_T(sur[[1]], ss[[1]], gl_top(sur[[2]], ss[[2]])), gl_ap_T(sur[[2]], ss[[2]], gl_top(sur[[1]], ss[[1]]))); rm(sur, ss)
      held <- function(d, t, Pt) { o <- 3L - d; m <- (Pt[U$ut] + Pt[U$utT]) / 2
        c(ap = gl_ap_T(m, gl_sorted(m), tc[[o]]), C3 = gl_c3(Pt, U$ri[tc[[o]]], U$cj[tc[[o]]])[["C3"]]) }
      v2 <- list(); h2 <- list()
      gl_walk(P[[2]], DP$depths, function(t, Pt) { h2[[as.character(t)]] <<- held(2L, t, Pt); v2[[as.character(t)]] <<- dp_read(op, Pt, U); invisible(gc(verbose = FALSE)) })
      gl_walk(P[[1]], DP$depths, function(t, Pt) {
        h1 <- held(1L, t, Pt); x1 <- dp_read(op, Pt, U); x2 <- v2[[as.character(t)]]; v2[[as.character(t)]] <<- NULL
        s1 <- gl_sorted(x1); s2 <- gl_sorted(x2); c2 <- c(gl_ap_T(x1, s1, gl_top(x2, s2)), gl_ap_T(x2, s2, gl_top(x1, s1)))
        hh <- rbind(h1, h2[[as.character(t)]])
        rows[[length(rows) + 1L]] <<- data.frame(dataset = ds, split = s, direction = 1:2, op = op, t = t, ap_mass = hh[, "ap"], C3 = hh[, "C3"], C2 = c2, C2_null = null, C2_adj = c2 - null, row.names = NULL)
        invisible(gc(verbose = FALSE)) })
      rm(P, v2); invisible(gc(verbose = FALSE)); say(sprintf("split %d, %s done (peak RSS %.1f GB)", s, op, gl_vmhwm_gb()))
    }
    gl_wcsv(do.call(rbind, rows), fo); rm(S); invisible(gc(verbose = FALSE))
  }
} else {
  ## ---- spectral edge and specific heat (amendments 5, 6) -------------------------------------------------------------------------
  edge2 <- function(P) ad_eigs(ad_Psym(P), 6L)$values[2L]
  per <- matrix(NA_real_, DP$perms, length(DP$ops), dimnames = list(NULL, DP$ops))
  for (p in seq_len(DP$perms)) { f <- ad_fit(ad_permute_genes(X, ED$seed + 7000L + p), O$threads); S <- f$clr_scores; f$release()
    for (op in DP$ops) per[p, op] <- edge2(dp_P(op, S)); rm(S); invisible(gc(verbose = FALSE)); say(sprintf("permutation %d: edge %s", p, paste(sprintf("%s %.6f", DP$ops, per[p, ]), collapse = ", "))) }
  f <- ad_fit(X, O$threads); S <- f$clr_scores; f$release()
  taus <- 10^seq(-1, 4, by = 0.01); res <- list(); heat <- list()
  for (op in DP$ops) {
    P <- dp_P(op, S); Ps <- ad_Psym(P); lam <- eigen(as.matrix(Ps), symmetric = TRUE, only.values = TRUE)$values; rm(Ps)
    mu <- pmax(1 - lam, 0); mu[mu < 1e-10] <- 0
    C <- vapply(taus, function(tau) { w <- exp(-tau * mu); w <- w / sum(w); m <- sum(w * mu); tau^2 * sum(w * (mu - m)^2) }, 0) / log(G)
    k <- which.max(C); loc <- which(diff(sign(diff(C))) == -2L) + 1L
    res[[op]] <- data.frame(dataset = ds, op = op, edge = mean(per[, op]), edge_min = min(per[, op]), edge_max = max(per[, op]), perms = DP$perms, real_lambda2 = sort(lam, decreasing = TRUE)[2L],
                            tau_peak = taus[k], peak_height = C[k], peak_at_boundary = k %in% c(1L, length(taus)), n_local_peaks = length(loc), local_peaks = paste(signif(taus[loc], 3), collapse = " "), n_zero_modes = sum(mu == 0))
    heat[[op]] <- data.frame(dataset = ds, op = op, tau = taus, specific_heat = C); say(sprintf("%s: specific heat peak at tau %.3g", op, taus[k])) }
  gl_wcsv(do.call(rbind, res), file.path(O$out, sprintf("edge_%s.csv", ds))); gl_wcsv(do.call(rbind, heat), file.path(O$out, sprintf("heat_%s.csv", ds)))
}
say(sprintf("done: %.0f s, peak RSS %.1f GB", as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb()))
