# Basin reliability probe (docs/plans/basin_reliability_probe_plan.md, committed before any number). Truth-free, descriptive; nothing is selected.
# Reuse: ad_fit / ad_permute_genes / ad_bal_split (analysis/tcaclr_depth/adaptive/adaptive_lib.R), gt_topmat / gt_w / gt_effv / gt_make_P (analysis/global_temp_ladder/gt_lib.R),
# gl_make_P (analysis/tcaclr_depth/grid_lib.R), dp_matrix / dp_blocks (analysis/dial_pilots/dp_lib.R). New: the elbow rule, halves, power iteration for pi, the pooled permuted tail.
suppressPackageStartupMessages(source("analysis/dial_pilots/dp_lib.R"))
BP <- list(out = "results/basin_reliability_probe", cap = 200L, cap_att = 50L, min_n = 5L, split_seed = 1L, fit_seed = 20261220L, perm_seeds = 1:3,
           pi_tol = 1e-12, pi_floor = 1e-12, pi_maxit = 200000L, pi_eps = 1e-3, q = 0.99, dss = c("m3d", "ecomac", "k562", "hepg2"))
BP$cache <- file.path(BP$out, "cache")
bp_wcsv <- function(x, path) { dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE); gl_wcsv(x, path) }
bp_matrix <- function(ds) if (ds %in% c("m3d", "ecomac")) dp_matrix(ds) else wl_matrix(ds)

## ---- the rule ---------------------------------------------------------------------------------------------------------------------
# s: positive candidate scores sorted descending (NA padded allowed). Returns c(b, n, cause) with cause 0 ok, 1 fewer than 5, 2 flat, 3 no point below the chord.
bp_elbow <- function(s) {
  s <- s[!is.na(s)]; n <- length(s)
  if (n < BP$min_n) return(c(NA_real_, n, 1)); if (s[1L] == s[n]) return(c(NA_real_, n, 2))
  x <- (seq_len(n) - 1) / (n - 1); y <- (s - s[n]) / (s[1L] - s[n]); gap <- (1 - x) - y
  if (max(gap) <= 1e-12) return(c(NA_real_, n, 3))   # floating-point tolerance on "strictly below the chord" (an exactly linear curve has gaps of order 1e-16)
  c(which.max(gap), n, 0) }        # which.max = smallest index at the maximum
bp_b_all <- function(sc) { r <- t(vapply(seq_len(nrow(sc)), function(g) bp_elbow(sc[g, ]), c(0, 0, 0))); colnames(r) <- c("b", "n_cand", "cause"); r }
bp_cause <- function(k) c("", "fewer_than_5", "flat", "no_elbow")[k + 1L]

## ---- halves -----------------------------------------------------------------------------------------------------------------------
bp_halves <- function(ds, X) {
  n <- ncol(X)
  if (ds == "m3d") return(ad_bal_split(dp_blocks(ds, X), BP$split_seed))
  if (ds == "ecomac") { set.seed(BP$split_seed); plat <- dp_blocks(ds, X); h <- integer(n); start <- 1L
    for (p in sort(unique(plat))) { ix <- which(plat == p); ix <- ix[sample.int(length(ix))]; h[ix] <- rep(c(start, 3L - start), length.out = length(ix)); if (length(ix) %% 2L == 1L) start <- 3L - start }
    return(h) }
  set.seed(BP$split_seed); h <- rep(2L, n); h[sample.int(n)[seq_len(n %/% 2L)]] <- 1L; h }

## ---- stationary distribution of a lazy operator -------------------------------------------------------------------------------------
# The pure left Perron vector of P is not usable: P is reducible with slow leakage (M3D unit-temperature operator, checked by repeated squaring: the limit from the uniform start moves mass
# onto a few closed classes and 3961 of 4297 genes fall below 1e-12 after 2^45 steps; the plain iteration did not reach 1e-12 in 500 000 steps). The stationary distribution is therefore that of the
# project (rz_stationary, gl_stationary): teleport eps = 1e-3, q <- (1 - eps) q P + eps / G, sparse power iteration from the uniform start, stop when the L1 change of one step is below tol.
bp_pi <- function(P, tol = BP$pi_tol, maxit = BP$pi_maxit, eps = BP$pi_eps) {
  tP <- methods::as(Matrix::t(P), "CsparseMatrix"); G <- nrow(P); p <- rep(1 / G, G); d <- Inf; it <- 0L
  while (it < maxit) { q <- (1 - eps) * as.numeric(tP %*% p) + eps / G; q <- q / sum(q); d <- sum(abs(q - p)); p <- q; it <- it + 1L; if (d < tol) break }
  list(pi = p, iters = it, change = d, residual = d, converged = d < tol, n_below_floor = sum(p <= BP$pi_floor)) }

## ---- pooled permuted tail, for q99 ---------------------------------------------------------------------------------------------------
# tail: the K largest values of each gene's row (self excluded), sorted descending, G x K. K must be >= ceil(0.03 G) + 5.
bp_tail <- function(C, K = ceiling(0.03 * nrow(C)) + 5L) { G <- nrow(C); t(vapply(seq_len(G), function(g) sort(C[g, -g], decreasing = TRUE)[seq_len(K)], numeric(K))) }
# type-7 quantile q of the pooled rows from the per-permutation tails (exact when K >= the position needed; checked by bp_test)
bp_q_from_tails <- function(tails, G, q = BP$q) {
  N <- length(tails) * (G - 1L); h <- (N - 1) * q + 1; lo <- floor(h); hi <- ceiling(h); K <- ncol(tails[[1L]]); stopifnot(N - lo + 1L <= K * length(tails), K >= ceiling(0.03 * G) + 1L)
  vapply(seq_len(G), function(g) { v <- sort(unlist(lapply(tails, function(t) t[g, ])), decreasing = TRUE)   # descending; ascending index i = N - m + 1
    a <- v[N - lo + 1L]; b <- v[N - hi + 1L]; a + (h - lo) * (b - a) }, 0) }

## ---- partial Spearman ----------------------------------------------------------------------------------------------------------------
bp_partial_spearman <- function(x, y, z) { ok <- is.finite(x) & is.finite(y) & is.finite(z); rx <- rank(x[ok]); ry <- rank(y[ok]); rz <- rank(z[ok])
  rxy <- cor(rx, ry); rxz <- cor(rx, rz); ryz <- cor(ry, rz); c(partial = (rxy - rxz * ryz) / sqrt((1 - rxz^2) * (1 - ryz^2)), plain = rxy, n = sum(ok)) }
