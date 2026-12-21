# Basin reliability probe (docs/plans/basin_reliability_probe_plan.md, committed before any number). Truth-free, descriptive; nothing is selected.
# Reuse: ad_fit / ad_permute_genes / ad_bal_split (analysis/tcaclr_depth/adaptive/adaptive_lib.R), gt_topmat / gt_w / gt_effv / gt_make_P (analysis/global_temp_ladder/gt_lib.R),
# gl_make_P (analysis/tcaclr_depth/grid_lib.R), dp_matrix / dp_blocks (analysis/dial_pilots/dp_lib.R). New: the elbow rule, halves, power iteration for pi, the pooled permuted tail.
suppressPackageStartupMessages(source("analysis/dial_pilots/dp_lib.R"))
BP <- list(out = "results/basin_reliability_probe", cap = 200L, cap_att = 50L, min_n = 5L, split_seed = 1L, fit_seed = 20261220L, perm_seeds = 1:3,
           pi_tol = 1e-12, pi_floor = 1e-12, pi_maxit = 500000L, q = 0.99, dss = c("m3d", "ecomac", "k562", "hepg2"))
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
# pi = the limit of u P^t (u uniform), the left Perron vector reached by power iteration from the uniform start. The plain sparse iteration did not converge to 1e-12 in 500 000 steps on the
# M3D smoke run (final one-step change 6.8e-7 unit, 1.4e-10 local: slow mixing), so the same limit is reached by repeated squaring: Q <- Q %*% Q gives P^(2^k) (rows renormalised after each product),
# pi_k = colMeans(Q) = u P^(2^k). Stop when the L1 change between successive pi_k is below tol AND the fixed-point residual ||pi P - pi||_1 (sparse product) is below tol. No teleport.
bp_pi <- function(P, tol = BP$pi_tol, kmax = 60L) {
  tP <- methods::as(Matrix::t(P), "CsparseMatrix"); G <- nrow(P); Q <- as.matrix(P); prev <- rep(1 / G, G); k <- 0L; d <- Inf; res <- Inf
  repeat { Q <- Q %*% Q; Q <- Q / rowSums(Q); k <- k + 1L; p <- colMeans(Q); p <- p / sum(p); d <- sum(abs(p - prev)); res <- sum(abs(as.numeric(tP %*% p) - p)); prev <- p
    if ((d < tol && res < tol) || k >= kmax) break }
  list(pi = prev, iters = k, change = d, residual = res, converged = d < tol && res < tol, n_below_floor = sum(prev <= BP$pi_floor)) }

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
