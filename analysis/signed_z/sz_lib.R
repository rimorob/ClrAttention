# z functions of the signed-z / empirical-z plan (docs/plans/signed_z_and_ecdf_plan.md + amendment 1). All take the G x G mutual-information matrix M
# (row = gene) and return the G x G matrix whose row i is gene i's z, diagonal 0. Source from the repo root AFTER grid_lib.R.
# threads = OpenMP threads of the compiled sums.
suppressPackageStartupMessages(library(Rcpp))
Rcpp::sourceCpp("analysis/signed_z/sz_kernels.cpp")

# the package's row z (zeroed diagonal, mean and sd over all G entries), no clipping; the z inside gl_unclipped_clr
sz_normal_z <- function(M) {
  G <- nrow(M); diag(M) <- 0
  M <- M - rowSums(M) / G
  z <- M / sqrt(rowSums(M^2) / (G - 1)); z[!is.finite(z)] <- 0; diag(z) <- 0; z
}
# empirical z: rank the G - 1 values from the largest (ties: average), p = rank / G, z = qnorm(1 - p)
sz_emp_z <- function(M) {
  G <- nrow(M); Z <- matrix(0, G, G)
  for (i in seq_len(G)) Z[i, -i] <- stats::qnorm(rank(-M[i, -i], ties.method = "average") / G, lower.tail = FALSE)
  Z
}
# Silverman's rule of thumb on the cube-rooted off-diagonal values of each row; column i of Mt = row i
sz_bandwidths <- function(Mt) {
  G <- ncol(Mt); h <- numeric(G); fallback <- 0L
  for (i in seq_len(G)) { y <- Mt[-i, i]^(1 / 3); if (!(stats::sd(y) > 0 && stats::IQR(y) > 0)) fallback <- fallback + 1L; h[i] <- stats::bw.nrd0(y) }
  list(h = h, fallback = fallback)
}
sz_smooth_z <- function(M, threads) {
  Mt <- t(M); b <- sz_bandwidths(Mt)
  Z <- sz_smooth_p(Mt, b$h, threads); rm(Mt)
  Z <- stats::qnorm(Z, lower.tail = FALSE); diag(Z) <- 0
  structure(t(Z), h = b$h, fallback = b$fallback)
}
sz_adaptive <- function(M, threads) {
  Mt <- t(M); b <- sz_bandwidths(Mt)
  Z <- sz_adaptive_z(Mt, b$h, threads); rm(Mt)
  structure(t(Z), h = b$h, fallback = b$fallback)
}
## ---- direct evaluations (gates) ----------------------------------------------------------------------------------------------
# smoothed z of the entries `js` of gene i, every kernel evaluated with pnorm
sz_smooth_exact <- function(x, i, js, h) {
  y <- x[-i]^(1 / 3); yq <- x[js]^(1 / 3)
  vapply(yq, function(q) stats::qnorm(mean(stats::pnorm((y - q) / h)), lower.tail = FALSE), 0)
}
# leave-one-out adaptive z of the entries `js` of gene i, pilot density and tail sum evaluated directly, tail in log space
sz_adaptive_exact <- function(x, i, js, h) {
  others <- seq_along(x)[-i]; y <- x[others]^(1 / 3); n <- length(y)
  f <- vapply(y, function(q) mean(stats::dnorm((y - q) / h)) / h, 0)
  lam <- (f / exp(mean(log(f))))^(-1 / 2)
  vapply(js, function(j) {
    r <- match(j, others); u <- (y[-r] - y[r]) / (h * lam[-r])
    lse <- function(v) { m <- max(v); m + log(sum(exp(v - m))) - log(n - 1) }
    lp <- lse(stats::pnorm(u, log.p = TRUE))
    if (lp <= log(0.5)) stats::qnorm(lp, lower.tail = FALSE, log.p = TRUE) else stats::qnorm(lse(stats::pnorm(u, lower.tail = FALSE, log.p = TRUE)), log.p = TRUE)
  }, 0)
}
# accuracy gate: all entries with z > 2 (fast value) of the sampled genes, fast against direct; returns max abs difference and the number of entries
sz_gate_z <- function(M, Z, exact, genes) {
  h <- attr(Z, "h"); d <- 0; n <- 0L
  for (i in genes) { js <- which(Z[i, ] > 2); js <- js[js != i]; if (!length(js)) next
    e <- exact(M[i, ], i, js, h[i]); d <- max(d, abs(e - Z[i, js])); n <- n + length(js) }
  c(max_abs_diff = d, n_entries = n, n_genes = length(genes))
}
## ---- kernel-density CLR comparator (clr.m 'kde') -------------------------------------------------------------------------------
# ksdensity default bandwidth: MAD / 0.6745 x (4 / (3 n))^(1/5); zero MAD falls back to the row range
sz_kde_bandwidth <- function(x) {
  sig <- stats::median(abs(x - stats::median(x))) / 0.6745; fb <- FALSE
  if (!(sig > 0)) { sig <- max(x) - min(x); fb <- TRUE }
  list(h = if (sig > 0) sig * (4 / (3 * length(x)))^(1 / 5) else 1, fallback = fb)
}
sz_clrm_kde <- function(M, threads) {
  diag(M) <- 0; Mt <- t(M); G <- nrow(M)
  b <- lapply(seq_len(G), function(i) sz_kde_bandwidth(Mt[, i]))
  L <- sz_clrm_logF(Mt, vapply(b, `[[`, 0, "h"), threads); rm(Mt)
  A <- L + t(L); rm(L)          # log F_i + log F_j
  ninf <- sum(A[upper.tri(A)] == -Inf); A[A == -Inf] <- 0; npos <- sum(A[upper.tri(A)] > 0); A[A > 0] <- 0; diag(A) <- 0
  structure(A, n_minus_inf = ninf, n_positive = npos, n_bw_fallback = sum(vapply(b, `[[`, NA, "fallback")))
}
