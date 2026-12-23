#!/usr/bin/env Rscript
# Synthetic gates of docs/plans/signed_z_and_ecdf_plan.md (no real data): (1) compiled kernel-density CLR against a line-by-line transcription of clr.m;
# (2) compiled smoothed and adaptive z against direct evaluation; (3) empirical z and normal z against direct definitions.
#   Rscript analysis/signed_z/sz_gate_synth.R
source("analysis/tcaclr_depth/grid_lib.R"); source("analysis/signed_z/sz_lib.R")
dir.create("results/signed_z", showWarnings = FALSE, recursive = TRUE)
set.seed(1); G <- 300L; E <- 80L
X <- matrix(stats::rnorm(G * E), G, E); f <- matrix(stats::rnorm(6 * E), 6, E); X[1:120, ] <- X[1:120, ] + 1.2 * f[rep(1:6, each = 20), ]
M <- abs(stats::cor(t(X)))^2 * 2; M[5, 9] <- M[9, 5] <- 4; diag(M) <- 0   # MI-like symmetric matrix with one isolated value
## transcription of clr.m, method 'kde' (variable names as there; ksdensity written out as the Gaussian kernel density with its default bandwidth)
ksdens <- function(x, pts) { n <- length(x); sig <- stats::median(abs(x - stats::median(x))) / 0.6745; if (sig <= 0) sig <- max(x) - min(x); u <- if (sig > 0) sig * (4 / (3 * n))^(1 / 5) else 1
  sapply(pts, function(g) sum(stats::dnorm((g - x) / u)) / (n * u)) }
clr_m <- function(MI) {
  G <- nrow(MI); A <- matrix(0, G, G)
  for (i in 1:G) {
    range <- seq(min(MI[i, ]), max(MI[i, ]), length.out = 1000)
    p <- ksdens(MI[i, ], range)
    p <- p / sum(p)
    kcdf <- numeric(G)
    for (j in 1:G) kcdf[j] <- sum(p[1:which(range >= MI[i, j])[1]])
    A[i, ] <- kcdf
  }
  A <- log(A) + log(t(A))
  A[A == -Inf] <- 0
  A[A > 0] <- 0
  A - diag(diag(A))
}
R <- clr_m(M); Ff <- sz_clrm_kde(M, 4L); ut <- upper.tri(R)
rows <- list(); add <- function(check, value, tol, n) rows[[length(rows) + 1L]] <<- data.frame(check = check, max_abs_diff = value, tol = tol, n_compared = n, pass = is.finite(value) && value <= tol)
add("kernel-density CLR: compiled vs line-by-line transcription of clr.m, pair scores", max(abs(R[ut] - Ff[ut])), 1e-8, sum(ut))
S <- sz_smooth_z(M, 4L); g <- sz_gate_z(M, S, sz_smooth_exact, seq_len(G)); add("smoothed z: compiled vs direct, entries with z > 2", g[["max_abs_diff"]], 0.01, g[["n_entries"]])
A <- sz_adaptive(M, 4L); g <- sz_gate_z(M, A, sz_adaptive_exact, seq_len(G)); add("leave-one-out adaptive z: compiled vs direct, entries with z > 2", g[["max_abs_diff"]], 0.01, g[["n_entries"]])
# every entry, not only z > 2
all_s <- max(vapply(1:40, function(i) max(abs(sz_smooth_exact(M[i, ], i, seq_len(G)[-i], attr(S, "h")[i]) - S[i, -i])), 0))
add("smoothed z: compiled vs direct, all entries of 40 genes", all_s, 0.01, 40L * (G - 1L))
all_a <- max(vapply(1:40, function(i) max(abs(sz_adaptive_exact(M[i, ], i, seq_len(G)[-i], attr(A, "h")[i]) - A[i, -i])), 0))
add("leave-one-out adaptive z: compiled vs direct, all entries of 40 genes", all_a, 0.01, 40L * (G - 1L))
E1 <- sz_emp_z(M); i <- 3L; v <- M[i, -i]; add("empirical z: matrix vs definition on one gene", max(abs(E1[i, -i] - stats::qnorm(1 - (vapply(v, function(a) sum(v > a) + (sum(v == a) + 1) / 2, 0)) / G))), 1e-12, G - 1L)
Zn <- sz_normal_z(M); Sn <- (Zn + t(Zn)) / sqrt(2); diag(Sn) <- 0; add("normal z: Stouffer of sz_normal_z vs gl_unclipped_clr", max(abs(Sn - gl_unclipped_clr(M))), 1e-12, sum(ut))
T <- do.call(rbind, rows); print(T, row.names = FALSE); gl_wcsv(T, "results/signed_z/gate_synthetic.csv")
cat(sprintf("largest adaptive z %.2f (isolated value), smoothed z of the same entry %.2f; kernel-density CLR: %d pairs from minus infinity\n", max(A), S[which.max(A)], attr(Ff, "n_minus_inf")))
if (!all(T$pass)) { cat("SYNTHETIC GATE FAILED\n"); quit(status = 1) }
cat("SYNTHETIC GATE PASSED\n")
