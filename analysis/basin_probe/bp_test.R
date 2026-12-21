# unit checks with synthetic data (no dataset, no fit): elbow rule, pooled tail quantile vs direct, power iteration vs eigenvector, partial Spearman vs residual correlation
suppressPackageStartupMessages(source("analysis/basin_probe/bp_lib.R"))
set.seed(5)
s <- sort(c(10, 9.5, 9, 3, 2.9, 2.8, 2.7, 2.6, 2.5, 2.4), decreasing = TRUE); stopifnot(bp_elbow(s)[1] == 4)    # elbow after the drop
stopifnot(bp_elbow(c(3, 2, 1))[3] == 1, bp_elbow(rep(2, 8))[3] == 2, bp_elbow(c(5, 4.9, 3, 1, 0.5, 0.2))[3] %in% c(0, 3), bp_elbow(c(9, 8.5, 8, 7.5, 7, 6.5, 6, 5.5, 5, 4.5))[3] == 3)   # linear: no point below the chord
stopifnot(bp_elbow(c(9, 8, 1, 0.9, 0.8, 0.7))[1] == 3)
G <- 300; mk <- function() { C <- matrix(pmax(rnorm(G * G), 0) * 1, G, G); C <- (C + t(C)); diag(C) <- 0; C }
Cs <- lapply(1:3, function(i) mk()); tails <- lapply(Cs, bp_tail)
direct <- vapply(seq_len(G), function(g) unname(stats::quantile(unlist(lapply(Cs, function(C) C[g, -g])), 0.99, type = 7)), 0)
stopifnot(max(abs(bp_q_from_tails(tails, G) - direct)) < 1e-12)
A <- matrix(0, 50, 50); for (i in 1:50) { j <- sample(setdiff(1:50, i), 5); A[i, j] <- runif(5) }; A <- A / rowSums(A); P <- Matrix::Diagonal(50, 0.5) + 0.5 * Matrix::Matrix(A, sparse = TRUE)
r <- bp_pi(P); ev <- eigen(t(as.matrix(P))); v <- Re(ev$vectors[, 1]); v <- v / sum(v); stopifnot(r$converged, max(abs(v - r$pi)) < 1e-8)
# reducible chain: the limit from the uniform start equals long power iteration
B <- A; B[1:10, 11:50] <- 0; B[1:10, 1:10] <- 1; B[11:50, 1:10] <- 0; B <- B / rowSums(B); P2 <- Matrix::Diagonal(50, 0.5) + 0.5 * Matrix::Matrix(B, sparse = TRUE); r2 <- bp_pi(P2); q <- rep(1/50, 50); for (i in 1:20000) q <- as.numeric(Matrix::t(P2) %*% q); stopifnot(max(abs(q - r2$pi)) < 1e-9)
x <- rnorm(200); z <- rnorm(200); y <- x + z + rnorm(200); p <- bp_partial_spearman(x, y, z)["partial"]
rr <- function(a, b) cor(resid(lm(rank(a) ~ rank(b))), 0 + 0); rx <- resid(lm(rank(x) ~ rank(z))); ry <- resid(lm(rank(y) ~ rank(z))); stopifnot(abs(cor(rx, ry) - p) < 1e-10)
cat("bp_test: all checks passed\n")
