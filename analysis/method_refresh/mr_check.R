# Toy checks of mr_lib.R on random numbers (no data, no truth).
source("analysis/pareto/pa_lib.R"); source("analysis/method_refresh/mr_lib.R"); set.seed(1); G <- 60; Z <- matrix(rnorm(G^2), G); S <- mr_stouffer(Z); w <- mr_tail_width(S); k <- floor(sqrt(G - 1))
w2 <- sapply(1:G, function(i) { s <- S[i, ]; s <- s[-i]; o <- rev(sort(s)); sum(o[1:k]) / k - o[k + 1] }); stopifnot(k == 7, max(abs(w - w2)) < 1e-12)
A <- mr_attention(S, w); A2 <- t(sapply(1:G, function(i) { e <- exp(S[i, ] / w[i]); e[i] <- 0; e / sum(e) })); stopifnot(max(abs(A - A2)) < 1e-12, all(diag(A) == 0), max(abs(rowSums(A) - 1)) < 1e-12)
P <- mr_lazy(A); stopifnot(all(diag(P) == 0.5), max(abs(rowSums(P) - 1)) < 1e-12); Q <- P; for (i in 1:8) Q <- Q %*% P; gl_walk(P, 9L, function(t, Pt) stopifnot(max(abs(Pt - Q)) < 1e-12)); cat("toy checks passed\n")
