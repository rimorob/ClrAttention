# Label-free: is the upper tail of a gene's mutual information a power law in strength (paths multiply), or exponential in the score?
# synthetic = TRUE: no truth table is opened.
ds <- commandArgs(TRUE)[1]
source("analysis/pareto/pa_lib.R"); source("analysis/popularity_dial/pd_lib.R")
X <- wl_load(ds, TRUE)$X; G <- nrow(X); K <- 400L
top <- function(M) { diag(M) <- -Inf; t(apply(M, 1, function(s) sort(s, decreasing = TRUE)[1:(K + 1)])) }
f <- gl_fit(X, 6L); MI <- f$mi; S <- gl_unclipped_clr(MI); TS <- top(S); rm(S)
set.seed(1); Xp <- t(apply(X, 1, sample)); fp <- gl_fit(Xp, 6L); b <- rowMeans(fp$mi) ; p99 <- quantile(fp$mi[upper.tri(fp$mi)], .99); fp$release()
TM <- top(MI); f$release()
R2 <- 1 - exp(-2 * pmax(TM - b, 1e-6))        # normal-equivalent squared correlation, estimator bias removed
LS <- log(R2)
q <- function(v) paste(formatC(quantile(v, c(.1, .5, .9), na.rm = TRUE), format = "f", digits = 2), collapse = " / ")
cat("==", ds, "G", G, "N", ncol(X), "\n")
exc <- function(T, k) rowMeans(T[, 1:k]) - T[, k + 1]
for (k in c(10, 20, 50, 100, 200, 400)) cat("k", k, "| score tail scale", q(exc(TS, k)), "| log-strength tail scale (Hill)", q(exc(LS, k)), "| r2 at k", q(R2[, k]), "\n")
# local slope in rank bands: a straight line has equal slopes (ratio 1)
sl <- function(T, r) { x <- log(r) - mean(log(r)); -as.numeric(T[, r] %*% x) / sum(x^2) }
cat("slope ratio, ranks 5-45 over 45-400 | score", q(sl(TS, 5:45) / sl(TS, 45:400)), "| log strength", q(sl(LS, 5:45) / sl(LS, 45:400)), "\n")
rs <- function(T, r) { x <- log(r); apply(T[, r], 1, function(y) cor(x, y)^2) }
a <- rs(TS, 5:400); d <- rs(LS, 5:400)
cat("straightness R2, ranks 5-400 | score", q(a), "| log strength", q(d), "| log strength straighter in", round(mean(d > a), 2), "of genes\n")
cat("share of genes whose 400th partner is above the shuffled 99th percentile", round(mean(TM[, K] > p99), 3), "\n")
# do strengths multiply along paths? strongest partner b of a, strongest other partner c of b
diag(MI) <- -Inf; B <- max.col(MI, "first"); Cc <- vapply(seq_len(G), function(i) { v <- MI[B[i], ]; v[i] <- -Inf; which.max(v) }, 1L)
r2 <- function(i, j) 1 - exp(-2 * pmax(MI[cbind(i, j)] - b[i], 1e-6))
ii <- seq_len(G); obs <- log(r2(ii, Cc)); pred <- log(r2(ii, B)) + log(r2(B, Cc))
cat("two-step pairs: log observed minus log product", q(obs - pred), "Spearman", round(cor(obs, pred, method = "spearman"), 2), "\n")
