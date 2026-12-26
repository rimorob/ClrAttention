# Reference results for the legacy methods, made with the package as it was at commit 119ea8f
# (last version with the original clipped behaviour). Do not regenerate from a later version.
#   git archive 119ea8f R src man DESCRIPTION NAMESPACE | tar x -C <src>; R CMD INSTALL --library=<lib> <src>
#   Rscript tests/make_legacy_reference.R <lib>
library(clr, lib.loc = commandArgs(TRUE)[1]); stopifnot(packageVersion("clr") < "0.2.0")
set.seed(2007); G <- 70; E <- 40; F <- matrix(rnorm(5 * E), 5)
X <- F[rep(1:5, length.out = G), ] * rep(c(1, 0.6, 0.3), length.out = G) + matrix(rnorm(G * E), G)
X <- round(X, 6); rownames(X) <- paste0("g", seq_len(G))
f <- ClrAttention$new(X)$estimate_mi(bins = 10, threads = 1); mi <- f$mi
f$calibrate(combine = "euclidean"); clr2007 <- f$clr_scores
f$calibrate(combine = "stouffer"); s <- f$clr_scores
f$build_operator(softmax_keff = 10); A <- f$operator
P <- 0.5 * diag(G) + 0.5 * A; Pt <- diag(G); for (i in 1:9) Pt <- Pt %*% P
saveRDS(list(X = X, clr2007 = clr2007, aclr_score = s, aclr_operator = A, aclr = (Pt + t(Pt)) / 2),
        "tests/testthat/legacy_reference.rds", version = 2)
