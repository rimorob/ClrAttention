# Label-free: strength minus best two-step explanation, for sampled genes; synthetic = TRUE, no truth opened.
ds <- commandArgs(TRUE)[1]; source("analysis/pareto/pa_lib.R"); source("analysis/popularity_dial/pd_lib.R")
X <- wl_load(ds, TRUE)$X; G <- nrow(X); f <- gl_fit(X, 6L); MI <- f$mi; set.seed(1)
fp <- gl_fit(t(apply(X, 1, sample)), 6L); b <- mean(fp$mi[upper.tri(fp$mi)]); fp$release(); f$release()
L <- log(1 - exp(-2 * pmax(MI - b, 1e-6))); rm(MI); diag(L) <- -Inf
g <- sample.int(G, 200); bands <- list("1-5" = 1:5, "6-20" = 6:20, "21-50" = 21:50, "51-200" = 51:200, "201-1000" = 201:1000)
g <- g[1:100]; O <- sapply(g, function(a) { o <- order(-L[a, ])[1:1000]; L[a, o] - vapply(o, function(c) max(L[, c] + L[a, ]), 0) })
q <- function(v) paste(formatC(quantile(v, c(.1, .5, .9)), format = "f", digits = 2), collapse = " / ")
cat("==", ds, "\n"); for (n in names(bands)) cat("partner rank", n, "| log strength minus best two-step", q(O[bands[[n]], ]), "| share below 0 (a path explains it)", round(mean(O[bands[[n]], ] < 0), 2), "\n")
d <- density(as.numeric(O)); pk <- which(diff(sign(diff(d$y))) < 0); cat("peaks in pooled density above 5% of the highest:", sum(d$y[pk + 1] > .05 * max(d$y)), "\n")
