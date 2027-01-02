#!/usr/bin/env Rscript
# Test (b): the pooling on the development inputs reproduces docs/figures/scree_methods_development.csv.
source("analysis/heldout/ho_pool.R")
x <- utils::read.csv("results/heldout_power/scree_spent_inputs.csv"); p <- ho_pool_methods(x); ref <- utils::read.csv("docs/figures/scree_methods_development.csv")
stopifnot(identical(p$method, ref$method), identical(p$role, ref$role), identical(as.integer(p$datasets), as.integer(ref$datasets)))
num <- c("pooled", "lo", "hi", "t", "p_one_sided", "spread", "ratio"); d <- max(abs(as.matrix(p[num]) - as.matrix(ref[num]))); print(cbind(p[c("method", "pooled", "t")], stored_pooled = ref$pooled, stored_t = ref$t), digits = 8)
e <- function(expr) inherits(try(expr, silent = TRUE), "try-error"); ok_nf <- e(ho_pool_one(c(0.1, NA, 0.2), c(.01, .01, .01))) && e(ho_pool_one(c(0.1, 0.2, 0.3), c(.01, Inf, .01))) && e(ho_pool_one(c(0.1, 0.2, 0.3), c(.01, -1, .01))) && e(ho_outcomes(cbind(c(.1, .2, NA), c(.1, .2, .3)), matrix(.01, 3, 2))) && e(ho_clr_better(c(.1, NaN), c(.01, .01))) && e(ho_pool_methods(transform(x, est = replace(est, 1, NA))))
cat(sprintf("non-finite estimates or variances stop pooling, outcomes and the per-organism check (no 'Inconclusive' from NA): %s\n", if (ok_nf) "ok" else "FAILED")); if (!ok_nf) quit(status = 1)
cat(sprintf("TEST (b) %s: max absolute difference %.3g over %d numbers\n", if (d <= 1e-9) "PASSED" else "FAILED", d, length(num) * nrow(p))); if (d > 1e-9) quit(status = 1)
