#!/usr/bin/env Rscript
# Unit tests of the sort-based sparsemax and 1.5-entmax against brute-force bisection solvers (tolerance 1e-9). Truth-free.
suppressPackageStartupMessages(source("analysis/sparse_attention_arms/sa_lib.R"))
set.seed(1); res <- list(); n <- 0L
for (rep in 1:3000) { m <- sample(c(1:10, 20, 50, 200, 2000), 1); sc <- sample(c(0.05, 0.5, 1, 3, 10), 1); z <- abs(stats::rnorm(m)) * sc + stats::runif(1, 0, 3); if (rep %% 7 == 0) z[sample(m, max(1, m %/% 3), TRUE)] <- z[1]
  a <- sparsemax(z); b <- sparsemax_bisect(z); c1 <- entmax15(z); d <- entmax15_bisect(z)
  res[[rep]] <- data.frame(m = m, sm_diff = max(abs(a - b)), sm_sum = abs(sum(a) - 1), sm_min = min(a), en_diff = max(abs(c1 - d)), en_sum = abs(sum(c1) - 1), en_min = min(c1)) }
R <- do.call(rbind, res)
out <- data.frame(check = c("sparsemax vs bisection (max abs diff)", "sparsemax sum - 1 (max abs)", "sparsemax min weight", "1.5-entmax vs bisection (max abs diff)", "1.5-entmax sum - 1 (max abs)", "1.5-entmax min weight"),
  value = c(max(R$sm_diff), max(R$sm_sum), min(R$sm_min), max(R$en_diff), max(R$en_sum), min(R$en_min)), tol = c(1e-9, 1e-9, 0, 1e-9, 1e-9, 0))
out$pass <- c(out$value[1:2] <= 1e-9, out$value[3] >= 0, out$value[4:5] <= 1e-9, out$value[6] >= 0); out$n_random_vectors <- nrow(R)
# worked examples
cat("sparsemax(c(2, 1.5, 0.1)) =", sparsemax(c(2, 1.5, 0.1)), "; 1.5-entmax(c(2, 1.5, 0.1)) =", entmax15(c(2, 1.5, 0.1)), "\n")
print(out, digits = 4, row.names = FALSE); dir.create(SA$out, recursive = TRUE, showWarnings = FALSE); gl_wcsv(out, file.path(SA$out, "unit_tests.csv")); if (!all(out$pass)) quit(status = 1)
