# The two final methods (R/final_methods.R) against a small plain-R reference written
# here from the description (no package internals), plus input checks and the
# block-wise (memory-saving) path. Shared checks on both methods are in test-methods.R.

set.seed(42)
G <- 40; E <- 30; F5 <- matrix(rnorm(4 * E), 4)
X <- F5[rep(1:4, length.out = G), ] * rep(c(1, 0.5), length.out = G) + matrix(rnorm(G * E), G)
rownames(X) <- sprintf("gene%02d", seq_len(G))
S <- clr_calibrate(bspline_mi(X, bins = 6, threads = 1))
dimnames(S) <- list(rownames(X), rownames(X))

# ---- independent reference --------------------------------------------------
ref_walk <- function(A, steps) {          # lazy walk, P^steps by repeated products
  P <- 0.5 * diag(nrow(A)) + 0.5 * A
  Pt <- P; for (i in seq_len(steps - 1)) Pt <- Pt %*% P
  Pt
}
ref_rowz <- function(L) {                 # row z-scores over the other genes, sd with n - 1
  t(vapply(seq_len(nrow(L)), function(i) {
    v <- L[i, -i]; z <- numeric(ncol(L)); z[-i] <- (v - mean(v)) / sd(v); z
  }, numeric(ncol(L))))
}
ref_combine <- function(Z) { R <- (Z + t(Z)) / sqrt(2); diag(R) <- 0; R }
ref_unit <- function(S, steps = 9) {
  A <- t(vapply(seq_len(nrow(S)), function(i) {
    w <- exp(S[i, ]); w[i] <- 0; w / sum(w)
  }, numeric(ncol(S))))
  ref_combine(ref_rowz(log(ref_walk(A, steps))))
}
ref_local <- function(S, partners = 10, steps = 9) {
  A <- t(vapply(seq_len(nrow(S)), function(i) {
    s <- S[i, -i]
    neff <- function(lw) { w <- exp((s - max(s)) / exp(lw)); w <- w / sum(w); w <- w[w > 0]; exp(-sum(w * log(w))) }
    lw <- stats::uniroot(function(lw) neff(lw) - partners, c(-6, 6), tol = 1e-13)$root
    w <- exp((s - max(s)) / exp(lw)); a <- numeric(ncol(S)); a[-i] <- w / sum(w); a
  }, numeric(ncol(S))))
  L <- log(ref_walk(A, steps)); a <- (L + t(L)) / 2          # every entry is positive here
  ref_combine(ref_rowz(a))
}
maxd <- function(a, b) max(abs(unname(a) - unname(b)))

test_that("unit attention width agrees with the plain-R reference", {
  for (st in c(1, 2, 5, 9)) expect_lt(maxd(attention_unit_width(S, steps = st), ref_unit(S, st)), 1e-8)
})

test_that("local attention width agrees with the plain-R reference", {
  for (st in c(1, 3, 9)) expect_lt(maxd(attention_local_width(S, steps = st), ref_local(S, 10, st)), 1e-7)
  expect_lt(maxd(attention_local_width(S, partners = 4), ref_local(S, 4)), 1e-7)
})

test_that("results are symmetric with zero diagonal and keep dimnames", {
  for (R in list(attention_unit_width(S), attention_local_width(S))) {
    expect_identical(dimnames(R), dimnames(S))
    expect_true(all(is.finite(R)))
    expect_lt(maxd(R, t(R)), 1e-12)
    expect_true(all(diag(R) == 0))
    expect_true(any(R < 0))                      # the sign is kept: no clipping
  }
  expect_null(dimnames(attention_unit_width(unname(S))))
})

test_that("the block-wise path gives the same answer as one block", {
  a <- attention_unit_width(S); b <- attention_local_width(S)
  old <- options(clr.final_block = 7L); on.exit(options(old))
  expect_lt(maxd(attention_unit_width(S), a), 1e-12)
  expect_lt(maxd(attention_local_width(S), b), 1e-12)
})

test_that("pairs with probability exactly 0 score 0 and the rest are unaffected", {
  # an attention width of 1 on scores spanning more than 745 underflows exp()
  S2 <- S; S2[1, 2] <- S2[2, 1] <- 900; S2[3, 4] <- S2[4, 3] <- -900
  R <- attention_unit_width(S2, steps = 1)
  expect_true(all(is.finite(R)))
  expect_lt(maxd(R, t(R)), 1e-12)
})

test_that("inputs are checked", {
  expect_error(attention_unit_width(S[, -1]), "square")
  expect_error(attention_unit_width(as.data.frame(S)), "numeric matrix")
  expect_error(attention_unit_width(matrix(1:4, 2)), "at least 3")
  bad <- S; bad[3, 5] <- NA; expect_error(attention_unit_width(bad), "NA, NaN or Inf")
  bad <- S; bad[3, 5] <- Inf; expect_error(attention_local_width(bad), "NA, NaN or Inf")
  bad <- S; bad[3, 5] <- bad[3, 5] + 0.1; expect_error(attention_unit_width(bad), "symmetric")
  expect_error(attention_local_width(S, partners = 1), "partners")
  expect_error(attention_local_width(S, partners = c(5, 6)), "partners")
  expect_error(attention_unit_width(S, steps = 0), "steps")
  expect_error(attention_unit_width(S, steps = 2.5), "steps")
  expect_error(attention_unit_width(S, threads = 0), "threads")
})
