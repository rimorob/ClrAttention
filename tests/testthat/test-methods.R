# Checks shared by every method, and frozen results for the legacy ones.
# Legacy = CLR 2007 and the original attention CLR (aCLR); reference made by
# tests/make_legacy_reference.R from the package at commit 119ea8f.
# A failure in the "unchanged" test means a frontier change altered a legacy method.
ref <- readRDS(test_path("legacy_reference.rds"))

walk9 <- function(A) {
  P <- 0.5 * diag(nrow(A)) + 0.5 * A
  Pt <- diag(nrow(A)); for (i in 1:9) Pt <- Pt %*% P
  unname(Pt)
}
# largest absolute difference (expect_equal can turn a mismatch into a skip when
# the diffobj package is missing)
maxdiff <- function(a, b) max(abs(unname(a) - unname(b)))
fit <- function(X, combine, clip = FALSE, attention = FALSE, cap = 50L) {
  f <- ClrAttention$new(X)$estimate_mi(bins = 10, threads = 1)
  f$calibrate(combine = combine, clip = clip)
  out <- list(score = f$clr_scores)
  if (attention) {
    out$operator <- f$build_operator(softmax_keff = 10, softmax_cap = cap)$operator
    out$walk <- walk9(out$operator); out$result <- (out$walk + t(out$walk)) / 2
  } else out$result <- out$score
  out
}
# the two final methods (R/final_methods.R): operator = their attention matrix,
# walk = its 9-step lazy walk, result = the package function applied to the score
final <- function(X, local) {
  f <- fit(X, "stouffer")
  out <- list(score = f$score)
  out$operator <- clr:::.fm_attention(f$score, local, 10, lazy = FALSE)
  out$walk <- walk9(out$operator)
  out$result <- if (local) attention_local_width(f$score) else attention_unit_width(f$score)
  out
}
methods <- list(
  "CLR 2007" = function(X) fit(X, "euclidean"),
  "aCLR" = function(X) fit(X, "stouffer", clip = TRUE, attention = TRUE),
  "frontier, every gene a partner" = function(X)
    fit(X, "stouffer", attention = TRUE, cap = NULL),
  "final, unit attention width" = function(X) final(X, FALSE),
  "final, local attention width" = function(X) final(X, TRUE))
runs <- lapply(methods, function(m) m(ref$X))

test_that("legacy methods are unchanged", {
  expect_lt(maxdiff(runs[["CLR 2007"]]$score, ref$clr2007), 1e-10)
  expect_lt(maxdiff(runs[["aCLR"]]$score, ref$aclr_score), 1e-10)
  expect_lt(maxdiff(runs[["aCLR"]]$operator, ref$aclr_operator), 1e-10)
  expect_lt(maxdiff(runs[["aCLR"]]$result, ref$aclr), 1e-10)
})

for (m in names(methods)) {
  test_that(paste(m, "- finite, symmetric, no self-score"), {
    r <- runs[[m]]
    expect_true(all(is.finite(r$result)))
    expect_lt(maxdiff(r$result, t(r$result)), 1e-10)
    expect_true(all(diag(r$score) == 0))
  })
  test_that(paste(m, "- does not depend on gene order"), {
    o <- rev(seq_len(nrow(ref$X)))
    expect_lt(maxdiff(methods[[m]](ref$X[o, ])$result,
                      runs[[m]]$result[o, o]), 1e-8)
  })
}

for (m in setdiff(names(methods), "CLR 2007")) {
  test_that(paste(m, "- attention and walk rows are probabilities"), {
    r <- runs[[m]]
    for (P in list(r$operator, r$walk)) {
      expect_true(all(P >= 0))
      expect_equal(unname(rowSums(P)), rep(1, nrow(P)), tolerance = 1e-12)
    }
    expect_true(all(diag(r$operator) == 0))
    eff <- apply(r$operator, 1, function(w) { w <- w[w > 0]; exp(-sum(w * log(w))) })
    # a gene with 10 candidates or fewer uses them all equally (not with a fixed width)
    want <- pmin(10, rowSums(r$operator > 0))
    if (m != "final, unit attention width") expect_lt(maxdiff(eff, want), 1e-6)
  })
}

test_that("the partner limit and clipping apply to aCLR only", {
  n <- function(r) rowSums(r$operator > 0)
  expect_true(all(n(runs[["aCLR"]]) <= 50))
  expect_true(all(n(runs[[3]]) == nrow(ref$X) - 1))
  for (m in grep("^final", names(runs))) expect_true(all(n(runs[[m]]) == nrow(ref$X) - 1))
  expect_true(all(runs[["aCLR"]]$score >= 0))
  expect_true(any(runs[[3]]$score < 0))
})

test_that("no-limit softmax agrees between the dense and packed paths", {
  p <- clr_packed(ref$X, bins = 10, threads = 1)
  expect_equal(unname(as.matrix(softmax_operator(p, keff = 10, cap = NULL))),
               unname(runs[[3]]$operator), tolerance = 1e-5)
})

test_that("clipping is refused where it has no meaning", {
  mi <- bspline_mi(ref$X, bins = 10, threads = 1)
  expect_error(clr_calibrate(mi, combine = "euclidean", clip = TRUE), "clip")
  expect_error(clr_calibrate(mi, clip = NA), "clip")
})
