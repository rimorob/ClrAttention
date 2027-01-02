# Made-up organisms for the tests of the held-out chain. No real data.
ho_synthetic <- function(org = "synth", seed = 1L, G = 200L, n = 80L, n_reg = 40L, strength = 0.7, two_truths = FALSE, with_operon = TRUE, n_groups = 8L) {
  set.seed(seed); genes <- sprintf("%s_g%04d", org, seq_len(G)); X <- matrix(rnorm(G * n), G, n, dimnames = list(genes, NULL))
  fac <- matrix(rnorm(6 * n), 6, n); ld <- matrix(0, G, 6); ld[cbind(seq_len(G), sample(6, G, TRUE))] <- runif(G, 0.3, 0.9); X <- X + ld %*% fac
  regs <- seq_len(n_reg); mk <- function(shift) { do.call(rbind, lapply(regs, function(r) { t <- sample(setdiff(seq_len(G), r), sample(8:40, 1)); data.frame(regulator = genes[r], target = genes[t]) })) }
  e1 <- mk(0); for (r in regs) { t <- match(e1$target[e1$regulator == genes[r]], genes); X[t, ] <- X[t, ] + strength * rep(X[r, ], each = length(t)) * sample(c(-1, 1), length(t), TRUE) * 0 + strength * matrix(X[r, ], length(t), n, byrow = TRUE) }
  operon <- if (with_operon) { o <- rep(NA_character_, G); v <- seq(1, G - 2, by = 7); for (k in seq_along(v)) o[v[k]:(v[k] + 2)] <- paste0("op", k); setNames(o, genes) } else NULL
  profiles <- data.frame(id = sprintf("p%03d", seq_len(n)), group = rep(sprintf("study%02d", seq_len(8)), length.out = n), condition = rep(sprintf("cond%02d", seq_len(n / 2)), each = 2))
  T1 <- ho_truth("a", e1, genes, operon = operon); truths <- list(a = T1); ts <- list(main = list(truths = "a"))
  if (two_truths) { e2 <- mk(1); truths$b <- ho_truth("b", e2, genes, operon = operon); ts$main$truths <- c("a", "b") }
  if (with_operon) ts$drop_operon <- list(truths = ts$main$truths, drop_operon_tf = TRUE)
  ho_common(org, X, profiles, truths, ts, hashes = data.frame(file = "made-up", sha256 = "none"), inclusion_flags = list(no_overlap = TRUE, not_inferred = TRUE)) }
