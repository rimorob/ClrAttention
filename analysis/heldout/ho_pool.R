# Pooling of the organisms' log ratios, the test, the outcomes (docs/plans/heldout_plan_DRAFT.md sections 6 and 7). Source from the repository root.
# Random-effects average by restricted maximum likelihood; Hartung-Knapp-Sidik-Jonkman interval and test (t distribution, k - 1 degrees of freedom), unmodified variance factor.
# The functions reml_vec and pool are read unchanged from analysis/battery_power/bpw_sim.R (as analysis/heldout_power/scree_plot.R and hp_run.R do).
local({ bp <- readLines("analysis/battery_power/bpw_sim.R"); i <- grep("^reml_vec <- ", bp); j <- grep("^pool <- ", bp); stopifnot(length(i) == 1L, length(j) == 1L); eval(parse(text = bp[i:(j + 6)]), globalenv()) })
holmM <- function(P) { k <- ncol(P); o <- t(apply(P, 1, order)); A <- P; cm <- rep(0, nrow(P)); for (r in 1:k) { ix <- cbind(seq_len(nrow(P)), o[, r]); cm <- pmax(cm, pmin(1, (k - r + 1) * P[ix])); A[ix] <- cm }; A }   # as hp_run.R
# one pooled estimate from k organisms: est, V (within-organism variance of est)
ho_check_finite <- function(est, V, what = "pooling") { if (length(est) != length(V) || !all(is.finite(est)) || !all(is.finite(V)) || any(V < 0)) stop(what, ": an estimate or a variance is missing, non-finite or negative; stopping (no outcome is named from incomplete input)", call. = FALSE) }
ho_pool_one <- function(est, V, level = 0.95) {
  ho_check_finite(est, V, "ho_pool_one"); k <- length(est); if (k < 2L) return(data.frame(k = k, mu = if (k == 1L) est else NA_real_, se = NA_real_, lo = NA_real_, hi = NA_real_, t = NA_real_, df = NA_real_, p_better = NA_real_, p_worse = NA_real_, tau = NA_real_, pi_lo = NA_real_, pi_hi = NA_real_))
  r <- pool(matrix(est, 1), V); se <- r$se_hksj; t <- r$mu / se; if (!all(is.finite(c(r$mu, se, t, r$tau2)))) stop("ho_pool_one: the pooled estimate, its standard error or t is not finite (for example identical estimates with no spread); stopping", call. = FALSE); h <- stats::qt(1 - (1 - level) / 2, k - 1) * se
  pi <- if (k >= 3L) { hh <- stats::qt(1 - (1 - level) / 2, k - 2) * sqrt(r$tau2 + se^2); c(r$mu - hh, r$mu + hh) } else c(NA_real_, NA_real_)   # prediction interval for a new organism (Higgins, Thompson and Spiegelhalter 2009: t with k - 2 degrees of freedom)
  data.frame(k = k, mu = r$mu, se = se, lo = r$mu - h, hi = r$mu + h, t = t, df = k - 1, p_better = stats::pt(t, k - 1, lower.tail = FALSE), p_worse = stats::pt(t, k - 1), tau = sqrt(r$tau2), pi_lo = pi[1], pi_hi = pi[2]) }
# the equal-weight average: mean of the organisms, interval from their spread (t, k - 1 degrees of freedom)
ho_equal_weight <- function(est, level = 0.95) { k <- length(est); if (k < 2L) return(data.frame(k = k, mu = mean(est), lo = NA_real_, hi = NA_real_))
  se <- stats::sd(est) / sqrt(k); h <- stats::qt(1 - (1 - level) / 2, k - 1) * se; data.frame(k = k, mu = mean(est), lo = mean(est) - h, hi = mean(est) + h) }
# the scree table of the methods (as in analysis/heldout_power/scree_plot.R): x has columns method, role, dataset, est, var
ho_pool_methods <- function(x) {
  ho_check_finite(x$est, x$var, "ho_pool_methods"); p <- do.call(rbind, lapply(split(x, x$method), function(d) { r <- pool(matrix(d$est, 1), d$var); k <- nrow(d); t <- r$mu / r$se_hksj; h <- stats::qt(.975, k - 1) * r$se_hksj
    data.frame(method = d$method[1], role = d$role[1], datasets = k, pooled = r$mu, lo = r$mu - h, hi = r$mu + h, t = t, p_one_sided = stats::pt(t, k - 1, lower.tail = FALSE), spread = sqrt(r$tau2), ratio = exp(r$mu)) }))
  p <- p[order(-p$pooled), ]; rownames(p) <- NULL; p }
# outcome of the two primaries (plan section 7) from their per-organism estimates: est and V are k x 2 matrices (columns: unit width, local width)
ho_outcomes <- function(est, V, alpha = 0.05) {
  if (!is.matrix(est) || !identical(dim(est), dim(V)) || ncol(est) != 2L) stop("ho_outcomes: est and V must be k x 2 matrices", call. = FALSE); ho_check_finite(as.vector(est), as.vector(V), "ho_outcomes"); k <- nrow(est); res <- lapply(1:2, function(j) ho_pool_one(est[, j], V[, j])); if (k < 3L) return(list(pooled = res, outcome = rep(if (k == 2L) "Estimates only (two organisms)" else "Feasibility result only (fewer than two organisms)", 2), p_up = c(NA, NA), p_dn = c(NA, NA)))
  up <- holmM(cbind(res[[1]]$p_better, res[[2]]$p_better))[1, ]; dn <- holmM(cbind(res[[1]]$p_worse, res[[2]]$p_worse))[1, ]
  list(pooled = res, p_up = up, p_dn = dn, outcome = ifelse(up < alpha, "Pass", ifelse(dn < alpha, "Fail", "Inconclusive"))) }
# organisms in which CLR 2007 is significantly better than a method (combined variance, Holm over the organisms, one-sided)
ho_clr_better <- function(est, V, alpha = 0.05) { ho_check_finite(est, V, "ho_clr_better"); p <- stats::pnorm(est / sqrt(V)); adj <- holmM(matrix(p, 1)); list(p = p, adj = adj[1, ], flagged = which(adj[1, ] < alpha)) }
