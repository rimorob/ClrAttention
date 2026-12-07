#!/usr/bin/env Rscript
# Null-calibrated softmax probe, PART 5 (docs/plans/null_softmax_probe_plan_part5.md). EXPLORATORY, DESCRIPTIVE, TRUTH-FREE: no truth file is read or scored. Run from the repo root.
#   Rscript analysis/null_softmax_probe/nsp5_run.R --ds m3d|ecomac [--perms 3] [--threads 4] [--genes 0] [--tag ""] [--ks 0,1,2,3,5,10,20,40] [--out results/null_softmax_probe/part5]
# Each gene is residualised on the top K eigengenes (right singular vectors of the row-centred, unscaled matrix); MI, z, s and a 3-permutation null are recomputed per K.
suppressPackageStartupMessages(source("analysis/global_temp_ladder/gt_lib.R"))
O <- gl_options(commandArgs(TRUE), list(ds = "", perms = 3L, threads = 4L, genes = 0L, tag = "", ks = "0,1,2,3,5,10,20,40", out = "results/null_softmax_probe/part5"))
stopifnot(O$ds %in% c("m3d", "ecomac")); dir.create(O$out, recursive = TRUE, showWarnings = FALSE)
say <- gl_say(file.path(O$out, sprintf("run_%s%s.log", O$ds, O$tag))); say("options: ", paste(names(O), unlist(O), sep = "=", collapse = " ")); T0 <- Sys.time()
ds <- O$ds; fn <- function(x) file.path(O$out, sprintf("%s_%s%s.csv", x, ds, O$tag)); smoke <- O$genes > 0L; NP <- O$perms; KS <- as.integer(strsplit(O$ks, ",")[[1]]); stopifnot(KS[1] == 0L)
P5 <- list(lafloor = -1e4, q = 0.99, trim = 0.05)

## ---- expression matrix (as nsp3_run.R; no truth lines) -------------------------------------------------------------------------------
load_X <- function(ds) {
  if (ds == "m3d") {
    m3d <- "data/E_coli_v4_Build_6"; base <- basename(m3d)
    raw <- utils::read.delim(file.path(m3d, paste0("avg_", base, "_exps466probes4297.tab")), check.names = FALSE)
    X <- as.matrix(raw[, -1]); rownames(X) <- vapply(strsplit(raw[[1]], "_"), function(p) p[length(p) - 1L], "")
  } else {
    X <- as.matrix(utils::read.delim("data/ecomac/EcoMAC.tsv", header = FALSE))
    rownames(X) <- utils::read.delim("data/ecomac/gene_names.tsv", header = FALSE, stringsAsFactors = FALSE)[[2]]
    plat <- utils::read.csv("data/ecomac/array_platform.csv", stringsAsFactors = FALSE)$platform
    X <- X[apply(X, 1, function(x) diff(range(x))) > 0, ]
    if (length(unique(plat)) > 1L) X <- suppressMessages(sva::ComBat(X, batch = factor(plat)))
  }
  X[apply(X, 1, function(x) diff(range(x))) > 0, ]
}
X <- load_X(ds); NEXP <- ncol(X); if (smoke) { set.seed(AD$seed); X <- X[sort(sample(nrow(X), O$genes)), , drop = FALSE] }
G <- nrow(X); say(sprintf("%s: %d genes x %d experiments%s; K grid %s; %d permutations", ds, G, NEXP, if (smoke) " [SMOKE SUBSET, stored-file gates skipped]" else "", O$ks, NP))
ut <- upper.tri(matrix(0, G, G))

## ---- eigengenes: right singular vectors of the row-centred (unscaled) matrix ------------------------------------------------------------
Xc <- X - rowMeans(X); tot <- sum(Xc^2); sv <- svd(Xc, nu = 0L, nv = min(max(KS), ncol(X), G)); V <- sv$v; cumvar <- cumsum(sv$d^2) / tot; rm(sv)
say(sprintf("SVD done: cumulative variance share of top 1, 2, 3, 5, 10, 20, 40 = %s", paste(sprintf("%.3f", cumvar[pmin(c(1, 2, 3, 5, 10, 20, 40), length(cumvar))]), collapse = " ")))
resid_K <- function(K) if (K == 0L) X else { Vk <- V[, seq_len(K), drop = FALSE]; Xc - (Xc %*% Vk) %*% t(Vk) }

## ---- log-space helpers and calibrations (parts 2 and 3, unchanged) -----------------------------------------------------------------------
l1m <- function(x) ifelse(x > -log(2), log(-expm1(x)), log1p(-exp(x)))
lae <- function(a, b) { m <- pmax(a, b); m + log(exp(a - m) + exp(b - m)) }
logit_comb <- function(la, lb) { l1a <- l1m(la); (l1a + l1m(lb)) - lae(la, lb + l1a) }
logit_stou <- function(za, zb, rho) { s <- (za + zb) / sqrt(2 * (1 + rho)); pnorm(s, log.p = TRUE) - pnorm(s, lower.tail = FALSE, log.p = TRUE) }
Zof <- function(LA) qnorm(LA, lower.tail = FALSE, log.p = TRUE)
rho_of <- function(Z) { a <- Z[ut]; b <- t(Z)[ut]; ok <- is.finite(a) & is.finite(b); stats::cor(a[ok], b[ok]) }
fillL <- function(LA, idx, form = "comb", Z = NULL, rho = NULL) { ok <- !is.na(idx); L <- matrix(NA_real_, nrow(idx), ncol(idx)); i <- row(idx)[ok]; j <- idx[ok]
  L[ok] <- if (form == "comb") logit_comb(LA[cbind(i, j)], LA[cbind(j, i)]) else logit_stou(Z[cbind(i, j)], Z[cbind(j, i)], rho); L }
floorLA <- function(LA) { LA[!is.na(LA) & LA < P5$lafloor] <- P5$lafloor; LA }
build_Q <- function(M) { LA <- matrix(NA_real_, G, G); for (i in seq_len(G)) { r <- rank(M[i, ], na.last = "keep", ties.method = "average"); LA[i, ] <- log((G - r) / (G - 1)) }; LA }
gamma_null_fit <- function(S1, SL, nperm) {                 # G0: exact gamma MLE per row from pooled permuted sufficient statistics
  n <- nperm * (G - 1); mu <- S1 / n; ml <- SL / n; s <- log(mu) - ml
  k <- (3 - s + sqrt((s - 3)^2 + 24 * s)) / (12 * s); for (it in 1:30) k <- pmax(k - (log(k) - digamma(k) - s) / (1 / k - trigamma(k)), 1e-3)
  list(shape = k, scale = mu / k, resid = max(abs(log(k) - digamma(k) - s))) }
fit_gamma_row <- function(x) {                              # part-2 trimmed free-shape gamma (used only for the K = 0 permutation-1 gate)
  xs <- sort(x); nk <- ceiling((1 - P5$trim) * length(xs)); xk <- pmax(xs[seq_len(nk)], 1e-300); cc <- xk[nk]; S1 <- sum(xk); SL <- sum(log(xk))
  nll <- function(par) { k <- exp(par[1]); th <- exp(par[2]); -((k - 1) * SL - S1 / th - nk * k * log(th) - nk * lgamma(k) - nk * pgamma(cc, k, scale = th, log.p = TRUE)) }
  m <- mean(xk); v <- stats::var(xk); st <- log(c(m^2 / v, v / m))
  o <- tryCatch(stats::optim(st, nll, method = "BFGS", control = list(maxit = 500)), error = function(e) NULL)
  if (is.null(o) || !is.finite(o$value)) o <- stats::optim(st, nll, method = "Nelder-Mead", control = list(maxit = 2000))
  c(shape = exp(o$par[1]), scale = exp(o$par[2])) }
Hrow <- function(W) { WL <- ifelse(W > 0, W * log(W), 0); exp(-rowSums(WL)) }
eff_a <- function(L) { has <- rowSums(!is.na(L)) > 0; mx <- suppressWarnings(apply(L, 1, max, na.rm = TRUE)); W <- exp(L - mx); W[is.na(W)] <- 0; W <- W / pmax(rowSums(W), 1e-300); e <- Hrow(W); e[!has] <- NA; e }
sm5 <- function(e) { e <- e[is.finite(e)]; c(median = stats::median(e), q10 = unname(quantile(e, .1)), q50 = unname(quantile(e, .5)), q90 = unname(quantile(e, .9)), mean = mean(e)) }

## ---- per K ---------------------------------------------------------------------------------------------------------------------------------
SUM <- list(); PG <- list(); idx0 <- NULL; ci0 <- NULL; cj0 <- NULL; s0 <- NULL; gate <- NULL
for (K in KS) {
  tK <- Sys.time(); R <- resid_K(K)
  f <- ad_fit(R, O$threads); M <- f$mi; C <- f$clr_scores; f$release(); rm(f); invisible(gc(verbose = FALSE))
  # recompute z (registered: zeroed diagonal, mean over G, sd with G - 1), unclipped and clipped Stouffer score, check the clipped one against the fit's scores
  M0 <- M; diag(M0) <- 0; mu <- rowSums(M0) / G; M0 <- M0 - mu; sdv <- sqrt(rowSums(M0^2) / (G - 1)); Z <- M0 / sdv; Z[!is.finite(Z)] <- 0; rm(M0)
  su <- (Z[ut] + t(Z)[ut]) / sqrt(2); sc <- (pmax(Z[ut], 0) + pmax(t(Z)[ut], 0)) / sqrt(2); chk <- max(abs(sc - C[ut])); rm(Z, sc)
  if (chk > 1e-9) stop("recomputed clipped s differs from clr_scores at K = ", K, ": ", chk)
  Tm <- gt_topmat(C); hasc <- !is.na(Tm$idx[, 1]); tau2 <- gt_tau_for_eff(Tm); v2e <- gt_effv(Tm, tau2)
  if (K == 0L) { idx0 <- Tm$idx; ok0 <- !is.na(idx0); ci0 <- row(idx0)[ok0]; cj0 <- idx0[ok0]; s0 <- C[cbind(ci0, cj0)]; hasc0 <- hasc }
  spear_s <- suppressWarnings(stats::cor(C[cbind(ci0, cj0)], s0, method = "spearman"))
  jac <- vapply(seq_len(G), function(g) { a <- idx0[g, ]; a <- a[!is.na(a)]; if (!length(a)) return(NA_real_); b <- Tm$idx[g, ]; b <- b[!is.na(b)]; length(intersect(a, b)) / length(union(a, b)) }, 0)
  ncand <- rowSums(!is.na(Tm$idx)); ncand_pairs <- sum(ncand); rm(C)
  say(sprintf("K = %d: observed fit done (chk %.1e); genes with candidates %d of %d; V2 tau %.4f; peak RSS %.2f GB", K, chk, sum(hasc), G, tau2, gl_vmhwm_gb()))
  # permuted fits: each residual gene's profile permuted independently across experiments (seeds ED$seed + 7000 + p), sufficient statistics and pooled rows kept
  Mp <- vector("list", NP); S1 <- numeric(G); SL <- numeric(G)
  for (p in seq_len(NP)) { fp <- ad_fit(ad_permute_genes(R, ED$seed + 7000L + p), O$threads); Mq <- fp$mi; diag(Mq) <- NA; Mp[[p]] <- Mq; S1 <- S1 + rowSums(Mq, na.rm = TRUE); SL <- SL + rowSums(log(pmax(Mq, 1e-300)), na.rm = TRUE); fp$release(); rm(fp, Mq); invisible(gc(verbose = FALSE)) }
  rm(R); invisible(gc(verbose = FALSE)); M_o <- M; diag(M_o) <- NA; rm(M)
  # (a) saturation: share of each observed row's MI values above the 99th percentile of the gene's own pooled permuted row (empirical), and above the fitted gamma 99th percentile (secondary)
  nf <- gamma_null_fit(S1, SL, NP); x99g <- qgamma(P5$q, nf$shape, scale = nf$scale)
  sat <- numeric(G); satg <- numeric(G)
  for (i in seq_len(G)) { pool <- unlist(lapply(Mp, function(m) m[i, -i]), use.names = FALSE); x <- M_o[i, -i]; sat[i] <- mean(x > unname(quantile(pool, P5$q, type = 7))); satg[i] <- mean(x > x99g[i]) }
  # gate (full runs, K = 0): permutation-1 refit reproduces the stored part-2 trimmed gamma shape median
  if (K == 0L && !smoke) { sh <- vapply(seq_len(G), function(i) fit_gamma_row(Mp[[1]][i, -i])[["shape"]], 0); g2 <- utils::read.csv(sprintf("results/null_softmax_probe/part2/gamma_shape_gof_%s.csv", ds)); g1 <- g2[g2$matrix == "perm1", ]
    vi <- utils::read.csv(sprintf("results/recipe_ladder/variant_info_%s.csv", ds))
    gate <- data.frame(check = c("K = 0 V2 tau vs stored", "K = 0 permutation 1 gamma shape median vs part-2 stored", "K = 0 max |recomputed s - clr_scores|"), got = c(tau2, stats::median(sh), chk), stored = c(vi$tau_global, g1$shape_median, 0),
      abs_rel_diff = c(abs(tau2 / vi$tau_global - 1), abs(stats::median(sh) / g1$shape_median - 1), chk), tol = c(1e-6, 1e-4, 1e-9)); gate$pass <- gate$abs_rel_diff <= gate$tol; utils::write.csv(gate, fn("gate"), row.names = FALSE); print(gate, digits = 6, row.names = FALSE)
    if (!all(gate$pass)) say("GATE FAILED (see gate CSV); results kept but flagged") }
  # (c) breadth on the K-specific candidates: Q-comb (own-row quantile) and G0 (permuted-row gamma, comb and stou), plain softmax (a)
  idxK <- Tm$idx; LQ <- build_Q(M_o); eq <- eff_a(fillL(LQ, idxK)); rm(LQ)
  LA <- matrix(NA_real_, G, G); LA[] <- pgamma(M_o, nf$shape, scale = nf$scale, lower.tail = FALSE, log.p = TRUE); LA <- floorLA(LA)
  eg <- eff_a(fillL(LA, idxK)); Zg <- Zof(LA); rg <- rho_of(Zg); egs <- eff_a(fillL(LA, idxK, "stou", Zg, rg)); rm(LA, Zg, Mp, M_o); invisible(gc(verbose = FALSE))
  hq <- hasc; s_q <- sm5(eq[hq]); s_g <- sm5(eg[hq]); s_gs <- sm5(egs[hq]); s_v2 <- sm5(v2e)
  SUM[[as.character(K)]] <- data.frame(dataset = ds, K = K, cum_variance_share = if (K == 0L) 0 else cumvar[K], n_genes = G, n_genes_with_candidate = sum(hasc), mean_candidates_per_gene = mean(ncand[hasc]),
    sat_median = stats::median(sat), sat_q10 = unname(quantile(sat, .1)), sat_q90 = unname(quantile(sat, .9)), sat_share_genes_gt_0.5 = mean(sat > 0.5), satG0gamma_median = stats::median(satg),
    jaccard_mean_vs_K0 = mean(jac, na.rm = TRUE), jaccard_median_vs_K0 = stats::median(jac, na.rm = TRUE), spearman_s_vs_s0_on_K0_candidates = spear_s, n_K0_candidate_pairs = length(ci0),
    Qcomb_eff_median = s_q[["median"]], Qcomb_eff_q10 = s_q[["q10"]], Qcomb_eff_q90 = s_q[["q90"]], Qcomb_eff_mean = s_q[["mean"]],
    G0comb_eff_median = s_g[["median"]], G0comb_eff_q10 = s_g[["q10"]], G0comb_eff_q90 = s_g[["q90"]], G0comb_eff_mean = s_g[["mean"]],
    G0stou_eff_median = s_gs[["median"]], G0stou_eff_q10 = s_gs[["q10"]], G0stou_eff_q90 = s_gs[["q90"]], G0stou_eff_mean = s_gs[["mean"]],
    G0_shape_median = stats::median(nf$shape), G0_shape_q10 = unname(quantile(nf$shape, .1)), G0_shape_q90 = unname(quantile(nf$shape, .9)), G0_newton_resid = nf$resid,
    V2_tau = tau2, V2_eff_median = s_v2[["median"]], unclipped_s_mean = mean(su), unclipped_s_sd = stats::sd(su), unclipped_s_share_gt_2 = mean(su > 2), max_abs_clipped_recompute_diff = chk, stringsAsFactors = FALSE)
  PG[[as.character(K)]] <- data.frame(dataset = ds, K = K, gene = seq_len(G), has_candidate = hasc, saturation = sat, jaccard_vs_K0 = jac, Qcomb_eff = eq, G0comb_eff = eg, G0stou_eff = egs, G0_shape = nf$shape)
  rm(su); invisible(gc(verbose = FALSE))
  say(sprintf("K = %d done (%.0f s): saturation median %.3f; Jaccard %.3f; Spearman %.3f; G0-comb eff median %.2f; Q-comb %.1f; peak RSS %.2f GB", K, as.numeric(difftime(Sys.time(), tK, units = "secs")), stats::median(sat), mean(jac, na.rm = TRUE), spear_s, s_g[["median"]], s_q[["median"]], gl_vmhwm_gb()))
  utils::write.csv(do.call(rbind, SUM), fn("summary"), row.names = FALSE)
}
utils::write.csv(do.call(rbind, PG), fn("per_gene"), row.names = FALSE)
S <- do.call(rbind, SUM); print(S[, c("K", "cum_variance_share", "sat_median", "sat_share_genes_gt_0.5", "jaccard_mean_vs_K0", "spearman_s_vs_s0_on_K0_candidates", "Qcomb_eff_median", "G0comb_eff_median", "G0stou_eff_median", "G0_shape_median")], digits = 4, row.names = FALSE)
works <- S$sat_median < 0.5 & S$jaccard_mean_vs_K0 >= 0.5 & S$G0comb_eff_median >= 2
say(sprintf("closing-rule components per K (this dataset): saturation<0.5 %s; retention>=0.5 %s; G0 eff>=2 %s; all three %s", paste(S$sat_median < 0.5, collapse = ","), paste(S$jaccard_mean_vs_K0 >= 0.5, collapse = ","), paste(S$G0comb_eff_median >= 2, collapse = ","), paste(works, collapse = ",")))
say(sprintf("done: %.0f s, peak RSS of the process %.2f GB (genes %d, permutations %d)", as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb(), G, NP))
