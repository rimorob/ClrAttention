#!/usr/bin/env Rscript
# Null-calibrated softmax probe, PART 3 (docs/plans/null_softmax_probe_plan_part3.md). EXPLORATORY, DESCRIPTIVE, TRUTH-FREE: no truth file is read or scored. Run from the repo root.
#   Rscript analysis/null_softmax_probe/nsp3_run.R --ds m3d|ecomac [--perms 10] [--threads 4] [--genes 0] [--tag ""] [--out results/null_softmax_probe/part3]
# C1 chi-square fixed df (scale only), C2 chi-square df fitted on the permuted matrices, G0 gamma fitted to the permuted row, Q0 empirical null quantile of the permuted row;
# second step comb or stou; part-2 Q-comb and X-comb and part-1 N as references. Held-out abstention check: permutation P against a null from 1..P-1.
suppressPackageStartupMessages(source("analysis/global_temp_ladder/gt_lib.R"))
O <- gl_options(commandArgs(TRUE), list(ds = "", perms = 10L, threads = 4L, genes = 0L, tag = "", out = "results/null_softmax_probe/part3"))
stopifnot(O$ds %in% c("m3d", "ecomac"), O$perms >= 2L); dir.create(O$out, recursive = TRUE, showWarnings = FALSE)
say <- gl_say(file.path(O$out, sprintf("run_%s%s.log", O$ds, O$tag))); say("options: ", paste(names(O), unlist(O), sep = "=", collapse = " ")); T0 <- Sys.time()
ds <- O$ds; fn <- function(x) file.path(O$out, sprintf("%s_%s%s.csv", x, ds, O$tag)); smoke <- O$genes > 0L; NP <- O$perms
P3 <- list(trim = 0.05, ocap = 1e300, s_eval = 2:6, slope_win = 0.5, slope_min = 1.5, lafloor = -1e4)

## ---- expression matrix (as nsp_run.R / sb_load_ecoli without truth lines) ------------------------------------------------------------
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
G <- nrow(X); B <- as.integer(round(sqrt((1 + sqrt(1 + 24 * NEXP)) / 2))); DF1 <- (B - 1)^2; K1 <- DF1 / 2
say(sprintf("%s: %d genes x %d experiments%s; B = %d, fixed df = %d (shape %g)", ds, G, NEXP, if (smoke) " [SMOKE SUBSET, gates skipped]" else "", B, DF1, K1))
ut <- upper.tri(matrix(0, G, G))

## ---- log-space helpers (part 2) ------------------------------------------------------------------------------------------------------
l1m <- function(x) ifelse(x > -log(2), log(-expm1(x)), log1p(-exp(x)))
lae <- function(a, b) { m <- pmax(a, b); m + log(exp(a - m) + exp(b - m)) }
logit_comb <- function(la, lb) { l1a <- l1m(la); (l1a + l1m(lb)) - lae(la, lb + l1a) }
logit_stou <- function(za, zb, rho) { s <- (za + zb) / sqrt(2 * (1 + rho)); pnorm(s, log.p = TRUE) - pnorm(s, lower.tail = FALSE, log.p = TRUE) }
lN <- function(s) pnorm(s, log.p = TRUE) - pnorm(s, lower.tail = FALSE, log.p = TRUE)
Zof <- function(LA) qnorm(LA, lower.tail = FALSE, log.p = TRUE)
rho_of <- function(Z) { a <- Z[ut]; b <- t(Z)[ut]; ok <- is.finite(a) & is.finite(b); stats::cor(a[ok], b[ok]) }
mk <- function(LA) { Z <- Zof(LA); list(comb = list(form = "comb", LA = LA), stou = list(form = "stou", Z = Z, rho = rho_of(Z))) }
cal_logit <- function(cal, i, j) if (cal$form == "comb") logit_comb(cal$LA[cbind(i, j)], cal$LA[cbind(j, i)]) else logit_stou(cal$Z[cbind(i, j)], cal$Z[cbind(j, i)], cal$rho)
fillL <- function(cal, idx) { ok <- !is.na(idx); L <- matrix(NA_real_, nrow(idx), ncol(idx)); L[ok] <- cal_logit(cal, row(idx)[ok], idx[ok]); L }
top_stats <- function(L) { has <- rowSums(!is.na(L)) > 0; t1 <- rep(NA_real_, nrow(L)); t10 <- t1
  for (g in which(has)) { l <- sort(L[g, !is.na(L[g, ])], decreasing = TRUE); t1[g] <- l[1]; t10[g] <- mean(l[seq_len(min(10, length(l)))]) }; list(t1 = t1, t10 = t10) }
floorLA <- function(LA) { nfl <- sum(LA < P3$lafloor, na.rm = TRUE); LA[!is.na(LA) & LA < P3$lafloor] <- P3$lafloor; attr(LA, "n_floored") <- nfl; LA }

## ---- part-2 calibrations (Q: row-background quantile; X: per-row free-shape trimmed gamma), reference rows ----------------------------------
build_Q <- function(M) { LA <- matrix(NA_real_, G, G); for (i in seq_len(G)) { r <- rank(M[i, ], na.last = "keep", ties.method = "average"); LA[i, ] <- log((G - r) / (G - 1)) }; LA }
fit_gamma_row <- function(x) {
  xs <- sort(x); nk <- ceiling((1 - P3$trim) * length(xs)); xk <- pmax(xs[seq_len(nk)], 1e-300); cc <- xk[nk]; S1 <- sum(xk); SL <- sum(log(xk))
  nll <- function(par) { k <- exp(par[1]); th <- exp(par[2]); -((k - 1) * SL - S1 / th - nk * k * log(th) - nk * lgamma(k) - nk * pgamma(cc, k, scale = th, log.p = TRUE)) }
  m <- mean(xk); v <- stats::var(xk); st <- log(c(m^2 / v, v / m))
  o <- tryCatch(stats::optim(st, nll, method = "BFGS", control = list(maxit = 500)), error = function(e) NULL)
  if (is.null(o) || !is.finite(o$value)) o <- stats::optim(st, nll, method = "Nelder-Mead", control = list(maxit = 2000))
  c(shape = exp(o$par[1]), scale = exp(o$par[2]), conv = o$convergence) }
build_X <- function(M) {
  LA <- matrix(NA_real_, G, G); fit <- matrix(NA_real_, G, 4, dimnames = list(NULL, c("shape", "scale", "conv", "prop_above_fit99")))
  for (i in seq_len(G)) { x <- M[i, ]; ok <- !is.na(x); pr <- fit_gamma_row(x[ok]); k <- pr[["shape"]]; th <- pr[["scale"]]
    LA[i, ok] <- pgamma(x[ok], k, scale = th, lower.tail = FALSE, log.p = TRUE); fit[i, ] <- c(k, th, pr[["conv"]], mean(x[ok] > qgamma(0.99, k, scale = th))) }
  list(LA = floorLA(LA), fit = fit) }

## ---- part-3 calibrations -------------------------------------------------------------------------------------------------------------
trim_fit_scale <- function(x, k) {                          # scale only, shape k fixed, trimmed ML (lowest ceiling(0.95 n), conditional on x <= c)
  xs <- sort(x); nk <- ceiling((1 - P3$trim) * length(xs)); xk <- pmax(xs[seq_len(nk)], 1e-300); cc <- xk[nk]; S1 <- sum(xk); SL <- sum(log(xk))
  nll <- function(u) { th <- exp(u); -((k - 1) * SL - S1 / th - nk * k * u - nk * lgamma(k) - nk * pgamma(cc, k, scale = th, log.p = TRUE)) }
  u0 <- log(mean(xk) / k); o <- stats::optimize(nll, c(u0 - 3, u0 + 5), tol = 1e-10); c(scale = exp(o$minimum), edge = as.numeric(abs(o$minimum - (u0 - 3)) < 1e-3 || abs(o$minimum - (u0 + 5)) < 1e-3)) }
build_chisq <- function(M, k) {
  LA <- matrix(NA_real_, G, G); th <- numeric(G); x99 <- numeric(G); pr <- numeric(G); edge <- 0
  for (i in seq_len(G)) { x <- M[i, ]; ok <- !is.na(x); f1 <- trim_fit_scale(x[ok], k); th[i] <- f1[["scale"]]; edge <- edge + f1[["edge"]]
    LA[i, ok] <- pgamma(x[ok], k, scale = th[i], lower.tail = FALSE, log.p = TRUE); x99[i] <- qgamma(0.99, k, scale = th[i]); pr[i] <- mean(x[ok] > x99[i]) }
  list(LA = floorLA(LA), scale = th, x99 = x99, prop = pr, n_edge = edge) }
gamma_null_fit <- function(sel) {                           # G0: exact gamma MLE per row from pooled permuted sufficient statistics
  n <- length(sel) * (G - 1); mu <- rowSums(S1m[, sel, drop = FALSE]) / n; ml <- rowSums(SLm[, sel, drop = FALSE]) / n; s <- log(mu) - ml
  k <- (3 - s + sqrt((s - 3)^2 + 24 * s)) / (12 * s); for (it in 1:30) k <- pmax(k - (log(k) - digamma(k) - s) / (1 / k - trigamma(k)), 1e-3)
  list(shape = k, scale = mu / k, resid = max(abs(log(k) - digamma(k) - s)), n = n) }
build_G0 <- function(M, nf) {
  LA <- matrix(NA_real_, G, G); x99 <- qgamma(0.99, nf$shape, scale = nf$scale)
  LA[] <- pgamma(M, nf$shape, scale = nf$scale, lower.tail = FALSE, log.p = TRUE)       # column-major: the row index varies fastest, so the row parameters recycle correctly
  pr <- vapply(seq_len(G), function(i) { x <- M[i, ]; mean(x[!is.na(x)] > x99[i]) }, 0)
  list(LA = floorLA(LA), x99 = x99, prop = pr) }
build_Q0 <- function(M, Mp, sel) {                          # Mp: list of permuted MI matrices (NA diagonal); sel: permutations pooled
  LA <- matrix(NA_real_, G, G); n <- length(sel) * (G - 1); qfl <- 1 / (n + 1)
  for (i in seq_len(G)) { pool <- sort(unlist(lapply(sel, function(p) Mp[[p]][i, -i]), use.names = FALSE)); x <- M[i, -i]
    le <- findInterval(x, pool); lt <- findInterval(x, pool, left.open = TRUE); q <- pmax(((n - le) + 0.5 * (le - lt)) / n, qfl); LA[i, -i] <- log(q) }
  attr(LA, "log_floor") <- log(qfl); LA }
C2_k <- function(sel) {                                      # shared shape k, per-row scale profiled out (mean/k), rows pooled over the permutations in sel
  n <- length(sel) * (G - 1); mu <- rowSums(S1m[, sel, drop = FALSE]) / n; ml <- rowSums(SLm[, sel, drop = FALSE]) / n
  ll <- function(lk) { k <- exp(lk); sum(n * ((k - 1) * ml - k - k * log(mu / k) - lgamma(k))) }
  exp(stats::optimize(ll, c(log(0.5), log(2000)), maximum = TRUE, tol = 1e-10)$maximum) }

## ---- observed fit: candidates, V2, local (as parts 1 and 2) --------------------------------------------------------------------------
f <- ad_fit(X, O$threads); MIo <- f$mi; C <- f$clr_scores; f$release(); rm(f); invisible(gc(verbose = FALSE))
say(sprintf("observed fit done; peak RSS %.2f GB", gl_vmhwm_gb()))
Tm <- gt_topmat(C); hasc <- !is.na(Tm$idx[, 1]); say(sprintf("genes with at least one positive candidate: %d of %d", sum(hasc), G))
tau2 <- gt_tau_for_eff(Tm); v2e <- rep(NA_real_, G); v2e[hasc] <- gt_effv(Tm, tau2)
loc_w <- function(s, keff = 10) if (length(s) <= keff) rep(1 / length(s), length(s)) else clr:::.softmax_weights(s, keff)
w2eff <- function(w) exp(-sum(w[w > 0] * log(w[w > 0])))
loc_eff <- rep(NA_real_, G); loc_mw <- rep(NA_real_, G); v2_mw <- rep(NA_real_, G)
for (g in which(hasc)) { s <- Tm$sc[g, ]; s <- s[!is.na(s)]; w <- loc_w(s); loc_eff[g] <- w2eff(w); loc_mw[g] <- max(w) }
w2 <- gt_w(Tm, tau2); w2 <- w2 / pmax(rowSums(w2), 1e-300); v2_mw[hasc] <- apply(w2[hasc, , drop = FALSE], 1, max); rm(w2)
rowmax <- Tm$rowmax; rowmax[!is.finite(rowmax)] <- NA
spear <- function(mw) suppressWarnings(stats::cor(rowmax[hasc], mw[hasc], method = "spearman"))
idx_reg <- Tm$idx; okc <- !is.na(idx_reg); ci <- row(idx_reg)[okc]; cj <- idx_reg[okc]
wi <- which(ut & C >= P3$slope_min); wi_i <- (wi - 1L) %% G + 1L; wi_j <- (wi - 1L) %/% G + 1L; ws <- C[wi]; rm(wi, C); invisible(gc(verbose = FALSE))
M_o <- MIo; diag(M_o) <- NA; rm(MIo)

## ---- permuted fits, matrices kept (NA diagonal) -----------------------------------------------------------------------------------------
Mp <- vector("list", NP); S1m <- matrix(NA_real_, G, NP); SLm <- matrix(NA_real_, G, NP); Tm_hold <- NULL
for (p in seq_len(NP)) {
  fp <- ad_fit(ad_permute_genes(X, ED$seed + 7000L + p), O$threads); M <- fp$mi; diag(M) <- NA; Mp[[p]] <- M
  if (p == NP) Tm_hold <- gt_topmat(fp$clr_scores)
  S1m[, p] <- rowSums(M, na.rm = TRUE); SLm[, p] <- rowSums(log(pmax(M, 1e-300)), na.rm = TRUE); fp$release(); rm(fp, M); invisible(gc(verbose = FALSE))
  say(sprintf("permutation %d fitted (seed %d); peak RSS %.2f GB", p, ED$seed + 7000L + p, gl_vmhwm_gb())) }
rm(X); invisible(gc(verbose = FALSE))
sel_all <- seq_len(NP); sel_ho <- seq_len(NP - 1L)

## ---- shared shape (C2) and calibrations on the observed matrix (null from all permutations) --------------------------------------------
k2_all <- C2_k(sel_all); k2_ho <- C2_k(sel_ho); say(sprintf("C2 df (all %d permutations) = %.4f (shape %.4f); held-out null (1..%d) df = %.4f; fixed df = %d", NP, 2 * k2_all, k2_all, NP - 1L, 2 * k2_ho, DF1))
LREG <- list(); LSL <- list(); FIT <- list(); SAT <- NULL; GOF <- list(); LAFL <- list()
extract <- function(cals, prefix) for (fm in c("comb", "stou")) { nm <- paste0(prefix, "-", fm); LREG[[nm]] <<- fillL(cals[[fm]], idx_reg); LSL[[nm]] <<- cal_logit(cals[[fm]], wi_i, wi_j) }
gof_row <- function(label, prop, extra = NULL) data.frame(dataset = ds, fit = label, share_rows_prop_above_fit99_gt_1pct = mean(prop > 0.01), median_prop_above_fit99 = stats::median(prop), q10_prop = unname(quantile(prop, .1)), q90_prop = unname(quantile(prop, .9)), stringsAsFactors = FALSE)
tm <- function(label, t0) say(sprintf("  %s built (%.0f s); peak RSS %.2f GB", label, as.numeric(difftime(Sys.time(), t0, units = "secs")), gl_vmhwm_gb()))
t0 <- Sys.time(); r <- build_chisq(M_o, K1); cl <- mk(r$LA); extract(cl, "C1"); GOF$C1 <- gof_row("C1 observed rows (fixed df)", r$prop); FIT$C1 <- c(rho = cl$stou$rho, n_floored = attr(r$LA, "n_floored"), n_scale_at_search_edge = r$n_edge, scale_median = stats::median(r$scale)); LAFL$C1 <- mean(r$LA[cbind(ci, cj)] <= P3$lafloor | r$LA[cbind(cj, ci)] <= P3$lafloor); rm(r, cl); tm("C1", t0)
t0 <- Sys.time(); r <- build_chisq(M_o, k2_all); cl <- mk(r$LA); extract(cl, "C2"); GOF$C2 <- gof_row("C2 observed rows (fitted df)", r$prop); FIT$C2 <- c(rho = cl$stou$rho, n_floored = attr(r$LA, "n_floored"), n_scale_at_search_edge = r$n_edge, scale_median = stats::median(r$scale)); LAFL$C2 <- mean(r$LA[cbind(ci, cj)] <= P3$lafloor | r$LA[cbind(cj, ci)] <= P3$lafloor); rm(r, cl); tm("C2", t0)
t0 <- Sys.time(); nfa <- gamma_null_fit(sel_all); r <- build_G0(M_o, nfa); cl <- mk(r$LA); extract(cl, "G0"); GOF$G0 <- gof_row("G0 observed rows (null fit from all permutations)", r$prop)
FIT$G0 <- c(rho = cl$stou$rho, n_floored = attr(r$LA, "n_floored"), newton_resid = nfa$resid, scale_median = stats::median(nfa$scale)); LAFL$G0 <- mean(r$LA[cbind(ci, cj)] <= P3$lafloor | r$LA[cbind(cj, ci)] <= P3$lafloor); rm(r, cl); tm("G0", t0)
t0 <- Sys.time(); LA <- build_Q0(M_o, Mp, sel_all); qfl <- attr(LA, "log_floor"); atf <- function(a) a <= qfl + 1e-9
a1 <- atf(LA[cbind(ci, cj)]); a2 <- atf(LA[cbind(cj, ci)]); cl <- mk(LA); extract(cl, "Q0"); FIT$Q0 <- c(rho = cl$stou$rho, n_floored = 0, p_floor_q = exp(qfl)); rm(cl, LA); tm("Q0", t0)
t0 <- Sys.time(); LAq <- build_Q(M_o); cl <- mk(LAq); LREG[["Q-comb"]] <- fillL(cl$comb, idx_reg); LSL[["Q-comb"]] <- cal_logit(cl$comb, wi_i, wi_j); rm(cl, LAq)
r <- build_X(M_o); cl <- mk(r$LA); LREG[["X-comb"]] <- fillL(cl$comb, idx_reg); LSL[["X-comb"]] <- cal_logit(cl$comb, wi_i, wi_j); XSHAPE <- r$fit[, "shape"]; rm(cl, r); tm("Q-comb, X-comb reference", t0)
LREG[["N"]] <- { L <- Tm$sc; L[] <- lN(Tm$sc); L[is.na(Tm$sc)] <- NA; L }; LSL[["N"]] <- lN(ws)
invisible(gc(verbose = FALSE))
# saturation of Q0 at the p floor (registered candidate pairs); ties at the top logit per gene for every variant
sat_both <- a1 & a2; sat_eith <- a1 | a2; top_i <- row(idx_reg)[okc]
top_sat <- as.vector(tapply(sat_both, top_i, any))
SAT <- data.frame(dataset = ds, calibration = "Q0", n_candidate_pairs = length(ci), q_floor = exp(qfl), share_pairs_both_q_at_floor = mean(sat_both), share_pairs_either_q_at_floor = mean(sat_eith), share_genes_with_a_saturated_candidate = mean(top_sat),
                  share_pairs_either_tail_at_lafloor_G0 = LAFL$G0, share_pairs_either_tail_at_lafloor_C1 = LAFL$C1, share_pairs_either_tail_at_lafloor_C2 = LAFL$C2)
utils::write.csv(SAT, fn("saturation"), row.names = FALSE); print(SAT, digits = 4, row.names = FALSE)

## ---- shape tables ------------------------------------------------------------------------------------------------------------------------
nfh <- gamma_null_fit(sel_ho)
SHP <- data.frame(dataset = ds, N_experiments = NEXP, B = B, C1_df_fixed = DF1, C1_shape = K1, C2_df_all_perms = 2 * k2_all, C2_df_heldout_null = 2 * k2_ho, C2_shape_all = k2_all,
  G0_shape_median = stats::median(nfa$shape), G0_shape_q10 = unname(quantile(nfa$shape, .1)), G0_shape_q90 = unname(quantile(nfa$shape, .9)), G0_shape_min = min(nfa$shape), G0_shape_max = max(nfa$shape),
  G0_shape_median_heldout_null = stats::median(nfh$shape), X_ref_observed_row_shape_median = stats::median(XSHAPE), X_ref_observed_row_shape_q10 = unname(quantile(XSHAPE, .1)), X_ref_observed_row_shape_q90 = unname(quantile(XSHAPE, .9)),
  part2_wrong_shape_reference = 18, correct_shape_reference = K1)
utils::write.csv(SHP, fn("shapes"), row.names = FALSE); print(t(SHP), digits = 5)
# held-out calibration check of G0: proportion of the permutation-NP rows above the null 99th percentile fitted from permutations 1..NP-1
x99h <- qgamma(0.99, nfh$shape, scale = nfh$scale); prh <- vapply(seq_len(G), function(i) { x <- Mp[[NP]][i, ]; mean(x[!is.na(x)] > x99h[i]) }, 0)
GOF$G0ho <- gof_row(sprintf("G0 held-out permutation %d rows (null fit from 1..%d)", NP, NP - 1L), prh)
GF <- do.call(rbind, GOF); utils::write.csv(GF, fn("gof_tail"), row.names = FALSE); print(GF, digits = 4, row.names = FALSE)

## ---- conversions and effective partners (parts 1-2) --------------------------------------------------------------------------------------
Hrow <- function(W, self = NULL) { WL <- ifelse(W > 0, W * log(W), 0); h <- -rowSums(WL); if (!is.null(self)) h <- h - ifelse(self > 0, self * log(self), 0); exp(h) }
summ <- function(x) c(mean = mean(x), median = stats::median(x), q10 = unname(quantile(x, .1)), q50 = unname(quantile(x, .5)), q90 = unname(quantile(x, .9)), min = min(x), max = max(x))
rows <- list(); pg <- data.frame(gene = seq_len(G), has_candidate = hasc, local = loc_eff, V2 = v2e)
do_variant <- function(L, label, calname, form) {
  has <- rowSums(!is.na(L)) > 0
  mx <- suppressWarnings(apply(L, 1, max, na.rm = TRUE)); La <- L - mx; Wa <- exp(La); Wa[is.na(Wa)] <- 0; Wa <- Wa / pmax(rowSums(Wa), 1e-300); ea <- Hrow(Wa); ea[!has] <- NA; mwa <- apply(Wa, 1, max); mwa[!has] <- NA
  Ob <- exp(pmin(L, log(P3$ocap))); Ob[is.na(Ob)] <- 0; den <- 1 + rowSums(Ob); Wb <- Ob / den; self <- 1 / den; eb <- Hrow(Wb, self); mwb <- apply(Wb, 1, max)
  ntop <- vapply(seq_len(nrow(L)), function(g) if (has[g]) sum(L[g, ] >= mx[g] - 1e-9, na.rm = TRUE) else NA_integer_, 0L)
  for (cv in c("a", "b")) { id <- paste0(label, "-", cv); e <- if (cv == "a") ea else eb; mw <- if (cv == "a") mwa else mwb; ee <- e[has]
    pg[[paste0(id, "_eff")]] <<- e; if (cv == "b") pg[[paste0(id, "_self")]] <<- self
    sp <- suppressWarnings(stats::cor(rowmax[has], mw[has], method = "spearman")); sm <- summ(ee)
    rows[[id]] <<- data.frame(dataset = ds, variant = id, calibration = calname, second_step = form, conversion = cv, n_genes = length(ee), t(sm), q90_minus_q10 = sm[["q90"]] - sm[["q10"]], share_eff_lt_1.5 = mean(ee < 1.5),
      self_mass_mean = if (cv == "b") mean(self[has]) else NA, self_mass_median = if (cv == "b") stats::median(self[has]) else NA, share_self_gt_0.5 = if (cv == "b") mean(self[has] > 0.5) else NA,
      spearman_rowmaxs_rowmaxweight = sp, share_genes_top_logit_tied = mean(ntop[has] > 1), logit_top1_median = stats::median(mx[has]), n_genes_no_candidate = sum(!has), stringsAsFactors = FALSE) } }
for (k in names(LREG)) { pr <- strsplit(k, "-", fixed = TRUE)[[1]]; do_variant(LREG[[k]], k, pr[1], if (length(pr) > 1) pr[2] else NA) }
ref_rows <- list(local = list(e = loc_eff, mw = loc_mw), V2 = list(e = v2e, mw = v2_mw))
for (id in names(ref_rows)) { ee <- ref_rows[[id]]$e[hasc]; sm <- summ(ee)
  rows[[id]] <- data.frame(dataset = ds, variant = id, calibration = NA, second_step = NA, conversion = NA, n_genes = length(ee), t(sm), q90_minus_q10 = sm[["q90"]] - sm[["q10"]], share_eff_lt_1.5 = mean(ee < 1.5), self_mass_mean = NA, self_mass_median = NA, share_self_gt_0.5 = NA,
    spearman_rowmaxs_rowmaxweight = spear(ref_rows[[id]]$mw), share_genes_top_logit_tied = NA, logit_top1_median = NA, n_genes_no_candidate = sum(!hasc), stringsAsFactors = FALSE) }
R <- do.call(rbind, rows); lad <- utils::read.csv("results/global_temp_ladder/effective_partners.csv", stringsAsFactors = FALSE); lad <- lad[lad$dataset == ds, ]
R$nearest_ladder_op <- vapply(R$median, function(m) lad$op[which.min(abs(lad$eff_median - m))], "")
utils::write.csv(R, fn("effective_partners"), row.names = FALSE); utils::write.csv(pg, fn("per_gene"), row.names = FALSE)
print(R[, c("variant", "mean", "median", "q10", "q90", "min", "max", "share_eff_lt_1.5", "self_mass_median", "share_genes_top_logit_tied")], digits = 4, row.names = FALSE)

## ---- equivalence with Q-comb and with N on the registered candidate pairs ---------------------------------------------------------------------
sp2 <- function(a, b) { ok <- is.finite(a) & is.finite(b); suppressWarnings(stats::cor(a[ok], b[ok], method = "spearman")) }
lv <- lapply(LREG, function(L) L[okc]); EQ <- do.call(rbind, lapply(names(lv), function(k) data.frame(dataset = ds, pairs = "registered candidate pairs", n = length(ci), variant = k, spearman_with_Q_comb = sp2(lv[[k]], lv[["Q-comb"]]), spearman_with_N = sp2(lv[[k]], lv[["N"]]))))
utils::write.csv(EQ, fn("equivalence"), row.names = FALSE); print(EQ, digits = 4, row.names = FALSE); rm(lv)

## ---- local slope of the logit with respect to the registered s (part 2 estimator) ---------------------------------------------------------------
SL <- do.call(rbind, lapply(names(LSL), function(k) do.call(rbind, lapply(P3$s_eval, function(s0) { w <- abs(ws - s0) <= P3$slope_win & is.finite(LSL[[k]]); x <- ws[w]; y <- LSL[[k]][w]
  b <- if (length(x) > 2) stats::cov(x, y) / stats::var(x) else NA; data.frame(dataset = ds, variant = k, s = s0, n_pairs = length(x), slope = b, equiv_tau = ifelse(is.finite(b) & b > 0, 1 / b, Inf), logit_mean = mean(y), logit_sd = stats::sd(y), V2_tau = tau2) }))))
utils::write.csv(SL, fn("slopes"), row.names = FALSE); print(SL[SL$s %in% c(2, 4, 6), c("variant", "s", "n_pairs", "slope", "equiv_tau")], digits = 4, row.names = FALSE); rm(LSL, ws, wi_i, wi_j)

## ---- ABSTENTION CHECK: observed vs permutation NP (held out), null from permutations 1..NP-1 --------------------------------------------------
abst_set <- function(M, Tmx, tag) {
  out <- list(); idx <- Tmx$idx
  r <- build_chisq(M, K1); cl <- mk(r$LA); for (fm in c("comb", "stou")) out[[paste0("C1-", fm)]] <- top_stats(fillL(cl[[fm]], idx)); rm(r, cl)
  r <- build_chisq(M, k2_ho); cl <- mk(r$LA); for (fm in c("comb", "stou")) out[[paste0("C2-", fm)]] <- top_stats(fillL(cl[[fm]], idx)); rm(r, cl)
  r <- build_G0(M, nfh); cl <- mk(r$LA); for (fm in c("comb", "stou")) out[[paste0("G0-", fm)]] <- top_stats(fillL(cl[[fm]], idx)); rm(r, cl)
  LA <- build_Q0(M, Mp, sel_ho); cl <- mk(LA); for (fm in c("comb", "stou")) out[[paste0("Q0-", fm)]] <- top_stats(fillL(cl[[fm]], idx)); rm(LA, cl)
  cl <- mk(build_Q(M)); out[["Q-comb"]] <- top_stats(fillL(cl$comb, idx)); rm(cl)
  r <- build_X(M); cl <- mk(r$LA); out[["X-comb"]] <- top_stats(fillL(cl$comb, idx)); rm(r, cl)
  L <- Tmx$sc; L[] <- lN(Tmx$sc); L[is.na(Tmx$sc)] <- NA; out[["N"]] <- top_stats(L); invisible(gc(verbose = FALSE)); say(sprintf("  abstention set (%s) built; peak RSS %.2f GB", tag, gl_vmhwm_gb())); out }
t0 <- Sys.time(); obs_top <- abst_set(M_o, Tm, "observed"); perm_top <- abst_set(Mp[[NP]], Tm_hold, sprintf("permutation %d held out", NP))
ab <- do.call(rbind, lapply(names(obs_top), function(k) { o <- obs_top[[k]]; pt <- perm_top[[k]]; pm1 <- stats::median(pt$t1, na.rm = TRUE)
  data.frame(dataset = ds, variant = k, null_from = if (grepl("^(G0|Q0)", k)) sprintf("permutations 1..%d", NP - 1L) else if (grepl("^C2", k)) sprintf("df from permutations 1..%d, row scale own row", NP - 1L) else "own row (no permutation null)",
             obs_median_top1_logit = stats::median(o$t1, na.rm = TRUE), perm_median_top1_logit = pm1, obs_median_top10mean_logit = stats::median(o$t10, na.rm = TRUE), perm_median_top10mean_logit = stats::median(pt$t10, na.rm = TRUE),
             frac_obs_top1_above_perm_median_top1 = mean(o$t1 > pm1, na.rm = TRUE), perm_top1_q10 = unname(quantile(pt$t1, .1, na.rm = TRUE)), perm_top1_q90 = unname(quantile(pt$t1, .9, na.rm = TRUE)),
             obs_top1_q10 = unname(quantile(o$t1, .1, na.rm = TRUE)), obs_top1_q90 = unname(quantile(o$t1, .9, na.rm = TRUE)), n_perm_gene_values = sum(!is.na(pt$t1)), heldout_permutation = NP)
}))
utils::write.csv(ab, fn("abstention"), row.names = FALSE); print(ab[, c("variant", "obs_median_top1_logit", "perm_median_top1_logit", "obs_median_top10mean_logit", "perm_median_top10mean_logit", "frac_obs_top1_above_perm_median_top1")], digits = 4, row.names = FALSE)

## ---- gates (full runs only) -------------------------------------------------------------------------------------------------------------------
if (!smoke) {
  vi <- utils::read.csv(sprintf("results/recipe_ladder/variant_info_%s.csv", ds)); ss <- utils::read.csv(sprintf("results/recipe_ladder/softmax_summary_%s.csv", ds)); sr <- utils::read.csv(sprintf("results/recipe_ladder/softmax_rows_%s.csv", ds)); v2r <- lad[lad$op == "V2", ]
  p2 <- utils::read.csv(sprintf("results/null_softmax_probe/part2/effective_partners_%s.csv", ds)); p1 <- utils::read.csv(sprintf("results/null_softmax_probe/effective_partners_%s.csv", ds)); g2 <- utils::read.csv(sprintf("results/null_softmax_probe/part2/gamma_shape_gof_%s.csv", ds))
  chk <- function(name, got, ref, tol) data.frame(check = name, got = got, stored = ref, abs_rel_diff = abs(got / ref - 1), tol = tol, pass = abs(got / ref - 1) <= tol)
  Rv <- function(v, col = "median") R[[col]][R$variant == v]
  # permutation 1 refit vs the stored part-2 permuted-row gamma summary (reuse of the registered seed)
  r1 <- build_X(Mp[[1]]); z1 <- mk(r1$LA); q1 <- mk(build_Q(Mp[[1]])); g1 <- g2[g2$matrix == "perm1", ]; rm(z1, q1)
  gate <- rbind(chk("V2 tau", tau2, vi$tau_global, 1e-6), chk("V2 eff median", stats::median(v2e[hasc]), v2r$eff_median, 1e-6), chk("V2 eff max", max(v2e[hasc]), v2r$eff_max, 1e-6),
                chk("V2 spearman rowmax s vs rowmax weight", spear(v2_mw), vi$cor_maxclr_maxweight_V2_spearman, 1e-6), chk("local spearman rowmax s vs rowmax weight", spear(loc_mw), ss$cor_maxclr_maxweight_spearman[ss$rows == "all genes"], 1e-6),
                chk("local eff median", stats::median(loc_eff[hasc]), stats::median(sr$eff_partners), 1e-6),
                chk("part-2 Q-comb-a eff median", Rv("Q-comb-a"), p2$median[p2$variant == "Q-comb-a" & p2$candidates == "registered"], 1e-6), chk("part-2 X-comb-a eff median", Rv("X-comb-a"), p2$median[p2$variant == "X-comb-a" & p2$candidates == "registered"], 1e-6),
                chk("part-2 X-comb-b eff mean", Rv("X-comb-b", "mean"), p2$mean[p2$variant == "X-comb-b" & p2$candidates == "registered"], 1e-6), chk("part-1 N-a eff median", Rv("N-a"), p1$median[p1$variant == "N-a"], 1e-6),
                chk("permutation 1 refit: gamma shape median (part-2 stored)", stats::median(r1$fit[, "shape"]), g1$shape_median, 1e-4))
  rm(r1); utils::write.csv(gate, fn("gate"), row.names = FALSE); print(gate, digits = 6, row.names = FALSE); if (!all(gate$pass)) say("GATE FAILED (see gate CSV); results kept but flagged") else say("gates pass") }
say(sprintf("done: %.0f s, peak RSS of the process %.2f GB (genes %d, permutations %d)", as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb(), G, NP))
