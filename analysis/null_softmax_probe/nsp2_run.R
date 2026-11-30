#!/usr/bin/env Rscript
# Null-calibrated softmax probe, PART 2 (docs/plans/null_softmax_probe_plan_part2.md). EXPLORATORY, DESCRIPTIVE, TRUTH-FREE: no truth file is read or scored. Run from the repo root.
#   Rscript analysis/null_softmax_probe/nsp2_run.R --ds m3d|ecomac [--perms 3] [--threads 4] [--genes 0] [--tag ""] [--out results/null_softmax_probe/part2]
# Q: row-background empirical upper-tail proportion; X: per-row truncated-ML gamma tail; second step comb (1-(1-a)(1-b)) or stou (Stouffer of qnorm, unit variance via rho_hat).
suppressPackageStartupMessages(source("analysis/global_temp_ladder/gt_lib.R"))
O <- gl_options(commandArgs(TRUE), list(ds = "", perms = 3L, threads = 4L, genes = 0L, tag = "", out = "results/null_softmax_probe/part2"))
stopifnot(O$ds %in% c("m3d", "ecomac")); dir.create(O$out, recursive = TRUE, showWarnings = FALSE)
say <- gl_say(file.path(O$out, sprintf("run_%s%s.log", O$ds, O$tag))); say("options: ", paste(names(O), unlist(O), sep = "=", collapse = " ")); T0 <- Sys.time()
ds <- O$ds; fn <- function(x) file.path(O$out, sprintf("%s_%s%s.csv", x, ds, O$tag)); smoke <- O$genes > 0L
P2 <- list(trim = 0.05, ocap = 1e300, s_eval = 2:6, slope_win = 0.5, slope_min = 1.5, nsamp = 1e6, K = 50L, theo_shape = 18, lafloor = -1e4)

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
X <- load_X(ds); if (smoke) { set.seed(AD$seed); X <- X[sort(sample(nrow(X), O$genes)), , drop = FALSE] }
G <- nrow(X); say(sprintf("%s: %d genes x %d experiments%s", ds, G, ncol(X), if (smoke) " [SMOKE SUBSET, gates skipped]" else ""))
ut <- upper.tri(matrix(0, G, G)); K <- min(P2$K, G - 1L)

## ---- log-space helpers ---------------------------------------------------------------------------------------------------------------
l1m <- function(x) ifelse(x > -log(2), log(-expm1(x)), log1p(-exp(x)))                    # log(1 - exp(x)), x <= 0
lae <- function(a, b) { m <- pmax(a, b); m + log(exp(a - m) + exp(b - m)) }                # log(exp(a) + exp(b))
logit_comb <- function(la, lb) { l1a <- l1m(la); (l1a + l1m(lb)) - lae(la, lb + l1a) }     # p = 1 - (1-a)(1-b) = a + b(1-a); l = log(1-p) - log p
logit_stou <- function(za, zb, rho) { s <- (za + zb) / sqrt(2 * (1 + rho)); pnorm(s, log.p = TRUE) - pnorm(s, lower.tail = FALSE, log.p = TRUE) }
lN <- function(s) pnorm(s, log.p = TRUE) - pnorm(s, lower.tail = FALSE, log.p = TRUE)       # part-1 nominal normal logit of the registered s

## ---- Q and X: log upper-tail matrices (diagonal NA) ----------------------------------------------------------------------------------
build_Q <- function(M) { LA <- matrix(NA_real_, G, G); for (i in seq_len(G)) { r <- rank(M[i, ], na.last = "keep", ties.method = "average"); LA[i, ] <- log((G - r) / (G - 1)) }; LA }
fit_gamma_row <- function(x) {                                                              # truncated ML on the lowest ceiling((1 - trim) n) values, conditional on x <= c
  xs <- sort(x); nk <- ceiling((1 - P2$trim) * length(xs)); xk <- pmax(xs[seq_len(nk)], 1e-300); cc <- xk[nk]; S1 <- sum(xk); SL <- sum(log(xk))
  nll <- function(par) { k <- exp(par[1]); th <- exp(par[2]); -((k - 1) * SL - S1 / th - nk * k * log(th) - nk * lgamma(k) - nk * pgamma(cc, k, scale = th, log.p = TRUE)) }
  m <- mean(xk); v <- stats::var(xk); st <- log(c(m^2 / v, v / m))
  o <- tryCatch(stats::optim(st, nll, method = "BFGS", control = list(maxit = 500)), error = function(e) NULL)
  if (is.null(o) || !is.finite(o$value)) o <- stats::optim(st, nll, method = "Nelder-Mead", control = list(maxit = 2000))
  c(shape = exp(o$par[1]), scale = exp(o$par[2]), conv = o$convergence) }
build_X <- function(M) {
  LA <- matrix(NA_real_, G, G); fit <- matrix(NA_real_, G, 5, dimnames = list(NULL, c("shape", "scale", "conv", "prop_above_fit99", "x99")))
  for (i in seq_len(G)) { x <- M[i, ]; ok <- !is.na(x); pr <- fit_gamma_row(x[ok]); th <- pr[["scale"]]; k <- pr[["shape"]]
    LA[i, ok] <- pgamma(x[ok], k, scale = th, lower.tail = FALSE, log.p = TRUE); x99 <- qgamma(0.99, k, scale = th)
    fit[i, ] <- c(k, th, pr[["conv"]], mean(x[ok] > x99), x99) }
  nfl <- sum(LA < P2$lafloor, na.rm = TRUE); LA[!is.na(LA) & LA < P2$lafloor] <- P2$lafloor
  list(LA = LA, fit = fit, n_floored = nfl) }
Zof <- function(LA) qnorm(LA, lower.tail = FALSE, log.p = TRUE)
rho_of <- function(Z) { a <- Z[ut]; b <- t(Z)[ut]; ok <- is.finite(a) & is.finite(b); stats::cor(a[ok], b[ok]) }

## all four calibrations of one MI matrix
make_cals <- function(MI) {
  M <- MI; diag(M) <- NA; t0 <- Sys.time()
  LAQ <- build_Q(M); xq <- build_X(M); rm(M); ZQ <- Zof(LAQ); ZX <- Zof(xq$LA); rq <- rho_of(ZQ); rx <- rho_of(ZX)
  say(sprintf("  calibrations built (%.0f s): rho_hat Q %.4f X %.4f; gamma rows not converged %d; floored tails %d; peak RSS %.2f GB", as.numeric(difftime(Sys.time(), t0, units = "secs")), rq, rx, sum(xq$fit[, "conv"] != 0), xq$n_floored, gl_vmhwm_gb()))
  list(cals = list("Q-comb" = list(form = "comb", LA = LAQ), "Q-stou" = list(form = "stou", Z = ZQ, rho = rq), "X-comb" = list(form = "comb", LA = xq$LA), "X-stou" = list(form = "stou", Z = ZX, rho = rx)),
       fit = xq$fit, rho = c(Q = rq, X = rx), n_floored = xq$n_floored) }
cal_logit <- function(cal, i, j) if (cal$form == "comb") logit_comb(cal$LA[cbind(i, j)], cal$LA[cbind(j, i)]) else logit_stou(cal$Z[cbind(i, j)], cal$Z[cbind(j, i)], cal$rho)
cal_rank_matrix <- function(cal) {                                                          # larger = more significant (symmetric); diagonal -Inf
  R <- if (cal$form == "comb") { lp <- lae(cal$LA, t(cal$LA) + l1m(cal$LA)); -lp } else cal$Z + t(cal$Z); diag(R) <- -Inf; R }
topk_idx <- function(R) { idx <- matrix(NA_integer_, G, K); for (g in seq_len(G)) { o <- order(R[g, ], decreasing = TRUE)[seq_len(K)]; idx[g, ] <- o }; idx }
fillL <- function(cal, idx) { ok <- !is.na(idx); L <- matrix(NA_real_, nrow(idx), ncol(idx)); L[ok] <- cal_logit(cal, row(idx)[ok], idx[ok]); L }
top_stats <- function(L) { has <- rowSums(!is.na(L)) > 0; t1 <- rep(NA_real_, nrow(L)); t10 <- t1
  for (g in which(has)) { l <- sort(L[g, !is.na(L[g, ])], decreasing = TRUE); t1[g] <- l[1]; t10[g] <- mean(l[seq_len(min(10, length(l)))]) }; list(t1 = t1, t10 = t10) }

## ---- observed fit ----------------------------------------------------------------------------------------------------------------------
f <- ad_fit(X, O$threads); MI <- f$mi; C <- f$clr_scores; f$release(); rm(f); invisible(gc(verbose = FALSE))
say(sprintf("observed fit done; peak RSS %.2f GB", gl_vmhwm_gb()))
Tm <- gt_topmat(C); hasc <- !is.na(Tm$idx[, 1]); say(sprintf("genes with at least one positive candidate: %d of %d; min off-diagonal MI %.3g", sum(hasc), G, min(MI[row(MI) != col(MI)])))
tau2 <- gt_tau_for_eff(Tm); v2e <- rep(NA_real_, G); v2e[hasc] <- gt_effv(Tm, tau2)
loc_w <- function(s, keff = 10) if (length(s) <= keff) rep(1 / length(s), length(s)) else clr:::.softmax_weights(s, keff)
w2eff <- function(w) exp(-sum(w[w > 0] * log(w[w > 0])))
loc_eff <- rep(NA_real_, G); loc_mw <- rep(NA_real_, G); v2_mw <- rep(NA_real_, G)
for (g in which(hasc)) { s <- Tm$sc[g, ]; s <- s[!is.na(s)]; w <- loc_w(s); loc_eff[g] <- w2eff(w); loc_mw[g] <- max(w) }
w2 <- gt_w(Tm, tau2); w2 <- w2 / pmax(rowSums(w2), 1e-300); v2_mw[hasc] <- apply(w2[hasc, , drop = FALSE], 1, max); rm(w2)
rowmax <- Tm$rowmax; rowmax[!is.finite(rowmax)] <- NA
spear <- function(mw) suppressWarnings(stats::cor(rowmax[hasc], mw[hasc], method = "spearman"))

say("observed calibrations:"); CA <- make_cals(MI); rm(MI); invisible(gc(verbose = FALSE)); cals <- CA$cals; CN <- names(cals)

## ---- gamma shape and goodness of fit (observed here; permuted below) --------------------------------------------------------------------
gamma_row <- function(label, fit, rho, nfl) { sh <- fit[, "shape"]; data.frame(dataset = ds, matrix = label, shape_median = stats::median(sh), shape_q10 = unname(quantile(sh, .1)), shape_q90 = unname(quantile(sh, .9)), shape_theory_B7 = P2$theo_shape,
  share_rows_prop_above_fit99_gt_1pct = mean(fit[, "prop_above_fit99"] > 0.01), median_prop_above_fit99 = stats::median(fit[, "prop_above_fit99"]), n_rows_not_converged = sum(fit[, "conv"] != 0), n_floored_tails = nfl,
  rho_hat_Q = rho[["Q"]], rho_hat_X = rho[["X"]], stringsAsFactors = FALSE) }
GAM <- list(gamma_row("observed", CA$fit, CA$rho, CA$n_floored)); utils::write.csv(data.frame(gene = seq_len(G), CA$fit), fn("gamma_fit_observed_rows"), row.names = FALSE)

## ---- candidate sets and logits ---------------------------------------------------------------------------------------------------------
idx_reg <- Tm$idx; idx_cand <- list(); jac <- list()
for (k in CN) { idx_cand[[k]] <- topk_idx(cal_rank_matrix(cals[[k]])); invisible(gc(verbose = FALSE))
  jc <- vapply(seq_len(G), function(g) { a <- idx_reg[g, ]; a <- a[!is.na(a)]; b <- idx_cand[[k]][g, ]; length(intersect(a, b)) / length(union(a, b)) }, 0)
  jac[[k]] <- data.frame(dataset = ds, calibration = k, mean_jaccard = mean(jc), median_jaccard = stats::median(jc), q10 = unname(quantile(jc, .1)), q90 = unname(quantile(jc, .9)), n_genes_fewer_than_50_registered = sum(rowSums(!is.na(idx_reg)) < K))
  say(sprintf("  %s: -cand set built; mean Jaccard with registered %.3f", k, mean(jc))) }
utils::write.csv(do.call(rbind, jac), fn("jaccard"), row.names = FALSE)
Lreg <- lapply(cals, fillL, idx = idx_reg); Lcand <- lapply(CN, function(k) fillL(cals[[k]], idx_cand[[k]])); names(Lcand) <- CN
Lreg$N <- { L <- Tm$sc; L[] <- lN(Tm$sc); L[is.na(Tm$sc)] <- NA; L }                       # part-1 nominal normal logit (reference)

## ---- conversions and effective partners (part-1 code) --------------------------------------------------------------------------------
Hrow <- function(W, self = NULL) { WL <- ifelse(W > 0, W * log(W), 0); h <- -rowSums(WL); if (!is.null(self)) h <- h - ifelse(self > 0, self * log(self), 0); exp(h) }
summ <- function(x) c(mean = mean(x), median = stats::median(x), q10 = unname(quantile(x, .1)), q50 = unname(quantile(x, .5)), q90 = unname(quantile(x, .9)), min = min(x), max = max(x))
rng_fl <- function(L) vapply(seq_len(nrow(L)), function(g) { l <- L[g, !is.na(L[g, ])]; if (length(l)) l[1] - l[length(l)] else NA_real_ }, 0)
rng_mm <- function(L) vapply(seq_len(nrow(L)), function(g) { l <- L[g, !is.na(L[g, ])]; if (length(l)) max(l) - min(l) else NA_real_ }, 0)
rows <- list(); pg <- data.frame(gene = seq_len(G), has_candidate = hasc, local = loc_eff, V2 = v2e)
do_variant <- function(L, label, calname, candset) {
  has <- rowSums(!is.na(L)) > 0
  La <- suppressWarnings(L - apply(L, 1, max, na.rm = TRUE)); Wa <- exp(La); Wa[is.na(Wa)] <- 0; Wa <- Wa / pmax(rowSums(Wa), 1e-300); ea <- Hrow(Wa); ea[!has] <- NA; mwa <- apply(Wa, 1, max); mwa[!has] <- NA
  Ob <- exp(pmin(L, log(P2$ocap))); Ob[is.na(Ob)] <- 0; den <- 1 + rowSums(Ob); Wb <- Ob / den; self <- 1 / den; eb <- Hrow(Wb, self); mwb <- apply(Wb, 1, max)
  fl <- rng_fl(L); mm <- rng_mm(L)
  for (cv in c("a", "b")) { id <- paste0(label, "-", cv); e <- if (cv == "a") ea else eb; mw <- if (cv == "a") mwa else mwb; ee <- e[has]
    pg[[paste0(id, "_eff")]] <<- e; if (cv == "b") pg[[paste0(id, "_self")]] <<- self
    sp <- suppressWarnings(stats::cor(rowmax[has], mw[has], method = "spearman"))
    rows[[id]] <<- data.frame(dataset = ds, variant = id, calibration = calname, candidates = candset, conversion = cv, n_genes = length(ee), t(summ(ee)), share_eff_lt_1.5 = mean(ee < 1.5),
      self_mass_mean = if (cv == "b") mean(self[has]) else NA, self_mass_median = if (cv == "b") stats::median(self[has]) else NA, share_self_gt_0.5 = if (cv == "b") mean(self[has] > 0.5) else NA,
      spearman_rowmaxs_rowmaxweight = sp, logit_range_first_last_median = stats::median(fl, na.rm = TRUE), logit_range_max_min_median = stats::median(mm, na.rm = TRUE),
      logit_top1_median = stats::median(apply(L, 1, max, na.rm = TRUE)[has]), n_genes_no_candidate = sum(!has), stringsAsFactors = FALSE) } }
for (k in names(Lreg)) do_variant(Lreg[[k]], k, k, "registered")
for (k in CN) do_variant(Lcand[[k]], paste0(k, "-cand"), k, "smallest-p")
ref_rows <- list(local = list(e = loc_eff, mw = loc_mw), V2 = list(e = v2e, mw = v2_mw))
for (id in names(ref_rows)) { ee <- ref_rows[[id]]$e[hasc]
  rows[[id]] <- data.frame(dataset = ds, variant = id, calibration = NA, candidates = "registered", conversion = NA, n_genes = length(ee), t(summ(ee)), share_eff_lt_1.5 = mean(ee < 1.5), self_mass_mean = NA, self_mass_median = NA, share_self_gt_0.5 = NA,
    spearman_rowmaxs_rowmaxweight = spear(ref_rows[[id]]$mw), logit_range_first_last_median = NA, logit_range_max_min_median = NA, logit_top1_median = NA, n_genes_no_candidate = sum(!hasc), stringsAsFactors = FALSE) }
R <- do.call(rbind, rows); lad <- utils::read.csv("results/global_temp_ladder/effective_partners.csv", stringsAsFactors = FALSE); lad <- lad[lad$dataset == ds, ]
R$nearest_ladder_op <- vapply(R$median, function(m) lad$op[which.min(abs(lad$eff_median - m))], "")
utils::write.csv(R, fn("effective_partners"), row.names = FALSE); utils::write.csv(pg, fn("per_gene"), row.names = FALSE)
print(R[, c("variant", "mean", "median", "q10", "q90", "min", "max", "share_eff_lt_1.5", "self_mass_median", "spearman_rowmaxs_rowmaxweight", "logit_range_first_last_median")], digits = 4, row.names = FALSE)

## ---- equivalence checks ------------------------------------------------------------------------------------------------------------------
sp2 <- function(a, b) { ok <- !is.na(a) & !is.na(b); suppressWarnings(stats::cor(a[ok], b[ok], method = "spearman")) }
okc <- !is.na(idx_reg); ci <- row(idx_reg)[okc]; cj <- idx_reg[okc]
lv <- c(lapply(CN, function(k) cal_logit(cals[[k]], ci, cj)), list(Tm$sc[okc])); names(lv) <- c(CN, "N"); lv$N <- lN(lv$N)
eq <- list(); nm <- names(lv); for (a in seq_along(nm)) for (b in seq_along(nm)) if (a < b) eq[[length(eq) + 1L]] <- data.frame(dataset = ds, pairs = "registered candidate pairs", n = length(ci), a = nm[a], b = nm[b], spearman = sp2(lv[[a]], lv[[b]]))
set.seed(AD$seed); samp <- sample(which(ut), min(P2$nsamp, sum(ut))); si <- (samp - 1L) %% G + 1L; sj <- (samp - 1L) %/% G + 1L; ssc <- C[cbind(si, sj)]
lvs <- lapply(CN, function(k) cal_logit(cals[[k]], si, sj)); names(lvs) <- CN
for (k in CN) eq[[length(eq) + 1L]] <- data.frame(dataset = ds, pairs = "random upper-triangle sample", n = length(si), a = "registered s", b = k, spearman = sp2(ssc, lvs[[k]]))
for (pr in list(c("Q-comb", "Q-stou"), c("Q-comb", "X-comb"), c("Q-stou", "X-stou"), c("X-comb", "X-stou"))) eq[[length(eq) + 1L]] <- data.frame(dataset = ds, pairs = "random upper-triangle sample", n = length(si), a = pr[1], b = pr[2], spearman = sp2(lvs[[pr[1]]], lvs[[pr[2]]]))
# registered s positive in the sample only
pp <- ssc > 0; for (k in CN) eq[[length(eq) + 1L]] <- data.frame(dataset = ds, pairs = "random upper-triangle sample, registered s > 0", n = sum(pp), a = "registered s", b = k, spearman = sp2(ssc[pp], lvs[[k]][pp]))
EQ <- do.call(rbind, eq); utils::write.csv(EQ, fn("equivalence"), row.names = FALSE); print(EQ, digits = 4, row.names = FALSE); rm(lvs, samp, si, sj, ssc, pp)

## ---- local slope of the logit with respect to the registered s ------------------------------------------------------------------------
wi <- which(ut & C >= P2$slope_min); wi_i <- (wi - 1L) %% G + 1L; wi_j <- (wi - 1L) %/% G + 1L; ws <- C[wi]; rm(wi)
lw <- lapply(CN, function(k) cal_logit(cals[[k]], wi_i, wi_j)); names(lw) <- CN; lw$N <- lN(ws)
sl <- do.call(rbind, lapply(names(lw), function(k) do.call(rbind, lapply(P2$s_eval, function(s0) { w <- abs(ws - s0) <= P2$slope_win & is.finite(lw[[k]]); x <- ws[w]; y <- lw[[k]][w]
  b <- if (length(x) > 2) stats::cov(x, y) / stats::var(x) else NA; data.frame(dataset = ds, calibration = k, s = s0, n_pairs = length(x), slope = b, equiv_tau = ifelse(is.finite(b) & b > 0, 1 / b, Inf), logit_mean = mean(y), logit_sd = stats::sd(y), V2_tau = tau2) }))))
utils::write.csv(sl, fn("slopes"), row.names = FALSE); print(sl, digits = 4, row.names = FALSE); rm(lw, wi_i, wi_j, ws)

## ---- abstention check: observed vs permuted ------------------------------------------------------------------------------------------------
obs_top <- list(); for (k in CN) { obs_top[[paste0(k, "|registered")]] <- top_stats(Lreg[[k]]); obs_top[[paste0(k, "|smallest-p")]] <- top_stats(Lcand[[k]]) }; obs_top[["N|registered"]] <- top_stats(Lreg$N)
perm_top <- lapply(obs_top, function(x) list(t1 = numeric(0), t10 = numeric(0)))
for (p in seq_len(O$perms)) {
  fp <- ad_fit(ad_permute_genes(X, ED$seed + 7000L + p), O$threads); MIp <- fp$mi; Cp <- fp$clr_scores; fp$release(); rm(fp); invisible(gc(verbose = FALSE))
  say(sprintf("permutation %d fit done:", p)); TmP <- gt_topmat(Cp); CP <- make_cals(MIp); rm(MIp)
  GAM[[length(GAM) + 1L]] <- gamma_row(sprintf("perm%d", p), CP$fit, CP$rho, CP$n_floored)
  Lp <- list(); for (k in CN) { Lp[[paste0(k, "|registered")]] <- fillL(CP$cals[[k]], TmP$idx); Lp[[paste0(k, "|smallest-p")]] <- fillL(CP$cals[[k]], topk_idx(cal_rank_matrix(CP$cals[[k]]))) }
  Lp[["N|registered"]] <- { L <- TmP$sc; L[] <- lN(TmP$sc); L[is.na(TmP$sc)] <- NA; L }
  for (nmk in names(Lp)) { ts <- top_stats(Lp[[nmk]]); perm_top[[nmk]]$t1 <- c(perm_top[[nmk]]$t1, ts$t1); perm_top[[nmk]]$t10 <- c(perm_top[[nmk]]$t10, ts$t10) }
  rm(CP, Lp, TmP, Cp); invisible(gc(verbose = FALSE)); say(sprintf("permutation %d done, peak RSS %.2f GB", p, gl_vmhwm_gb())) }
GM <- do.call(rbind, GAM); utils::write.csv(GM, fn("gamma_shape_gof"), row.names = FALSE); print(GM, digits = 4, row.names = FALSE)
ab <- do.call(rbind, lapply(names(obs_top), function(nmk) { o <- obs_top[[nmk]]; pt <- perm_top[[nmk]]; sp_ <- strsplit(nmk, "|", fixed = TRUE)[[1]]; pm1 <- stats::median(pt$t1, na.rm = TRUE)
  data.frame(dataset = ds, calibration = sp_[1], candidates = sp_[2], obs_median_top1_logit = stats::median(o$t1, na.rm = TRUE), perm_median_top1_logit = pm1, obs_median_top10mean_logit = stats::median(o$t10, na.rm = TRUE),
             perm_median_top10mean_logit = stats::median(pt$t10, na.rm = TRUE), frac_obs_top1_above_perm_median_top1 = mean(o$t1 > pm1, na.rm = TRUE), perm_top1_q10 = unname(quantile(pt$t1, .1, na.rm = TRUE)), perm_top1_q90 = unname(quantile(pt$t1, .9, na.rm = TRUE)),
             obs_top1_q10 = unname(quantile(o$t1, .1, na.rm = TRUE)), obs_top1_q90 = unname(quantile(o$t1, .9, na.rm = TRUE)), n_perm_gene_values = sum(!is.na(pt$t1))) }))
utils::write.csv(ab, fn("abstention"), row.names = FALSE); print(ab[, 1:8], digits = 4, row.names = FALSE)

## ---- gates (full runs only) -----------------------------------------------------------------------------------------------------------------
if (!smoke) {
  vi <- utils::read.csv(sprintf("results/recipe_ladder/variant_info_%s.csv", ds)); ss <- utils::read.csv(sprintf("results/recipe_ladder/softmax_summary_%s.csv", ds)); sr <- utils::read.csv(sprintf("results/recipe_ladder/softmax_rows_%s.csv", ds)); v2r <- lad[lad$op == "V2", ]
  chk <- function(name, got, ref, tol) data.frame(check = name, got = got, stored = ref, abs_rel_diff = abs(got / ref - 1), tol = tol, pass = abs(got / ref - 1) <= tol)
  gate <- rbind(chk("V2 tau", tau2, vi$tau_global, 1e-6), chk("V2 eff median", stats::median(v2e[hasc]), v2r$eff_median, 1e-6), chk("V2 eff max", max(v2e[hasc]), v2r$eff_max, 1e-6),
                chk("V2 spearman rowmax s vs rowmax weight", spear(v2_mw), vi$cor_maxclr_maxweight_V2_spearman, 1e-6), chk("local spearman rowmax s vs rowmax weight", spear(loc_mw), ss$cor_maxclr_maxweight_spearman[ss$rows == "all genes"], 1e-6),
                chk("local eff median", stats::median(loc_eff[hasc]), stats::median(sr$eff_partners), 1e-6),
                chk("part-1 N-a eff median", R$median[R$variant == "N-a"], utils::read.csv(sprintf("results/null_softmax_probe/effective_partners_%s.csv", ds))$median[utils::read.csv(sprintf("results/null_softmax_probe/effective_partners_%s.csv", ds))$variant == "N-a"], 1e-6))
  utils::write.csv(gate, fn("gate"), row.names = FALSE); print(gate, digits = 6, row.names = FALSE); if (!all(gate$pass)) say("GATE FAILED (see gate CSV); results kept but flagged") else say("gates pass") }
say(sprintf("done: %.0f s, peak RSS of the process %.2f GB (genes %d)", as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb(), G))
