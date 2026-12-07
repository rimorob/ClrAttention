#!/usr/bin/env Rscript
# Null-calibrated softmax probe, PART 4 (docs/plans/null_softmax_probe_plan_part4.md). EXPLORATORY, DESCRIPTIVE, TRUTH-FREE: no truth file is read or scored. Run from the repo root.
#   Rscript analysis/null_softmax_probe/nsp4_run.R --ds m3d|ecomac [--threads 4] [--genes 0] [--tag ""] [--out results/null_softmax_probe/part4]
# R: Rayleigh p -> q (R-glob Storey over all pairs, R-row BH within the row); E: Efron empirical null per row (central matching, own implementation);
# H: higher criticism per row (p from E, nominal Rayleigh, nominal Gaussian). Conversions (a) plain softmax, (b) null-slot softmax, (c) no softmax, (d) adaptive set, (e) set weighted by 1 - lfdr.
suppressPackageStartupMessages(source("analysis/global_temp_ladder/gt_lib.R"))
O <- gl_options(commandArgs(TRUE), list(ds = "", threads = 4L, genes = 0L, tag = "", out = "results/null_softmax_probe/part4"))
stopifnot(O$ds %in% c("m3d", "ecomac")); dir.create(O$out, recursive = TRUE, showWarnings = FALSE)
say <- gl_say(file.path(O$out, sprintf("run_%s%s.log", O$ds, O$tag))); say("options: ", paste(names(O), unlist(O), sep = "=", collapse = " ")); T0 <- Sys.time()
ds <- O$ds; fn <- function(x) file.path(O$out, sprintf("%s_%s%s.csv", x, ds, O$tag)); smoke <- O$genes > 0L
P4 <- list(lambda = 0.5, nbins = 120L, spl_df = 7L, win_mad = 1.5, min_bins = 5L, alpha0 = 0.1, lclamp = 1e4, ocap = 1e300, setcap = 50L, s_eval = 2:6, slope_win = 0.5, slope_min = 1.5, perm = 10L)

## ---- expression matrix (as nsp3_run.R) ---------------------------------------------------------------------------------------------------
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
G <- nrow(X); NN <- G - 1L; ut <- upper.tri(matrix(0, G, G))
say(sprintf("%s: %d genes x %d experiments%s", ds, G, NEXP, if (smoke) " [SMOKE SUBSET, reuse gates skipped]" else ""))

## ---- helpers ---------------------------------------------------------------------------------------------------------------------------
l1m <- function(x) ifelse(x > -log(2), log(-expm1(x)), log1p(-exp(x)))       # log(1 - exp(x)), x <= 0
logit_comb <- function(la, lb) { lae <- function(a, b) { m <- pmax(a, b); m + log(exp(a - m) + exp(b - m)) }; l1a <- l1m(la); (l1a + l1m(lb)) - lae(la, lb + l1a) }
build_Q <- function(M) { LA <- matrix(NA_real_, G, G); for (i in seq_len(G)) { r <- rank(M[i, ], na.last = "keep", ties.method = "average"); LA[i, ] <- log((G - r) / (G - 1)) }; LA }
Hrow <- function(W, self = NULL) { WL <- ifelse(W > 0, W * log(W), 0); h <- -rowSums(WL); if (!is.null(self)) h <- h - ifelse(self > 0, self * log(self), 0); exp(h) }
summ <- function(x) c(mean = mean(x), median = stats::median(x), q10 = unname(quantile(x, .1)), q50 = unname(quantile(x, .5)), q90 = unname(quantile(x, .9)), min = min(x), max = max(x))
zmat <- function(M) { diag(M) <- 0; mu <- rowSums(M) / G; M <- M - mu; sdv <- sqrt(rowSums(M^2) / (G - 1)); z <- M / sdv; z[!is.finite(z)] <- 0; z }
sp2 <- function(a, b) { ok <- is.finite(a) & is.finite(b); suppressWarnings(stats::cor(a[ok], b[ok], method = "spearman")) }

## ---- observed fit, candidates, V2, local (as parts 1-3) --------------------------------------------------------------------------------------
f <- ad_fit(X, O$threads); MIo <- f$mi; C <- f$clr_scores; f$release(); rm(f); invisible(gc(verbose = FALSE))
say(sprintf("observed fit done; peak RSS %.2f GB", gl_vmhwm_gb()))
Tm <- gt_topmat(C); hasc <- !is.na(Tm$idx[, 1]); say(sprintf("genes with at least one positive candidate: %d of %d", sum(hasc), G))
tau2 <- gt_tau_for_eff(Tm); v2e <- rep(NA_real_, G); v2e[hasc] <- gt_effv(Tm, tau2)
loc_w <- function(s, keff = 10) if (length(s) <= keff) rep(1 / length(s), length(s)) else clr:::.softmax_weights(s, keff)
w2eff <- function(w) exp(-sum(w[w > 0] * log(w[w > 0])))
loc_eff <- rep(NA_real_, G); for (g in which(hasc)) { s <- Tm$sc[g, ]; s <- s[!is.na(s)]; loc_eff[g] <- w2eff(loc_w(s)) }
idx_reg <- Tm$idx; okc <- !is.na(idx_reg); ci <- row(idx_reg)[okc]; cj <- idx_reg[okc]
wi <- which(ut & C >= P4$slope_min); ws <- C[wi]

## ---- arrays: Z (unclipped), Zc (registered clipped, checked against clr_scores), t (unclipped Stouffer), r^2 (clipped) ---------------------------------
Z <- zmat(MIo); Zc <- pmax(Z, 0); S0 <- (Zc + t(Zc)) / sqrt(2); diag(S0) <- 0; Cc <- C; diag(Cc) <- 0
chk_s <- max(abs(S0 - Cc)); rm(S0, Cc); say(sprintf("max |recomputed clipped s - f$clr_scores| = %.3g", chk_s)); if (chk_s > 1e-9) stop("recomputed clipped s differs from f$clr_scores")
rho_of <- function(Zm) { a <- Zm[ut]; b <- t(Zm)[ut]; ok <- is.finite(a) & is.finite(b); stats::cor(a[ok], b[ok]) }
rho_hat <- rho_of(Z); say(sprintf("rho_hat (unclipped z_ij, z_ji over upper-triangle pairs) = %.4f", rho_hat))
tmat <- function(Zm) { Tt <- (Zm + t(Zm)) / sqrt(2 * (1 + rho_hat)); diag(Tt) <- NA; Tt }
Tobs <- tmat(Z)
LPR <- -(Zc^2 + t(Zc)^2) / 2; diag(LPR) <- NA                                        # log p of the 2-df chi-square (Rayleigh) tail
rm(Zc, C); M_o <- MIo; diag(M_o) <- NA; rm(MIo); invisible(gc(verbose = FALSE))

## ---- arm R: q-values -------------------------------------------------------------------------------------------------------------------------
t0 <- Sys.time(); lpu <- LPR[ut]; m <- length(lpu); pi0g <- min(1, sum(lpu > log(P4$lambda)) / (m * (1 - P4$lambda)))
o <- order(lpu); lq <- log(pi0g) + log(m) + lpu[o] - log(seq_len(m)); lq <- pmin(lq, 0); lq <- rev(cummin(rev(lq))); v <- numeric(m); v[o] <- lq; rm(o, lq, lpu)
LQg <- matrix(NA_real_, G, G); LQg[ut] <- v; lw <- lower.tri(LQg); LQg[lw] <- t(LQg)[lw]; rm(v, lw)
LQr <- matrix(NA_real_, G, G)
for (i in seq_len(G)) { lp <- LPR[i, -i]; o <- order(lp); lq <- lp[o] + log(NN) - log(seq_len(NN)); lq <- pmin(lq, 0); lq <- rev(cummin(rev(lq))); r <- numeric(NN); r[o] <- lq; LQr[i, -i] <- r }
say(sprintf("arm R: %d pairs, Storey pi0 (lambda %.1f) = %.4f; share of pairs with q <= 0.05: glob %.4f, row %.4f (%.0f s); peak RSS %.2f GB", m, P4$lambda, pi0g, mean(LQg[ut] <= log(0.05)), mean(LQr[ut] <= log(0.05)), as.numeric(difftime(Sys.time(), t0, units = "secs")), gl_vmhwm_gb()))

## ---- arm E: Efron empirical null per row (central matching) -------------------------------------------------------------------------------------
efron_row <- function(tv) {                              # tv: the row's t_ij (j != i). Returns log lfdr, log p0 (upper tail of the null) and the fit parameters.
  n <- length(tv); rg <- range(tv); nb <- P4$nbins; reason <- ""; med <- stats::median(tv); mad0 <- stats::mad(tv)
  br <- seq(rg[1], rg[2], length.out = nb + 1L); cen <- (br[-1L] + br[-(nb + 1L)]) / 2; dx <- br[2L] - br[1L]
  cnt <- tabulate(findInterval(tv, br, rightmost.closed = TRUE), nb)
  fit <- tryCatch(suppressWarnings(stats::glm.fit(cbind(1, splines::ns(cen, df = P4$spl_df)), cnt, family = stats::poisson())), error = function(e) NULL)
  ok <- !is.null(fit) && isTRUE(fit$converged) && all(is.finite(fit$fitted.values)) && all(fit$fitted.values > 0)
  if (ok) { lf <- log(fit$fitted.values / (n * dx)); lfx <- cen } else { reason <- "glm"; d <- stats::density(tv, n = 512); lf <- log(pmax(d$y, 1e-300)); lfx <- d$x }
  im <- which.max(lf); x0 <- lfx[im]
  mu0 <- med; s0 <- mad0; pi0 <- 1
  if (ok) {
    win <- abs(cen - x0) <= P4$win_mad * mad0
    if (sum(win) < P4$min_bins) reason <- "few_bins" else {
      xs <- cen[win] - x0; qf <- stats::lm.fit(cbind(1, xs, xs^2), lf[win]); a <- qf$coefficients[[1]]; b <- qf$coefficients[[2]]; cc <- qf$coefficients[[3]]
      if (!is.finite(cc) || cc >= 0) reason <- "c_nonneg" else {
        mu_ <- x0 - b / (2 * cc); sg_ <- sqrt(-1 / (2 * cc)); p_ <- min(1, exp(a - b^2 / (4 * cc)) * sqrt(2 * pi) * sg_)
        if (!all(is.finite(c(mu_, sg_, p_))) || sg_ <= 0) reason <- "nonfinite" else { mu0 <- mu_; s0 <- sg_; pi0 <- p_ } } } }
  lft <- stats::approx(lfx, lf, xout = tv, rule = 2)$y
  llf <- pmin(0, log(pi0) + stats::dnorm(tv, mu0, s0, log = TRUE) - lft); llf[tv < x0] <- 0
  list(llf = llf, lp0 = stats::pnorm(tv, mu0, s0, lower.tail = FALSE, log.p = TRUE), par = c(mu0 = mu0, sigma0 = s0, pi0 = pi0, mode = x0, med = med, mad = mad0), reason = reason) }
efron_all <- function(Tm_) {
  LLF <- matrix(NA_real_, G, G); LP0 <- matrix(NA_real_, G, G); par <- matrix(NA_real_, G, 6, dimnames = list(NULL, c("mu0", "sigma0", "pi0", "mode", "med", "mad"))); why <- character(G)
  for (i in seq_len(G)) { r <- efron_row(Tm_[i, -i]); LLF[i, -i] <- r$llf; LP0[i, -i] <- r$lp0; par[i, ] <- r$par; why[i] <- r$reason }
  list(LLF = LLF, LP0 = LP0, par = par, why = why) }
t0 <- Sys.time(); EF <- efron_all(Tobs); LLF <- EF$LLF; LP0o <- EF$LP0
say(sprintf("arm E (observed): %d of %d rows with a fit failure/fallback (%s); %.0f s; peak RSS %.2f GB", sum(EF$why != ""), G, paste(names(table(EF$why[EF$why != ""])), table(EF$why[EF$why != ""]), sep = ":", collapse = " "), as.numeric(difftime(Sys.time(), t0, units = "secs")), gl_vmhwm_gb()))

## ---- arm H: higher criticism per row ---------------------------------------------------------------------------------------------------------------
hc_all <- function(LPm) {                                  # LPm: G x G log p (NA diagonal); returns hc, kstar, pthr per row and the top-min(k*, cap) partner sets
  K <- floor(P4$alpha0 * NN); hc <- rep(NA_real_, G); ks <- integer(G); pt <- rep(NA_real_, G); sets <- matrix(NA_integer_, G, P4$setcap)
  for (i in seq_len(G)) { lp <- LPm[i, -i]; jj <- seq_len(G)[-i]; o <- order(lp); ps <- exp(lp[o[seq_len(K)]]); k <- seq_len(K); valid <- ps >= 1 / NN & ps < 1
    if (any(valid)) { h <- sqrt(NN) * (k / NN - ps) / sqrt(ps * (1 - ps)); h[!valid] <- -Inf; kb <- which.max(h); hc[i] <- h[kb]; ks[i] <- kb; pt[i] <- ps[kb]
      kk <- min(kb, P4$setcap); sets[i, seq_len(kk)] <- jj[o[seq_len(kk)]] } }
  list(hc = hc, kstar = ks, pthr = pt, sets = sets) }
LPG <- pnorm(Tobs, lower.tail = FALSE, log.p = TRUE)
t0 <- Sys.time(); HC <- list(`H-E` = hc_all(LP0o), `H-R` = hc_all(LPR), `H-G` = hc_all(LPG)); rm(LPG)
say(sprintf("arm H (observed) done (%.0f s); k* median H-E %g, H-R %g, H-G %g", as.numeric(difftime(Sys.time(), t0, units = "secs")), stats::median(HC[["H-E"]]$kstar), stats::median(HC[["H-R"]]$kstar), stats::median(HC[["H-G"]]$kstar)))

## ---- held-out permutation (10 of part 3): same statistics on the permuted matrix ----------------------------------------------------------------------
fp <- ad_fit(ad_permute_genes(X, ED$seed + 7000L + P4$perm), O$threads); Zp <- zmat(fp$mi); fp$release(); rm(fp); invisible(gc(verbose = FALSE))
Zpc <- pmax(Zp, 0); LPRp <- -(Zpc^2 + t(Zpc)^2) / 2; diag(LPRp) <- NA; rm(Zpc); Tp <- tmat(Zp); rm(Zp)
EFp <- efron_all(Tp); LPGp <- pnorm(Tp, lower.tail = FALSE, log.p = TRUE)
HCp <- list(`H-E` = hc_all(EFp$LP0), `H-R` = hc_all(LPRp), `H-G` = hc_all(LPGp)); EFp$LLF <- NULL; rm(LPRp, LPGp, Tp)
say(sprintf("permutation %d: arm E fallback rows %d of %d; k* median H-E %g, H-R %g, H-G %g; peak RSS %.2f GB", P4$perm, sum(EFp$why != ""), G, stats::median(HCp[["H-E"]]$kstar), stats::median(HCp[["H-R"]]$kstar), stats::median(HCp[["H-G"]]$kstar), gl_vmhwm_gb()))
rm(X); invisible(gc(verbose = FALSE))

## ---- conversions on the registered candidates ---------------------------------------------------------------------------------------------------
pg <- data.frame(gene = seq_len(G), has_candidate = hasc, local = loc_eff, V2 = v2e); rows <- list()
mkrow <- function(id, arm, conv, e, extra = list()) { ee <- e[is.finite(e)]; sm <- summ(ee)
  rows[[id]] <<- data.frame(dataset = ds, variant = id, arm = arm, conversion = conv, n_genes = length(ee), t(sm), q90_minus_q10 = sm[["q90"]] - sm[["q10"]], share_eff_lt_1.5 = mean(ee < 1.5), stringsAsFactors = FALSE)
  for (nm in names(extra)) rows[[id]][[nm]] <<- extra[[nm]] }
fill_cand <- function(LX) { Lx <- matrix(NA_real_, G, ncol(idx_reg)); Lx[okc] <- LX[cbind(ci, cj)]; Lx }
lgt <- function(lx) pmax(pmin(l1m(lx) - lx, P4$lclamp), -P4$lclamp)
do_arm <- function(arm, Lx) {                                                       # Lx: G x 50 log x (NA outside candidates)
  L <- lgt(Lx); has <- rowSums(!is.na(L)) > 0
  mx <- suppressWarnings(apply(L, 1, max, na.rm = TRUE)); Wa <- exp(L - mx); Wa[is.na(Wa)] <- 0; Wa <- Wa / pmax(rowSums(Wa), 1e-300); ea <- Hrow(Wa); ea[!has] <- NA
  Ob <- exp(pmin(L, log(P4$ocap))); Ob[is.na(Ob)] <- 0; den <- 1 + rowSums(Ob); Wb <- Ob / den; self <- 1 / den; eb <- Hrow(Wb, self); eb[!has] <- NA; self[!has] <- NA
  W <- -expm1(Lx); W[is.na(W)] <- 0; Sx <- rowSums(W); hc_ <- has & Sx > 1e-300; Wn <- W / pmax(Sx, 1e-300); ec <- Hrow(Wn); ec[!hc_] <- NA; sc <- pmax(1, Sx); A <- W / sc; selfc <- 1 - rowSums(A); ecf <- Hrow(A, selfc); ecf[!hc_] <- NA; Sx[!hc_] <- NA
  ia <- paste0(arm, "-a"); ib <- paste0(arm, "-b"); ic <- paste0(arm, "-c")
  pg[[paste0(ia, "_eff")]] <<- ea; pg[[paste0(ib, "_eff")]] <<- eb; pg[[paste0(ib, "_self")]] <<- self; pg[[paste0(ic, "_eff")]] <<- ec; pg[[paste0(ic, "_S")]] <<- Sx; pg[[paste0(ic, "_efffull")]] <<- ecf
  mkrow(ia, arm, "a", ea); mkrow(ib, arm, "b", eb, list(self_mass_mean = mean(self[has]), self_mass_median = stats::median(self[has]), share_self_gt_0.5 = mean(self[has] > 0.5)))
  mkrow(ic, arm, "c", ec, list(S_median = stats::median(Sx[hc_]), S_q10 = unname(quantile(Sx[hc_], .1)), S_q90 = unname(quantile(Sx[hc_], .9)), share_S_lt_1 = mean(Sx[hc_] < 1), efffull_median = stats::median(ecf[hc_]), share_efffull_lt_1.5 = mean(ecf[hc_] < 1.5)))
  invisible(NULL) }
ARM <- list(`R-glob` = LQg, `R-row` = LQr, E = LLF); LX <- lapply(ARM, fill_cand); for (a in names(LX)) do_arm(a, LX[[a]])
say(sprintf("conversions (a)-(c) done; peak RSS %.2f GB", gl_vmhwm_gb()))
# references: local, V2
for (id in c("local", "V2")) { e <- if (id == "local") loc_eff else v2e; mkrow(id, NA, NA, e[hasc]) }

## ---- (d), (e): adaptive sets from H --------------------------------------------------------------------------------------------------------------
jacc <- list()
for (src in names(HC)) { h <- HC[[src]]; st <- h$sets; kk <- rowSums(!is.na(st)); abst <- kk == 0
  ed <- kk; ed[abst] <- NA; pg[[paste0(src, "-d_eff")]] <- ed; pg[[paste0(src, "_kstar")]] <- h$kstar; pg[[paste0(src, "_hc")]] <- h$hc; pg[[paste0(src, "_hc_perm")]] <- HCp[[src]]$hc; pg[[paste0(src, "_kstar_perm")]] <- HCp[[src]]$kstar
  mkrow(paste0(src, "-d"), src, "d", ed, list(share_abstain_kstar0 = mean(abst), n_abstain = sum(abst)))
  ok2 <- !is.na(st); W <- matrix(0, G, ncol(st)); W[ok2] <- -expm1(LLF[cbind(row(st)[ok2], st[ok2])]); Se <- rowSums(W); ee <- Hrow(W / pmax(Se, 1e-300)); ee[abst | Se <= 1e-300] <- NA; Se[abst] <- NA
  pg[[paste0(src, "-e_eff")]] <- ee; pg[[paste0(src, "-e_S")]] <- Se
  mkrow(paste0(src, "-e"), src, "e", ee, list(S_median = stats::median(Se, na.rm = TRUE), S_q10 = unname(quantile(Se, .1, na.rm = TRUE)), S_q90 = unname(quantile(Se, .9, na.rm = TRUE)), share_S_lt_1 = mean(Se[!abst] < 1, na.rm = TRUE), share_abstain_kstar0 = mean(abst), n_abstain = sum(abst)))
  jv <- vapply(seq_len(G), function(g) { a <- st[g, ]; a <- a[!is.na(a)]; b <- idx_reg[g, ]; b <- b[!is.na(b)]; if (!length(a) || !length(b)) NA_real_ else length(intersect(a, b)) / length(union(a, b)) }, 0)
  pg[[paste0(src, "_jaccard_top50")]] <- jv; jacc[[src]] <- data.frame(dataset = ds, source = src, n_genes_both_nonempty = sum(!is.na(jv)), median = stats::median(jv, na.rm = TRUE), q10 = unname(quantile(jv, .1, na.rm = TRUE)), q90 = unname(quantile(jv, .9, na.rm = TRUE)), mean = mean(jv, na.rm = TRUE)) }
allc <- unique(unlist(lapply(rows, names))); R <- do.call(rbind, lapply(rows, function(r) { for (cn in setdiff(allc, names(r))) r[[cn]] <- NA; r[, allc] })); rownames(R) <- NULL
lad <- utils::read.csv("results/global_temp_ladder/effective_partners.csv", stringsAsFactors = FALSE); lad <- lad[lad$dataset == ds, ]; R$nearest_ladder_op <- vapply(R$median, function(m) lad$op[which.min(abs(lad$eff_median - m))], "")
utils::write.csv(R, fn("effective_partners"), row.names = FALSE); utils::write.csv(pg, fn("per_gene"), row.names = FALSE); utils::write.csv(do.call(rbind, jacc), fn("jaccard"), row.names = FALSE)
print(R[, intersect(c("variant", "mean", "median", "q10", "q90", "min", "max", "share_eff_lt_1.5", "self_mass_median", "share_self_gt_0.5", "S_median", "share_S_lt_1", "share_abstain_kstar0"), names(R))], digits = 4, row.names = FALSE)

## ---- arm E fit table and failures ---------------------------------------------------------------------------------------------------------------------------------
efs <- function(E_, tag) data.frame(dataset = ds, side = tag, n_rows = G, n_fit_failures = sum(E_$why != ""), share_failures = mean(E_$why != ""), reasons = paste(names(table(E_$why[E_$why != ""])), table(E_$why[E_$why != ""]), sep = ":", collapse = " "),
  mu0_median = stats::median(E_$par[, "mu0"]), mu0_q10 = unname(quantile(E_$par[, "mu0"], .1)), mu0_q90 = unname(quantile(E_$par[, "mu0"], .9)), sigma0_median = stats::median(E_$par[, "sigma0"]), sigma0_q10 = unname(quantile(E_$par[, "sigma0"], .1)), sigma0_q90 = unname(quantile(E_$par[, "sigma0"], .9)),
  pi0_median = stats::median(E_$par[, "pi0"]), pi0_q10 = unname(quantile(E_$par[, "pi0"], .1)), pi0_q90 = unname(quantile(E_$par[, "pi0"], .9)), share_pi0_eq_1 = mean(E_$par[, "pi0"] >= 1 - 1e-12), rho_hat = rho_hat)
EFT <- rbind(efs(EF, "observed"), efs(EFp, sprintf("permutation %d", P4$perm))); utils::write.csv(EFT, fn("efron_fits"), row.names = FALSE); print(t(EFT), quote = FALSE)
utils::write.csv(data.frame(gene = seq_len(G), EF$par, reason = EF$why), fn("efron_rows_observed"), row.names = FALSE)

## ---- HC table: observed vs held-out permutation -------------------------------------------------------------------------------------------------------------------------
hct <- do.call(rbind, lapply(names(HC), function(src) { h <- HC[[src]]; hp <- HCp[[src]]; pm <- stats::median(hp$hc, na.rm = TRUE); ks <- h$kstar; ksp <- hp$kstar; kk <- ks[ks > 0]
  data.frame(dataset = ds, source = src, kstar_median = stats::median(ks), kstar_q10 = unname(quantile(ks, .1)), kstar_q50 = unname(quantile(ks, .5)), kstar_q90 = unname(quantile(ks, .9)), kstar_q90_over_q10 = unname(quantile(ks, .9)) / max(unname(quantile(ks, .1)), 1),
    kstar_nonzero_q10 = unname(quantile(kk, .1)), kstar_nonzero_q90 = unname(quantile(kk, .9)), share_kstar0 = mean(ks == 0), share_kstar_ge_cap = mean(ks >= P4$setcap), share_capped_k50 = mean(pmin(ks, P4$setcap) >= P4$setcap),
    perm_kstar_median = stats::median(ksp), perm_kstar_q10 = unname(quantile(ksp, .1)), perm_kstar_q90 = unname(quantile(ksp, .9)), perm_share_kstar0 = mean(ksp == 0),
    hc_obs_median = stats::median(h$hc, na.rm = TRUE), hc_perm_median = pm, share_obs_hc_gt_perm_median = mean(h$hc > pm, na.rm = TRUE), share_obs_hc_gt_perm_paired = mean(h$hc > hp$hc, na.rm = TRUE),
    obs_pthr_median = stats::median(h$pthr, na.rm = TRUE), perm_pthr_median = stats::median(hp$pthr, na.rm = TRUE), heldout_permutation = P4$perm) }))
utils::write.csv(hct, fn("hc"), row.names = FALSE); print(t(hct), quote = FALSE)

## ---- Spearman with Q-comb on registered candidate pairs; slopes ---------------------------------------------------------------------------------------------------------------
LAq <- build_Q(M_o); lqc <- logit_comb(LAq[cbind(ci, cj)], LAq[cbind(cj, ci)])
Lq_idx <- matrix(NA_real_, G, ncol(idx_reg)); Lq_idx[okc] <- lqc; rm(M_o)
EQ <- do.call(rbind, lapply(names(ARM), function(a) data.frame(dataset = ds, variant = a, n_pairs = length(ci), spearman_with_Qcomb_logit = sp2(lgt(LX[[a]][okc]), lqc))))
utils::write.csv(EQ, fn("equivalence"), row.names = FALSE); print(EQ, digits = 4, row.names = FALSE)
SL <- do.call(rbind, lapply(names(ARM), function(a) { l <- lgt(ARM[[a]][wi]); do.call(rbind, lapply(P4$s_eval, function(s0) { w <- abs(ws - s0) <= P4$slope_win & abs(l) < P4$lclamp; x <- ws[w]; y <- l[w]
  b <- if (length(x) > 2) stats::cov(x, y) / stats::var(x) else NA; data.frame(dataset = ds, variant = a, s = s0, n_pairs = length(x), n_at_clamp_excluded = sum(abs(ws - s0) <= P4$slope_win & abs(l) >= P4$lclamp), slope = b, equiv_tau = ifelse(is.finite(b) & b > 0, 1 / b, Inf), logit_mean = mean(y), logit_sd = stats::sd(y), V2_tau = tau2) })) }))
utils::write.csv(SL, fn("slopes"), row.names = FALSE); print(SL[SL$s %in% c(2, 4, 6), c("variant", "s", "n_pairs", "n_at_clamp_excluded", "slope", "equiv_tau")], digits = 4, row.names = FALSE)

## ---- reuse gates (full runs only) ---------------------------------------------------------------------------------------------------------------------------------------
chk <- function(name, got, ref, tol) data.frame(check = name, got = got, stored = ref, abs_rel_diff = abs(got / ref - 1), tol = tol, pass = abs(got / ref - 1) <= tol)
Lqa <- Lq_idx; mxq <- suppressWarnings(apply(Lqa, 1, max, na.rm = TRUE)); Wq <- exp(Lqa - mxq); Wq[is.na(Wq)] <- 0; Wq <- Wq / pmax(rowSums(Wq), 1e-300); eq <- Hrow(Wq); eq[!hasc] <- NA
gate <- data.frame(check = "recomputed clipped s vs clr_scores (max abs diff)", got = chk_s, stored = 0, abs_rel_diff = chk_s, tol = 1e-9, pass = chk_s <= 1e-9)
if (!smoke) {
  vi <- utils::read.csv(sprintf("results/recipe_ladder/variant_info_%s.csv", ds)); p2 <- utils::read.csv(sprintf("results/null_softmax_probe/part2/effective_partners_%s.csv", ds)); v2r <- lad[lad$op == "V2", ]
  gate <- rbind(gate, chk("V2 tau", tau2, vi$tau_global, 1e-6), chk("V2 eff median", stats::median(v2e[hasc]), v2r$eff_median, 1e-6),
                chk("part-2 Q-comb-a eff median", stats::median(eq[hasc]), p2$median[p2$variant == "Q-comb-a" & p2$candidates == "registered"], 1e-6))
  if (!all(gate$pass)) say("GATE FAILED (see gate CSV); results kept but flagged") else say("gates pass") }
utils::write.csv(gate, fn("gate"), row.names = FALSE); print(gate, digits = 6, row.names = FALSE)
say(sprintf("done: %.0f s, peak RSS of the process %.2f GB (genes %d)", as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb(), G))
