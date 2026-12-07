# Adaptive-width and eigengene-node arms (docs/plans/hc_eig_scoring_plan.md): shared helpers. EXPLORATORY, DESCRIPTIVE; spent E. coli truths. Source from the repo root.
# Reused unchanged: gt_lib.R (V2: gt_topmat / gt_make_P / gt_tau_for_eff / gt_effv; wl_lib and the files it sources: gl_walk, gl_zmat, wl_tca_vec, wl_eval, truths),
# nsp4_run.R (higher criticism hc_all, Efron row fit efron_row, Stouffer t matrix; copied below WITHOUT change except that they are functions of globals G, NN, P4, rho_hat as there).
suppressPackageStartupMessages(source("analysis/global_temp_ladder/gt_lib.R"))
HCE <- list(out = "results/hc_eig_scoring", cap = 50L, keff = 10, t = 9L, n_eig = 40L, drop_r2_1 = 0.8, drop_r2_3 = 0.9, boot = 1000L, boot_seed = 1L, alpha = 0.5)
P4 <- list(lambda = 0.5, nbins = 120L, spl_df = 7L, win_mad = 1.5, min_bins = 5L, alpha0 = 0.1, lclamp = 1e4, ocap = 1e300, setcap = 50L, s_eval = 2:6, slope_win = 0.5, slope_min = 1.5, perm = 10L)  # nsp4_run.R line 11 verbatim

## ---- data: real (wl_load) or a synthetic gene subset for smoke tests (no real label is read) -------------------------------------------------
hc_data <- function(ds, genes = 0L, synthetic = FALSE) {
  if (genes <= 0L) { D <- wl_load(ds, synthetic); return(D) }
  D <- wl_load(ds, TRUE); set.seed(AD$seed); keep <- sort(sample(nrow(D$X), genes)); D$X <- D$X[keep, , drop = FALSE]; D$genes <- D$genes[keep]; G <- nrow(D$X)
  for (k in c("SC", "all", "complexes")) D$pooled[[k]] <- wl_synth_pooled(k, G, 1L + match(k, c("SC", "all", "complexes")))
  D$edge <- list(SC = wl_synth_edge(G, 11L), all = wl_synth_edge(G, 12L)); D$G <- G; D$U <- gl_ut(G); D$synthetic <- TRUE; D }

## ---- nsp4_run.R functions (copied; globals G, NN, P4, rho_hat) ---------------------------------------------------------------------------
zmat <- function(M) { diag(M) <- 0; mu <- rowSums(M) / G; M <- M - mu; sdv <- sqrt(rowSums(M^2) / (G - 1)); z <- M / sdv; z[!is.finite(z)] <- 0; z }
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
hc_all <- function(LPm) {                                  # LPm: G x G log p (NA diagonal); returns hc, kstar, pthr per row and the top-min(k*, cap) partner sets
  K <- floor(P4$alpha0 * NN); hc <- rep(NA_real_, G); ks <- integer(G); pt <- rep(NA_real_, G); sets <- matrix(NA_integer_, G, P4$setcap)
  for (i in seq_len(G)) { lp <- LPm[i, -i]; jj <- seq_len(G)[-i]; o <- order(lp); ps <- exp(lp[o[seq_len(K)]]); k <- seq_len(K); valid <- ps >= 1 / NN & ps < 1
    if (any(valid)) { h <- sqrt(NN) * (k / NN - ps) / sqrt(ps * (1 - ps)); h[!valid] <- -Inf; kb <- which.max(h); hc[i] <- h[kb]; ks[i] <- kb; pt[i] <- ps[kb]
      kk <- min(kb, P4$setcap); sets[i, seq_len(kk)] <- jj[o[seq_len(kk)]] } }
  list(hc = hc, kstar = ks, pthr = pt, sets = sets) }

## ---- attention rows -------------------------------------------------------------------------------------------------------------------------
# LOCAL rule of one row (nsp4_run.R loc_w): softmax with per-gene temperature, keff 10; rows with 10 or fewer candidates uniform
loc_w <- function(s, keff = HCE$keff) if (length(s) <= keff) rep(1 / length(s), length(s)) else clr:::.softmax_weights(s, keff)
P_from_A <- function(A, alpha = HCE$alpha) { n <- nrow(A); Matrix::Diagonal(n, 1 - alpha) + alpha * Matrix::Matrix(A, sparse = TRUE) }
A_from_P <- function(P, alpha = HCE$alpha) { A <- as.matrix(P) / alpha; diag(A) <- diag(A) - (1 - alpha) / alpha; A }
# raw attention (before gl_finish_A) from index / weight matrices (rows with no entry attend to themselves through gl_finish_A)
A_from_sets <- function(idx, W) { n <- nrow(idx); A2 <- matrix(0, n, n); ok <- !is.na(idx) & W > 0; ok[is.na(ok)] <- FALSE; A2[cbind(row(idx)[ok], idx[ok])] <- W[ok]; gl_finish_A(A2) }
# effective partners exp(entropy) of the partner weights of every row (self weight excluded, renormalised); rows without partners NA
eff_rows <- function(A) { n <- nrow(A); d <- diag(A); diag(A) <- 0; rs <- rowSums(A); has <- rs > 1e-12; A <- A / pmax(rs, 1e-300)
  e <- exp(-rowSums(ifelse(A > 0, A * log(A), 0))); e[!has] <- NA_real_; e[seq_len(n)] }

## ---- eigengene screen (plan section 3) -----------------------------------------------------------------------------------------------------------
eig_top <- function(Xc, k) svd(Xc, nu = 0L, nv = k)$v                       # N x k eigengenes (right singular vectors) of the gene-centred matrix
eig_forward <- function(e, Zg, nsel = 3L) {                                   # greedy forward selection on gene columns of Zg (N x G, centred): returns selected indices and cumulative R^2 on e
  e <- e - mean(e); ne <- sum(e^2); Q <- matrix(0, length(e), 0); sel <- integer(0); r2 <- numeric(0); gg <- colSums(Zg^2)
  for (s in seq_len(nsel)) { re <- e - if (ncol(Q)) Q %*% crossprod(Q, e) else 0; num <- as.numeric(crossprod(Zg, re))
    qz <- if (ncol(Q)) colSums(crossprod(Q, Zg)^2) else 0; den <- sqrt(pmax(gg - qz, 1e-12)); cr <- abs(num) / den; cr[sel] <- -Inf; g <- which.max(cr); sel <- c(sel, g)
    q <- Zg[, g] - if (ncol(Q)) Q %*% crossprod(Q, Zg[, g]) else 0; Q <- cbind(Q, q / sqrt(sum(q^2))); r2 <- c(r2, sum(crossprod(Q, e)^2) / ne) }
  list(sel = sel, r2 = r2) }
r2_on <- function(e, Xs) { e <- e - mean(e); Xs <- scale(t(Xs), center = TRUE, scale = FALSE); f <- stats::lm.fit(cbind(1, Xs), e); 1 - sum(f$residuals^2) / sum(e^2) }
eig_screen <- function(X, say = function(...) invisible(NULL)) {
  Xc <- X - rowMeans(X); k <- HCE$n_eig; V <- eig_top(Xc, k); sv <- svd(Xc, nu = 0L, nv = 0L)$d; ve <- sv[seq_len(k)]^2 / sum(sv^2)
  Zg <- t(Xc); out <- vector("list", k)
  recomputed <- function(e, genes) { Vr <- eig_top(Xc[-genes, , drop = FALSE], k); cr <- abs(stats::cor(Vr, e)); m <- which.max(cr); list(v = Vr[, m], match = cr[m]) }
  for (j in seq_len(k)) { e <- V[, j]; fw <- eig_forward(e, Zg, 3L)
    r1 <- recomputed(e, fw$sel[1]); r3 <- recomputed(e, fw$sel)
    R2_1_rec <- r2_on(r1$v, Xc[fw$sel[1], , drop = FALSE]); R2_3_rec <- r2_on(r3$v, Xc[fw$sel, , drop = FALSE])
    out[[j]] <- data.frame(eigengene = j, var_explained = ve[j], gene1 = rownames(X)[fw$sel[1]], gene2 = rownames(X)[fw$sel[2]], gene3 = rownames(X)[fw$sel[3]],
      R2_1_original = fw$r2[1], R2_3_original = fw$r2[3], match_corr_1 = r1$match, match_corr_3 = r3$match, R2_1_recomputed = R2_1_rec, R2_3_recomputed = R2_3_rec,
      dropped = R2_1_rec >= HCE$drop_r2_1 || R2_3_rec >= HCE$drop_r2_3, stringsAsFactors = FALSE)
    say(sprintf("eigengene %2d: var %.4f, best gene %s, R2 (1 gene / 3 genes) recomputed %.3f / %.3f (original %.3f / %.3f), match %.3f / %.3f -> %s", j, ve[j], rownames(X)[fw$sel[1]], R2_1_rec, R2_3_rec, fw$r2[1], fw$r2[3], r1$match, r3$match, if (out[[j]]$dropped) "DROP" else "keep")) }
  list(table = do.call(rbind, out), V = V) }
