# Sparse attention, empirical Bayes and Berk-Jones arms (docs/plans/sparse_attention_eb_bj_plan.md): shared helpers. EXPLORATORY, DESCRIPTIVE; spent truths. Source from the repo root.
# Only the construction of the attention row changes; everything downstream (lazy walk P = 0.5 I + 0.5 A, t = 9, second context-likelihood read-out) is the registered code
# (gl_finish_A, Matrix::Diagonal + alpha * A, gl_walk, wl_tca_vec). Reused unchanged: hc_lib.R (-> gt_lib.R -> wl_lib.R; P4, zmat, A_from_sets, P_from_A, eff_rows), the
# Stouffer / correlation-corrected t matrix and the higher-criticism row rule of nsp4_run.R (copied below line by line for ONE row), load_X of nsp4_run.R.
suppressPackageStartupMessages(source("analysis/hc_eig_scoring/hc_lib.R"))
SA <- list(out = "results/sparse_attention_arms", cache = "results/sparse_attention_arms/cache", cap = 50L, alpha = 0.5, bj_frac = 0.1, perms = 1:10, taus = c(2, 4),
           gate = list(eff_lo = 1.5, eff_hi = 40, share1_max = 0.5, abstain_max = 0.25), sep_band = c(0.8, 1.25))
stopifnot(identical(P4$alpha0, 0.1), identical(P4$setcap, 50L), SA$bj_frac == P4$alpha0)   # the Berk-Jones row fraction is the higher-criticism row fraction of part 4

## ---- arm table (ids, plan section 1; fixed constants counted as in section 1: cap, order, row fraction, temperature) ---------------------------------------
SA_ARMS <- data.frame(stringsAsFactors = FALSE,
  id      = c("UT_c", "SM_c", "SM_u", "EN_c", "EN_u", "ASH_c", "ASH_u", "LF_c", "LF_u", "BJ_c", "BJ_u", "HCU", "SM_c_t2", "SM_c_t4", "EN_c_t2", "EN_c_t4"),
  arm     = c("UT", "SPARSEMAX", "SPARSEMAX", "ENTMAX15", "ENTMAX15", "EB-ASH", "EB-ASH", "EB-LFDR", "EB-LFDR", "BERKJONES", "BERKJONES", "HCU", "SPARSEMAX", "SPARSEMAX", "ENTMAX15", "ENTMAX15"),
  version = c("capped", "capped", "uncapped", "capped", "uncapped", "capped", "uncapped", "capped", "uncapped", "capped", "uncapped", "capped (as stored)", "capped", "capped", "capped", "capped"),
  tau     = c(1, 1, 1, 1, 1, NA, NA, NA, NA, NA, NA, NA, 2, 4, 2, 4),
  n_constants = c(1, 1, 0, 2, 1, 1, 0, 1, 0, 2, 1, 2, 2, 2, 3, 3),
  constants = c("cap 50", "cap 50", "none", "cap 50, order 1.5", "order 1.5", "cap 50", "none (package defaults)", "cap 50", "none (package defaults)", "cap 50, row fraction 0.1", "row fraction 0.1",
                "cap 50, row fraction 0.1", "cap 50, temperature", "cap 50, temperature", "cap 50, order 1.5, temperature", "cap 50, order 1.5, temperature"),
  role    = c("reference", rep("arm", 10), "comparator", rep("ladder", 4)))
SA_ARMS$label <- c("Softmax at unit temperature, top 50 candidates (UT)", "Sparsemax attention, top 50 candidates", "Sparsemax attention, all positive candidates",
  "1.5-entmax attention, top 50 candidates", "1.5-entmax attention, all positive candidates", "Empirical Bayes (adaptive shrinkage) weights, top 50 candidates",
  "Empirical Bayes (adaptive shrinkage) weights, all positive candidates", "Empirical Bayes (Efron local false discovery rate) weights, top 50 candidates",
  "Empirical Bayes (Efron local false discovery rate) weights, all positive candidates", "Berk-Jones sets, top 50", "Berk-Jones sets, uncapped", "Higher-criticism partners, uniform weights (as stored)",
  "Sparsemax attention, logits s/2, top 50", "Sparsemax attention, logits s/4, top 50", "1.5-entmax attention, logits s/2, top 50", "1.5-entmax attention, logits s/4, top 50")
SA_ARMS$tau_ladder <- ifelse(SA_ARMS$role == "ladder", SA_ARMS$tau, NA)

## ---- sparse projections (exact sort-based algorithms) ---------------------------------------------------------------------------------------------------
# sparsemax (Martins and Astudillo 2016): Euclidean projection of z onto the probability simplex
sparsemax <- function(z) { zs <- sort(z, decreasing = TRUE); cs <- cumsum(zs); k <- seq_along(zs); kk <- max(which(1 + k * zs > cs)); tau <- (cs[kk] - 1) / kk; pmax(z - tau, 0) }
# 1.5-entmax (Peters et al. 2019, closed-form sort method): p = [z/2 - tau*]_+^2
entmax15 <- function(z) { X <- z / 2; X <- X - max(X); Xs <- sort(X, decreasing = TRUE); k <- seq_along(Xs); mn <- cumsum(Xs) / k; mq <- cumsum(Xs^2) / k
  ss <- k * (mq - mn^2); delta <- pmax((1 - ss) / k, 0); tau <- mn - sqrt(delta); sz <- sum(tau <= Xs); pmax(X - tau[sz], 0)^2 }
# brute-force references: bisection on the threshold
sparsemax_bisect <- function(z) { lo <- min(z) - 1; hi <- max(z); for (it in 1:200) { mid <- (lo + hi) / 2; if (sum(pmax(z - mid, 0)) > 1) lo <- mid else hi <- mid }; pmax(z - (lo + hi) / 2, 0) }
entmax15_bisect <- function(z) { X <- z / 2; lo <- max(X) - 1; hi <- max(X); for (it in 1:200) { mid <- (lo + hi) / 2; if (sum(pmax(X - mid, 0)^2) > 1) lo <- mid else hi <- mid }; pmax(X - (lo + hi) / 2, 0)^2 }

## ---- data (nsp4_run.R load_X, verbatim) ------------------------------------------------------------------------------------------------------------
sa_load_X <- function(ds) {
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
sa_cache <- function(kind, ds, p = 0L, ext = "rds") file.path(SA$cache, sprintf("%s_%s_p%02d.%s", kind, ds, p, ext))

## ---- row machinery ---------------------------------------------------------------------------------------------------------------------------------------
l1m <- function(x) ifelse(x > -log(2), log(-expm1(x)), log1p(-exp(x)))       # log(1 - exp(x)), x <= 0 (nsp4_run.R)
# One gene's attention rows for every arm. C: clipped Stouffer score matrix (registered, diag 0); T: correlation-corrected unclipped Stouffer t (NA diagonal). Globals: G, NN.
# Returns list(arm id -> list(j, w)) with only positive weights (an empty j = the row abstains and attends to itself), plus diagnostics.
sa_row <- function(i, C, T, ash_on = TRUE, lf_on = TRUE) {
  ci <- C[i, ]; ci[i] <- -Inf
  pos <- which(ci > 0); o <- pos[order(ci[pos], decreasing = TRUE)]      # all positive candidates, best first (the registered tie rule: order(decreasing = TRUE), stable)
  s <- ci[o]; m <- length(o); mc <- min(m, SA$cap); out <- list(); dg <- list(n_cand = m)
  put <- function(id, j, w) { k <- is.finite(w) & w > 0; out[[id]] <<- list(j = j[k], w = w[k]) }
  if (m > 0L) {
    sc <- s[seq_len(mc)]; jc <- o[seq_len(mc)]
    w2 <- exp((sc - max(sc)) / 1); put("UT_c", jc, w2 / pmax(sum(w2), 1e-300))                          # UT: gt_w / gt_make_P arithmetic at tau 1
    put("SM_c", jc, sparsemax(sc)); put("SM_u", o, sparsemax(s)); put("EN_c", jc, entmax15(sc)); put("EN_u", o, entmax15(s))
    for (tau in SA$taus) { put(sprintf("SM_c_t%d", tau), jc, sparsemax(sc / tau)); put(sprintf("EN_c_t%d", tau), jc, entmax15(sc / tau)) }
  }
  tv <- T[i, -i]; jj <- seq_len(G)[-i]; lp <- stats::pnorm(tv, lower.tail = FALSE, log.p = TRUE)
  ## empirical Bayes arms: weights 1 - local false discovery rate of the candidates; sum of raw weights below 1 abstains
  eb <- function(id, lfdr) { if (m == 0L || is.null(lfdr) || anyNA(lfdr)) { put(paste0(id, "_c"), integer(0), numeric(0)); put(paste0(id, "_u"), integer(0), numeric(0)); return(invisible()) }
    pk <- o - (o > i); wu <- 1 - pmin(pmax(lfdr[pk], 0), 1); wc <- wu[seq_len(mc)]
    put(paste0(id, "_u"), o, if (sum(wu) < 1) numeric(0) else wu / sum(wu)); put(paste0(id, "_c"), jc, if (sum(wc) < 1) numeric(0) else wc / sum(wc)); invisible() }
  if (ash_on) { lf <- tryCatch(suppressWarnings(suppressMessages(ashr::get_lfdr(ashr::ash(tv, 1, mixcompdist = "normal")))), error = function(e) NULL)
    dg$ash_fail <- is.null(lf) || anyNA(lf); eb("ASH", lf) }
  if (lf_on) { lf <- tryCatch(suppressWarnings(suppressMessages(locfdr::locfdr(tv, nulltype = 2, plot = 0)$fdr)), error = function(e) NULL)
    dg$lf_fail <- is.null(lf) || length(lf) != length(tv) || anyNA(lf); eb("LF", lf) }
  ## higher criticism (nsp4_run.R hc_all, one row) and Berk-Jones on the same Gaussian upper-tail p of t
  K <- floor(P4$alpha0 * NN); od <- order(lp); lps <- lp[od[seq_len(K)]]; ps <- exp(lps); k <- seq_len(K)
  valid <- ps >= 1 / NN & ps < 1; kb <- 0L
  if (any(valid)) { h <- sqrt(NN) * (k / NN - ps) / sqrt(ps * (1 - ps)); h[!valid] <- -Inf; kb <- which.max(h) }
  dg$kstar_hc <- kb; kk <- min(kb, SA$cap); put("HCU", if (kk > 0L) jj[od[seq_len(kk)]] else integer(0), if (kk > 0L) rep(1 / kk, kk) else numeric(0))
  a <- k / NN; adm <- a > ps & ps > 0 & ps < 1                                                              # one-sided Berk-Jones: only k / n > p_(k) counts
  bj <- rep(-Inf, K); bj[adm] <- NN * (a[adm] * (log(a[adm]) - lps[adm]) + (1 - a[adm]) * (log1p(-a[adm]) - l1m(lps[adm])))
  kj <- if (any(adm)) which.max(bj) else 0L; dg$kstar_bj <- kj
  put("BJ_u", if (kj > 0L) jj[od[seq_len(kj)]] else integer(0), if (kj > 0L) rep(1 / kj, kj) else numeric(0))
  kc <- min(kj, SA$cap); put("BJ_c", if (kc > 0L) jj[od[seq_len(kc)]] else integer(0), if (kc > 0L) rep(1 / kc, kc) else numeric(0))
  list(w = out, dg = dg) }

# triplets of every arm from the list of rows
sa_triplets <- function(R, ids) { n <- length(R); lapply(stats::setNames(ids, ids), function(id) {
  L <- lapply(R, function(r) r$w[[id]]); len <- vapply(L, function(x) length(x$j), 0L)
  list(i = rep.int(seq_len(n), len), j = unlist(lapply(L, `[[`, "j"), use.names = FALSE), w = unlist(lapply(L, `[[`, "w"), use.names = FALSE)) }) }
# per-gene support and effective partners (exp of entropy of the normalised partner weights) of one triplet set; abstaining genes: support 0, effective NA
sa_gene_stats <- function(tr, n) { w <- tr$w; sup <- tabulate(tr$i[w > 0], n); h <- -rowsum(w * log(w), tr$i, reorder = FALSE); eff <- rep(NA_real_, n); eff[as.integer(rownames(h))] <- exp(h[, 1])
  eff[sup == 0L] <- NA_real_; data.frame(support = sup, eff = eff) }

## ---- operator and read-outs ----------------------------------------------------------------------------------------------------------------------------------
# lazy operator from triplets: the construction of gt_make_P / A_from_sets (dense A, gl_finish_A: rows without mass attend to themselves, then 0.5 I + 0.5 A)
sa_make_P <- function(tr, n, alpha = SA$alpha) { A2 <- matrix(0, n, n); A2[cbind(tr$i, tr$j)] <- tr$w; A <- gl_finish_A(A2); rm(A2)
  P <- Matrix::Diagonal(n, 1 - alpha) + alpha * Matrix::Matrix(A, sparse = TRUE); rm(A); P }
# packed score vector of the t = 9 walk of one operator
sa_walk9 <- function(P, U) { v <- NULL; un <- NA_real_; n <- nrow(P); gl_walk(P, GTL$t_fixed, function(t, Pt) { v <<- wl_tca_vec(Pt, U); un <<- (sum(Pt == 0)) / (as.numeric(n) * n - n) }); attr(v, "unreachable") <- un; v }   # unreachable = share of off-diagonal pairs with P^9 = 0 (read-out 0 there)
