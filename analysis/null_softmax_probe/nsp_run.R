#!/usr/bin/env Rscript
# Null-calibrated softmax probe (docs/plans/null_softmax_probe_plan.md). EXPLORATORY, DESCRIPTIVE, TRUTH-FREE: no truth file is read or scored. Run from the repo root.
#   Rscript analysis/null_softmax_probe/nsp_run.R --ds m3d|ecomac [--perms 3] [--threads 4] [--genes 0] [--tag ""] [--out results/null_softmax_probe]
# Reuses gt_lib.R (gt_topmat, gt_tau_for_eff, gt_effv, ad_fit, ad_permute_genes, ED). Nothing here builds or evaluates an operator, a walk or a read-out.
suppressPackageStartupMessages(source("analysis/global_temp_ladder/gt_lib.R"))
O <- gl_options(commandArgs(TRUE), list(ds = "", perms = 3L, threads = 4L, genes = 0L, tag = "", out = "results/null_softmax_probe"))
stopifnot(O$ds %in% c("m3d", "ecomac")); dir.create(O$out, recursive = TRUE, showWarnings = FALSE)
say <- gl_say(file.path(O$out, sprintf("run_%s%s.log", O$ds, O$tag))); say("options: ", paste(names(O), unlist(O), sep = "=", collapse = " ")); T0 <- Sys.time()
ds <- O$ds; fn <- function(x) file.path(O$out, sprintf("%s_%s%s.csv", x, ds, O$tag)); smoke <- O$genes > 0L
NSP <- list(binw = 0.1, nbin = 100L, central = 1, clip = 1e-12, ocap = 1e300, ks = 1:4, s_eval = 2:6, slope_h = 0.5)

## ---- expression matrix, as sb_load_ecoli (analysis/scoreboard/sb_lib.R lines 22-34) WITHOUT the RegulonDB / truth lines ------------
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

## ---- z from the MI matrix (clr_core.cpp clr_calibrate), pair vectors and null-check summaries ---------------------------------------
BRK <- c(0, (1:NSP$nbin) * NSP$binw)                   # bins: s = 0 | (0, .1] ... (9.9, 10] | > 10  -> index 1 .. nbin + 2
hist_s <- function(s) tabulate(findInterval(s, BRK, left.open = TRUE) + 1L, nbins = NSP$nbin + 2L)
pair_stats <- function(f, ut) {
  M <- f$mi; diag(M) <- 0; mu <- rowSums(M) / G; M <- M - mu; sdv <- sqrt(rowSums(M^2) / (G - 1)); z <- M / sdv; z[!is.finite(z)] <- 0; rm(M)
  zij <- z[ut]; zji <- t(z)[ut]; rm(z)
  su <- (zij + zji) / sqrt(2); zc_i <- pmax(zij, 0); zc_j <- pmax(zji, 0); sc <- (zc_i + zc_j) / sqrt(2)
  chk <- max(abs(sc - f$clr_scores[ut]))
  mom <- function(s, zi, zj) { n <- length(s); c(n = n, sum = sum(s), sumsq = sum(s^2), setNames(vapply(NSP$ks, function(k) sum(s > k), 0), paste0("gt", NSP$ks)),
                                              sxy = sum(zi * zj), sx = sum(zi), sy = sum(zj), sxx = sum(zi^2), syy = sum(zj^2)) }
  list(clip = mom(sc, zc_i, zc_j), unclip = mom(su, zij, zji), hist = hist_s(sc), chk = chk, rss = gl_vmhwm_gb()) }
fin <- function(m) with(as.list(m), { mean <- sum / n; v <- sumsq / n - mean^2; sdd <- sqrt(v * n / (n - 1))
  c(n = n, mean = mean, sd = sdd, var = sdd^2, rho = (sxy / n - (sx / n) * (sy / n)) / sqrt((sxx / n - (sx / n)^2) * (syy / n - (sy / n)^2)),
    setNames(m[paste0("gt", NSP$ks)] / n, paste0("frac_gt", NSP$ks)), setNames(pnorm(NSP$ks, lower.tail = FALSE), paste0("nominal_gt", NSP$ks))) })
ut <- upper.tri(matrix(0, G, G)); npair <- sum(ut)

## ---- observed fit: candidates, V2, local -------------------------------------------------------------------------------------------
f <- ad_fit(X, O$threads); C <- f$clr_scores; PS <- list(obs = pair_stats(f, ut)); f$release(); rm(f); invisible(gc(verbose = FALSE))
if (PS$obs$chk > 1e-9) stop("recomputed clipped s differs from f$clr_scores: ", PS$obs$chk)
say(sprintf("observed fit done; max |recomputed s - clr_scores| = %.2e; peak RSS %.2f GB", PS$obs$chk, gl_vmhwm_gb()))
Tm <- gt_topmat(C); rm(C); invisible(gc(verbose = FALSE)); hasc <- !is.na(Tm$idx[, 1]); ncand <- rowSums(!is.na(Tm$idx)); say(sprintf("genes with at least one positive candidate: %d of %d", sum(hasc), G))
tau2 <- gt_tau_for_eff(Tm); v2e <- rep(NA_real_, G); v2e[hasc] <- gt_effv(Tm, tau2); say(sprintf("V2 tau = %.8f (log2 %.4f)", tau2, log2(tau2)))
loc_w <- function(s, keff = 10) if (length(s) <= keff) rep(1 / length(s), length(s)) else clr:::.softmax_weights(s, keff)
w2eff <- function(w) exp(-sum(w[w > 0] * log(w[w > 0])))
loc_eff <- rep(NA_real_, G); loc_mw <- rep(NA_real_, G); v2_mw <- rep(NA_real_, G)
for (g in which(hasc)) { s <- Tm$sc[g, ]; s <- s[!is.na(s)]; w <- loc_w(s); loc_eff[g] <- w2eff(w); loc_mw[g] <- max(w) }
w2 <- gt_w(Tm, tau2); w2 <- w2 / pmax(rowSums(w2), 1e-300); v2_mw[hasc] <- apply(w2[hasc, , drop = FALSE], 1, max); rm(w2)
rowmax <- Tm$rowmax; rowmax[!is.finite(rowmax)] <- NA
spear <- function(mw) suppressWarnings(stats::cor(rowmax[hasc], mw[hasc], method = "spearman"))

## ---- permuted fits (registered seeds ED$seed + 7000 + p), sequential in this process (no forking after a fit) -------------------------
for (p in seq_len(O$perms)) {
  fp <- ad_fit(ad_permute_genes(X, ED$seed + 7000L + p), O$threads); PS[[paste0("perm", p)]] <- pair_stats(fp, ut); fp$release(); rm(fp); invisible(gc(verbose = FALSE))
  say(sprintf("permutation %d done (chk %.1e, peak RSS %.2f GB)", p, PS[[paste0("perm", p)]]$chk, gl_vmhwm_gb())) }
rm(X)
pn <- grep("^perm", names(PS), value = TRUE); if (any(vapply(PS[pn], function(x) x$chk, 0) > 1e-9)) stop("permuted-fit s check failed")
pool <- function(kind) Reduce(`+`, lapply(PS[pn], function(x) x[[kind]]))

## ---- rule 1: null check table ------------------------------------------------------------------------------------------------------
nrow1 <- function(label, kind, m) { r <- fin(m); data.frame(dataset = ds, set = label, score = kind, t(r), row.names = NULL) }
nc <- do.call(rbind, c(list(nrow1("observed", "clipped", PS$obs$clip), nrow1("observed", "unclipped", PS$obs$unclip), nrow1(sprintf("permuted (pooled, %d)", length(pn)), "clipped", pool("clip")),
                            nrow1(sprintf("permuted (pooled, %d)", length(pn)), "unclipped", pool("unclip"))),
                       lapply(pn, function(q) nrow1(q, "clipped", PS[[q]]$clip)), lapply(pn, function(q) nrow1(q, "unclipped", PS[[q]]$unclip))))
nc$var_pred_1_plus_rho <- 1 + nc$rho; utils::write.csv(nc, fn("null_check"), row.names = FALSE); print(nc[, c("set", "score", "mean", "sd", "var", "rho", "frac_gt2", "nominal_gt2", "frac_gt3", "nominal_gt3", "frac_gt4", "nominal_gt4")], digits = 4, row.names = FALSE)
pc <- fin(pool("clip")); mE <- unname(pc["mean"]); sE <- unname(pc["sd"]); say(sprintf("empirical null (clipped s, pooled permutations, all pairs): mean %.5f sd %.5f", mE, sE))

## ---- rule 2: three calibrations ----------------------------------------------------------------------------------------------------
lN <- function(s) pnorm(s, log.p = TRUE) - pnorm(s, lower.tail = FALSE, log.p = TRUE)       # log(1 - p) - log p, p = nominal one-sided normal p-value of s
lE <- function(s) lN((s - mE) / sE)
ho <- PS$obs$hist; hp <- pool("hist") / length(pn)                                            # counts per bin (index 1 = zero bin, 2..101 = (0,10] bins, 102 = overflow)
cen <- 2:(1 + round(NSP$central / NSP$binw)); pi0 <- min(1, sum(hp[cen]) / sum(ho[cen]))
pos <- 2:(NSP$nbin + 2L); okb <- pos[ho[pos] > 0]; raw <- pi0 * (hp[okb] / npair) / (ho[okb] / npair)
iso <- rev(stats::isoreg(rev(raw))$yf); lf_bin <- rep(NA_real_, NSP$nbin + 2L); lf_bin[okb] <- pmin(pmax(iso, NSP$clip), 1 - NSP$clip)
last <- NA_real_; for (b in pos) { if (is.na(lf_bin[b])) lf_bin[b] <- last else last <- lf_bin[b] }  # empty bins (no observed pair) take the value of the nearest lower non-empty bin
lfdr_of <- function(s) { b <- findInterval(s, BRK, left.open = TRUE) + 1L; v <- lf_bin[pmax(b, 2L)]; v[is.na(v)] <- 1 - NSP$clip; v }
lF <- function(s) log1p(-lfdr_of(s)) - log(lfdr_of(s))
say(sprintf("lfdr: pi0 = %.4f; lfdr at bins s in (0.5,0.6] %.3g, (1,1.1] %.3g, (2,2.1] %.3g, (3,3.1] %.3g, (4,4.1] %.3g, > 5: min %.3g", pi0, lf_bin[7], lf_bin[12], lf_bin[22], lf_bin[32], lf_bin[42], min(lf_bin[52:102])))
hist_tab <- data.frame(dataset = ds, bin = seq_along(ho), lower = c(NA, BRK), upper = c(0, BRK[-1], Inf)[seq_along(ho)], obs_count = ho, perm_count_mean = hp, obs_rate = ho / npair, perm_rate = hp / npair, lfdr_bin = lf_bin)
utils::write.csv(hist_tab, fn("lfdr_histogram"), row.names = FALSE)
CAL <- list(N = lN, E = lE, F = lF)

## ---- rule 4: slopes and equivalent tau ---------------------------------------------------------------------------------------------
sl <- do.call(rbind, lapply(names(CAL), function(k) { fl <- CAL[[k]]; h <- NSP$slope_h; sv <- NSP$s_eval; slope <- (fl(sv + h) - fl(sv - h)) / (2 * h)
  data.frame(dataset = ds, calibration = k, s = sv, logodds = fl(sv), slope = slope, equiv_tau = ifelse(slope > 0, 1 / slope, Inf), V2_tau = tau2) }))
utils::write.csv(sl, fn("slopes"), row.names = FALSE); print(sl, digits = 4, row.names = FALSE)

## ---- rule 3 / 4: conversions and effective partners --------------------------------------------------------------------------------
# (a) plain softmax over the candidates; (b) null slot: weight o_j / (1 + sum o), self = 1 / (1 + sum o), o = min(exp(l), 1e300)
sc <- Tm$sc; Hrow <- function(W, self = NULL) { WL <- ifelse(W > 0, W * log(W), 0); h <- -rowSums(WL); if (!is.null(self)) h <- h - ifelse(self > 0, self * log(self), 0); exp(h) }
variants <- list(); rows <- list(); cmp <- list(); pg <- data.frame(gene = seq_len(G), has_candidate = hasc, n_cand = ncand, local = loc_eff, V2 = v2e)
summ <- function(x) c(mean = mean(x), median = stats::median(x), q10 = unname(quantile(x, .1)), q50 = unname(quantile(x, .5)), q90 = unname(quantile(x, .9)), min = min(x), max = max(x))
for (k in names(CAL)) { L <- sc; L[] <- CAL[[k]](sc); L[is.na(sc)] <- NA                       # NA stays NA
  # (a)
  La <- L - apply(L, 1, max, na.rm = TRUE); Wa <- exp(La); Wa[is.na(Wa)] <- 0; Wa <- Wa / pmax(rowSums(Wa), 1e-300); ea <- Hrow(Wa); ea[!hasc] <- NA
  mwa <- apply(Wa, 1, max); mwa[!hasc] <- NA
  # (b)
  Ob <- exp(pmin(L, log(NSP$ocap))); Ob[is.na(Ob)] <- 0; den <- 1 + rowSums(Ob); Wb <- Ob / den; self <- 1 / den; eb <- Hrow(Wb, self); mwb <- apply(Wb, 1, max)
  for (cv in c("a", "b")) { id <- paste0(k, "-", cv); e <- if (cv == "a") ea else eb; mw <- if (cv == "a") mwa else mwb; sf <- if (cv == "b") self else rep(NA_real_, G)
    pg[[paste0(id, "_eff")]] <- e; if (cv == "b") pg[[paste0(id, "_self")]] <- sf; ee <- e[hasc]
    rows[[id]] <- data.frame(dataset = ds, variant = id, calibration = k, conversion = cv, n_genes_in_row = length(ee), t(summ(ee)), share_eff_lt_1.5 = mean(ee < 1.5),
                             self_mass_mean = if (cv == "b") mean(sf[hasc]) else NA, self_mass_median = if (cv == "b") stats::median(sf[hasc]) else NA, share_self_gt_0.5 = if (cv == "b") mean(sf[hasc] > 0.5) else NA,
                             n_genes_no_candidate = sum(!hasc), spearman_rowmax_s_vs_rowmax_weight = spear(mw), stringsAsFactors = FALSE)
    if (cv == "b") rows[[id]]$n_genes_eff_incl_noncand <- sum(!hasc) } }
ref_rows <- list(local = list(e = loc_eff, mw = loc_mw), V2 = list(e = v2e, mw = v2_mw))
for (id in names(ref_rows)) { ee <- ref_rows[[id]]$e[hasc]
  rows[[id]] <- data.frame(dataset = ds, variant = id, calibration = NA, conversion = NA, n_genes_in_row = length(ee), t(summ(ee)), share_eff_lt_1.5 = mean(ee < 1.5), self_mass_mean = NA, self_mass_median = NA, share_self_gt_0.5 = NA,
                           n_genes_no_candidate = sum(!hasc), spearman_rowmax_s_vs_rowmax_weight = spear(ref_rows[[id]]$mw), stringsAsFactors = FALSE) }
R <- do.call(rbind, lapply(rows, function(r) { r$n_genes_eff_incl_noncand <- NULL; r }))
# nearest stored ladder temperature (by median effective partners) for each variant
lad <- utils::read.csv("results/global_temp_ladder/effective_partners.csv", stringsAsFactors = FALSE); lad <- lad[lad$dataset == ds, ]
R$nearest_ladder_op <- vapply(R$median, function(m) lad$op[which.min(abs(lad$eff_median - m))], ""); R$nearest_ladder_tau <- lad$tau[match(R$nearest_ladder_op, lad$op)]
utils::write.csv(R, fn("effective_partners"), row.names = FALSE); utils::write.csv(lad, fn("ladder_effective_partners_stored"), row.names = FALSE); utils::write.csv(pg, fn("per_gene"), row.names = FALSE)
print(R[, c("variant", "mean", "median", "q10", "q90", "min", "max", "share_eff_lt_1.5", "self_mass_median", "share_self_gt_0.5", "spearman_rowmax_s_vs_rowmax_weight", "nearest_ladder_op")], digits = 4, row.names = FALSE)

## ---- gates against stored tables (full runs only) ----------------------------------------------------------------------------------
gate <- NULL
if (!smoke) {
  vi <- utils::read.csv(sprintf("results/recipe_ladder/variant_info_%s.csv", ds)); ss <- utils::read.csv(sprintf("results/recipe_ladder/softmax_summary_%s.csv", ds)); sr <- utils::read.csv(sprintf("results/recipe_ladder/softmax_rows_%s.csv", ds))
  v2r <- lad[lad$op == "V2", ]
  chk <- function(name, got, ref, tol) data.frame(check = name, got = got, stored = ref, abs_rel_diff = abs(got / ref - 1), tol = tol, pass = abs(got / ref - 1) <= tol)
  gate <- rbind(chk("V2 tau", tau2, vi$tau_global, 1e-6), chk("V2 eff median", stats::median(v2e[hasc]), v2r$eff_median, 1e-6), chk("V2 eff q90", unname(quantile(v2e[hasc], .9)), v2r$eff_q90, 1e-6),
                chk("V2 eff max", max(v2e[hasc]), v2r$eff_max, 1e-6), chk("V2 spearman rowmax s vs rowmax weight", spear(v2_mw), vi$cor_maxclr_maxweight_V2_spearman, 1e-6),
                chk("local spearman rowmax s vs rowmax weight", spear(loc_mw), ss$cor_maxclr_maxweight_spearman[ss$rows == "all genes"], 1e-6),
                chk("local eff median", stats::median(loc_eff[hasc]), stats::median(sr$eff_partners), 1e-6), chk("local max weight median", stats::median(loc_mw[hasc]), vi$max_weight_median_registered, 1e-6))
  utils::write.csv(gate, fn("gate"), row.names = FALSE); print(gate, digits = 6, row.names = FALSE); if (!all(gate$pass)) say("GATE FAILED (see gate CSV); results kept but flagged") else say("gates pass") }
say(sprintf("done: %.0f s, peak RSS of the process %.2f GB (genes %d)", as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb(), G))
saveRDS(list(PS = lapply(PS, function(x) x[c("clip", "unclip", "hist", "chk")]), mE = mE, sE = sE, pi0 = pi0, tau2 = tau2), file.path(O$out, sprintf("summaries_%s%s.rds", ds, O$tag)))
