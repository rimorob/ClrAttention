#!/usr/bin/env Rscript
# DIAGNOSTIC (descriptive, exploratory; M3D and EcoMAC are tuning sets): why do aCLR / tcaCLR / tcaCLR2 lose to CLR on the pooled direct TF-to-target AUPR ratio while the median
# per-TF AUROC does not? No test, no interval, nothing tuned. Needs the cache of 01_build_scores.R and a passed gate (02_gate.R).
#   nice -n 19 Rscript analysis/direct_edge_diag/03_diag.R --matrix m3d|ecomac
# Outputs (results/direct_edge_diag/): per_tf_<ds>_<truth>.csv, summary_size_class.csv, variants.csv, head_precision.csv, head_hub_share.csv, head_new_vs_clr.csv, hybrid.csv, symmetry.csv
source("analysis/direct_edge_diag/lib.R")
O <- tsb_args(list(matrix = "", out = "results/direct_edge_diag")); ds <- O$matrix; stopifnot(ds %in% c("m3d", "ecomac"))
if (!file.exists(file.path(O$out, "gate_direct_edge.csv"))) stop("gate has not passed (no gate_direct_edge.csv)")
K <- load_cache(ds, O$out); G <- K$G; genes <- K$genes; S <- K$S; H <- outer(K$q, K$q, "+")
say <- tsb_say(file.path(O$out, sprintf("diag_%s.log", ds)))
W <- function(x, f) utils::write.csv(x, file.path(O$out, sprintf(f, ds)), row.names = FALSE)
KS <- c(50L, 100L, 500L, 1000L, 5000L); TOP <- 1000L
sizeclass <- function(n) cut(n, c(2, 4, 10, 30, 100, Inf), labels = c("3-4", "5-10", "11-30", "31-100", ">100"))   # "3-4" added when the per-TF rule moved from 5 to 3 targets (plan E3)
sym <- data.frame(method = METH, max_abs_asymmetry = vapply(S, function(x) max(abs(x - t(x))), 0)); W(sym, "symmetry_%s.csv"); print(sym)

summ <- list(); vari <- list(); hprec <- list(); hshare <- list(); hnew <- list(); hyb <- list()
# hub-controlled matrices (same stratifier for all methods), computed once per method
SH <- lapply(S, function(x) rz_hub_stratify(x, H))
for (tr in names(K$U)) { u <- K$U[[tr]]; i <- u$i; j <- u$j; lab <- u$label; n <- length(lab); br <- mean(lab); tfs <- u$tfs
  say(sprintf("%s %s: %d TFs, %d universe pairs, %d positives (base rate %.4f)", ds, tr, length(tfs), n, sum(lab), br))
  isTF <- logical(G); isTF[tfs] <- TRUE
  ## ---- 1. per-TF table ------------------------------------------------------------------------------------------------------------------
  pt <- lapply(FIVE, function(m) { x <- tf_rows(S[[m]], u, G); x$method <- m; x }); base <- pt[[1]][, c("tf_idx", "n_targets", "n_candidates", "base_rate")]
  wide <- cbind(tf = genes[base$tf_idx], base)
  for (k in seq_along(FIVE)) { x <- pt[[k]]; stopifnot(identical(x$tf_idx, base$tf_idx)); wide[[paste0("auroc_", FIVE[k])]] <- x$auroc; wide[[paste0("ap_", FIVE[k])]] <- x$ap; wide[[paste0("apratio_", FIVE[k])]] <- x$ap_ratio }
  wide <- wide[order(-wide$n_targets), ]; utils::write.csv(wide, file.path(O$out, sprintf("per_tf_%s_%s.csv", ds, tr)), row.names = FALSE)
  cls <- as.character(sizeclass(wide$n_targets))
  for (cl in c(levels(sizeclass(1)), "all (>=3)")) { sel <- if (cl == "all (>=3)") rep(TRUE, nrow(wide)) else cls == cl; if (!any(sel)) next
    for (m in FIVE) summ[[length(summ) + 1L]] <- data.frame(dataset = ds, truth = tr, size_class = cl, n_tfs = sum(sel), method = m,
      mean_ap_ratio = mean(wide[[paste0("apratio_", m)]][sel]), median_ap_ratio = stats::median(wide[[paste0("apratio_", m)]][sel]),
      mean_auroc = mean(wide[[paste0("auroc_", m)]][sel]), median_auroc = stats::median(wide[[paste0("auroc_", m)]][sel]),
      n_beat_clr_ap_ratio = if (m == "CLR") NA_integer_ else sum(wide[[paste0("apratio_", m)]][sel] > wide$apratio_CLR[sel]),
      n_beat_clr_auroc = if (m == "CLR") NA_integer_ else sum(wide[[paste0("auroc_", m)]][sel] > wide$auroc_CLR[sel]), stringsAsFactors = FALSE) }
  ## ---- 2. pooled variants ----------------------------------------------------------------------------------------------------------------
  top5 <- as.integer(wide$tf_idx[order(-wide$n_targets, wide$tf_idx)][1:5]); say("five TFs with most truth targets: ", paste(sprintf("%s (%d)", genes[top5], wide$n_targets[match(top5, wide$tf_idx)]), collapse = ", "))
  keep_e <- !(i %in% top5 | j %in% top5); br_e <- mean(lab[keep_e])
  tfpos <- match(tfs, seq_len(G)); rowidx <- integer(G); rowidx[tfs] <- seq_along(tfs)       # TF -> row of the TF-only matrix
  pair_from_rows <- function(Rm) { vi <- ifelse(isTF[i], Rm[cbind(pmax(rowidx[i], 1L), j)], NA_real_); vj <- ifelse(isTF[j], Rm[cbind(pmax(rowidx[j], 1L), i)], NA_real_)
    ifelse(is.na(vi), vj, ifelse(is.na(vj), vi, (vi + vj) / 2)) }                           # TF-TF pair: mean of the two TFs' normalised values
  for (m in METH) { Sm <- S[[m]]
    Z <- t(vapply(tfs, function(t) { s <- Sm[t, -t]; z <- (s - mean(s)) / stats::sd(s); r <- numeric(G); r[-t] <- z; r[t] <- NA; r }, numeric(G)))
    Rk <- t(vapply(tfs, function(t) { s <- Sm[t, -t]; r <- numeric(G); r[-t] <- rank(s) / (G - 1); r[t] <- NA; r }, numeric(G)))
    v0 <- Sm[cbind(i, j)]
    val <- list(a_raw = ap_fast(v0, lab) / br, b_rowz = ap_fast(pair_from_rows(Z), lab) / br, c_rowrank = ap_fast(pair_from_rows(Rk), lab) / br,
                d_hubcontrolled = ap_fast(SH[[m]][cbind(i, j)], lab) / br, e_excl_top5 = ap_fast(v0[keep_e], lab[keep_e]) / br_e)
    vari[[length(vari) + 1L]] <- data.frame(dataset = ds, truth = tr, method = m, variant = names(val), ratio = unlist(val), stringsAsFactors = FALSE)
    ## ---- 3. head of the ranking ------------------------------------------------------------------------------------------------------
    o <- order(v0, decreasing = TRUE, method = "radix");
    hprec[[length(hprec) + 1L]] <- data.frame(dataset = ds, truth = tr, method = m, k = KS, precision = vapply(KS, function(k) mean(lab[o[1:k]]), 0), enrichment = vapply(KS, function(k) mean(lab[o[1:k]]) / br, 0), stringsAsFactors = FALSE)
    tp <- o[1:TOP]; ti <- ifelse(isTF[i[tp]], i[tp], j[tp]); tj <- ifelse(isTF[i[tp]] & isTF[j[tp]], j[tp], NA_integer_)
    hubq <- as.integer(tfs[order(-K$q[tfs])][1:5])
    hshare[[length(hshare) + 1L]] <- data.frame(dataset = ds, truth = tr, method = m,
      share_top5_by_targets = mean(i[tp] %in% top5 | j[tp] %in% top5), universe_share_top5_by_targets = mean(i %in% top5 | j %in% top5),
      share_top5_by_stationary = mean(i[tp] %in% hubq | j[tp] %in% hubq), universe_share_top5_by_stationary = mean(i %in% hubq | j %in% hubq),
      share_tf_tf_pairs = mean(isTF[i[tp]] & isTF[j[tp]]), universe_share_tf_tf_pairs = mean(isTF[i] & isTF[j]),
      n_distinct_tfs_in_top = length(unique(c(i[tp][isTF[i[tp]]], j[tp][isTF[j[tp]]]))), max_single_tf_share = max(table(c(i[tp][isTF[i[tp]]], j[tp][isTF[j[tp]]]))) / TOP, stringsAsFactors = FALSE)
    if (m %in% c("CLR", "aCLR", "tcaCLR", "tcaCLR2")) assign(paste0("top_", m), tp)
    assign(paste0("v_", m), v0)
  }
  ## new-vs-CLR pairs and indirect (two-hop) test; truth graph = undirected graph of the universe's positive pairs
  Adj <- Matrix::sparseMatrix(i = c(i[lab == 1], j[lab == 1]), j = c(j[lab == 1], i[lab == 1]), x = 1, dims = c(G, G)); A2 <- (Adj %*% Adj) > 0
  two <- as.logical(A2[cbind(i, j)]); nontrue <- lab == 0
  say(sprintf("two-hop share among all non-true universe pairs: %.4f", mean(two[nontrue])))
  describe <- function(idx) c(n = length(idx), frac_true = mean(lab[idx]), frac_nontrue_twohop = if (any(nontrue[idx])) mean(two[idx][nontrue[idx]]) else NA_real_, frac_of_all_true_or_twohop = mean(lab[idx] == 1 | two[idx]))
  for (m in c("aCLR", "tcaCLR", "tcaCLR2")) { tm <- get(paste0("top_", m)); tc <- top_CLR
    for (set in c("method_only", "clr_only", "shared")) { idx <- switch(set, method_only = setdiff(tm, tc), clr_only = setdiff(tc, tm), shared = intersect(tm, tc))
      hnew[[length(hnew) + 1L]] <- data.frame(dataset = ds, truth = tr, method = m, set = set, as.list(describe(idx)), universe_nontrue_twohop = mean(two[nontrue]), stringsAsFactors = FALSE) } }
  hnew[[length(hnew) + 1L]] <- data.frame(dataset = ds, truth = tr, method = "CLR", set = "top_all", as.list(describe(top_CLR)), universe_nontrue_twohop = mean(two[nontrue]), stringsAsFactors = FALSE)
  ## ---- 4. hybrid (rank average on the universe pairs, equal weights, no tuning) ----------------------------------------------------------------------
  rk <- function(v) rank(v) / length(v)
  for (m in c("tcaCLR", "tcaCLR2", "aCLR")) { hv <- (rk(v_CLR) + rk(get(paste0("v_", m)))) / 2
    hyb[[length(hyb) + 1L]] <- data.frame(dataset = ds, truth = tr, combo = paste0("CLR+", m), ratio = ap_fast(hv, lab) / br, ratio_CLR = ap_fast(v_CLR, lab) / br, ratio_method = ap_fast(get(paste0("v_", m)), lab) / br,
      prec_top1000 = mean(lab[order(hv, decreasing = TRUE, method = "radix")[1:TOP]]), stringsAsFactors = FALSE) }
}
summ <- do.call(rbind, summ); vari <- do.call(rbind, vari); hprec <- do.call(rbind, hprec); hshare <- do.call(rbind, hshare); hnew <- do.call(rbind, hnew); hyb <- do.call(rbind, hyb)
W(summ, "summary_size_class_%s.csv"); W(vari, "variants_%s.csv"); W(hprec, "head_precision_%s.csv"); W(hshare, "head_hub_share_%s.csv"); W(hnew, "head_new_vs_clr_%s.csv"); W(hyb, "hybrid_%s.csv")
say("done")
