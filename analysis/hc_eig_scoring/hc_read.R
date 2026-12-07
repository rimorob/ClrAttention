#!/usr/bin/env Rscript
# Descriptive read-outs of the hc_eig_scoring study (plan section 4); reads cache/scores_<ds>.rds written by hc_run.R and the truths. No test, no selection, all TFs / regulons treated alike.
#   Rscript analysis/hc_eig_scoring/hc_read.R --ds m3d|ecomac [--genes 0] [--tag ""] [--out results/hc_eig_scoring]
suppressPackageStartupMessages(source("analysis/hc_eig_scoring/hc_lib.R")); source("analysis/direct_edge_diag/lib.R")   # tf_rows (per-TF AUROC / AP, TF excluded)
O <- gl_options(commandArgs(TRUE), list(ds = "", genes = 0L, tag = "", out = HCE$out)); ds <- O$ds; stopifnot(ds %in% c("m3d", "ecomac")); smoke <- O$genes > 0L
say <- gl_say(file.path(O$out, sprintf("read_%s%s.log", ds, O$tag))); say("options: ", paste(names(O), unlist(O), sep = "=", collapse = " ")); T0 <- Sys.time()
fn <- function(x) file.path(O$out, sprintf("%s_%s%s.csv", x, ds, O$tag)); W <- function(x, f) utils::write.csv(x, fn(f), row.names = FALSE)
D <- hc_data(ds, O$genes, FALSE); G <- D$G; genes <- D$genes; U <- D$U; K <- readRDS(file.path(O$out, "cache", sprintf("scores_%s%s.rds", ds, O$tag))); stopifnot(K$G == G)
ARMS <- c("LOCAL", "V2", "FLAT50", "HCU", "HCL", "EIG"); PG <- utils::read.csv(fn("per_gene"), stringsAsFactors = FALSE)
b1921 <- match("b1921", genes)

## ---- regulon sets (real RegulonDB regulons / complexes of the existing truth builders; synthetic sets in smoke) -------------------------------------------
if (!smoke) {
  to_bn <- make_bnumber_mapper("analysis/ecoli_k12_genes.tsv"); rtab <- build_regulon_table("data/RegulonDBExtract", to_bn); operon_of <- build_operon_map("data/RegulonDBExtract", to_bn)
  REG <- list(SC = make_regulons(rtab, genes, conf_keep = c("C", "S")), all = make_regulons(rtab, genes, conf_keep = c("C", "S", "W", "?")))
  cxm <- build_truths_ecoli(ds, genes, NULL, only = "complexes")$bench$complexes$reg
} else {
  set.seed(5L); operon_of <- stats::setNames(character(0), character(0))
  mk <- function() { s <- lapply(1:60, function(k) sort(sample(G, sample(5:60, 1L)))); names(s) <- paste0("TF:syn", 1:60); list(members = s, class = stats::setNames(rep("TF", 60), names(s))) }
  REG <- list(SC = mk(), all = mk()); cxm <- list(members = lapply(1:30, function(k) sort(sample(G, sample(3:12, 1L)))))
}
co_cx <- comember_matrix(cxm, G); CO <- lapply(REG, function(r) comember_matrix(r, G) | co_cx)        # a pair sharing ANOTHER regulon or a complex is not a negative
say("regulons >= 5 genes: ", paste(names(REG), vapply(REG, function(r) length(r$members), 0L), collapse = ", "), "; complexes ", length(cxm$members))
bins <- function(n) cut(n, c(4, 9, 29, 99, Inf), labels = c("5-9", "10-29", "30-99", "100+"))

## ---- weighted AP (equals ap_fast when all weights are 1; same tie convention) -------------------------------------------------------------------------
wap_prep <- function(v, y) { o <- order(v, decreasing = TRUE, method = "radix"); s <- v[o]; list(o = o, last = c(s[-1L] != s[-length(s)], TRUE), y = y) }
wap <- function(pp, w) { w <- w[pp$o]; yy <- pp$y[pp$o]; cw <- cumsum(w); cp <- cumsum(w * yy); k <- cw[pp$last]; tp <- cp[pp$last]; ok <- k > 0
  ap <- sum((diff(c(0, tp)) * tp / k)[ok]) / sum(w * yy); ap / (sum(w * yy) / sum(w)) }

## ---- per-arm pass --------------------------------------------------------------------------------------------------------------------------------------
tfset <- U_all_tfs <- D$edge$all$tfs; isTFall <- logical(G); isTFall[U_all_tfs] <- TRUE
REGAP <- list(); PERTF <- list(); EDGEV <- list(); POOL <- list(); FLIZ <- list()
for (a in ARMS) { t1 <- Sys.time(); v <- K$VEC[[a]]; S <- wl_unpack(v, D)
  for (lv in names(REG)) { r <- regulon_ap_table(S, REG[[lv]], CO[[lv]], operon_of, genes, min_pos = 1L); r$arm <- a; r$level <- lv; r$ap_over_base <- r$ap / r$base_rate; REGAP[[paste(a, lv)]] <- r }
  for (nm in names(D$edge)) { u <- D$edge[[nm]]; EDGEV[[paste(a, nm)]] <- S[cbind(u$i, u$j)]; pt <- tf_rows(S, u, G); pt$arm <- a; pt$truth <- nm; pt$tf <- genes[pt$tf_idx]; PERTF[[paste(a, nm)]] <- pt
    o <- order(EDGEV[[paste(a, nm)]], decreasing = TRUE, method = "radix")[1:100]; isTF <- logical(G); isTF[u$tfs] <- TRUE
    tfm <- c(u$i[o][isTF[u$i[o]]], u$j[o][isTF[u$j[o]]])
    FLIZ[[paste(a, nm)]] <- data.frame(dataset = ds, truth = nm, arm = a, fliz_share_top100 = mean(u$i[o] == b1921 | u$j[o] == b1921), n_distinct_tfs_top100 = length(unique(tfm)), max_tf_share_top100 = max(table(tfm)) / 100, precision_top100 = mean(u$label[o])) }
  for (nm in names(D$pooled)) { tr <- D$pooled[[nm]]; s <- v[tr$pidx]; tfp <- isTFall[tr$i] | isTFall[tr$j]
    POOL[[paste(a, nm)]] <- data.frame(dataset = ds, truth = nm, arm = a, group = c("all pairs", "pair involves a TF", "pair involves no TF"), n_pairs = c(length(s), sum(tfp), sum(!tfp)), n_pos = c(sum(tr$label), sum(tr$label[tfp]), sum(tr$label[!tfp])),
      aupr_over_base = c(ap_fast(s, tr$label) / mean(tr$label), ap_fast(s[tfp], tr$label[tfp]) / mean(tr$label[tfp]), ap_fast(s[!tfp], tr$label[!tfp]) / mean(tr$label[!tfp]))) }
  rm(S); invisible(gc(verbose = FALSE)); say(sprintf("arm %s read: %.0f s", a, as.numeric(difftime(Sys.time(), t1, units = "secs")))) }

## ---- 1. per-regulon -----------------------------------------------------------------------------------------------------------------------------------------
RA <- do.call(rbind, REGAP); rownames(RA) <- NULL; RA$size_bin <- as.character(bins(RA$size)); W(RA, "regulon_ap_long")
fl <- RA$regulon[grepl("fliz", RA$regulon, ignore.case = TRUE)]
paired <- list()
for (lv in names(REG)) { loc <- RA[RA$level == lv & RA$arm == "LOCAL", ]
  for (a in setdiff(ARMS, "LOCAL")) { x <- RA[RA$level == lv & RA$arm == a, ]; x <- x[match(loc$regulon, x$regulon), ]
    ok <- is.finite(x$ap) & is.finite(loc$ap) & loc$ap > 0; rat <- x$ap / loc$ap
    for (b in c("5-9", "10-29", "30-99", "100+", "30 or more", "all")) { sel <- ok & (b == "all" | (b == "30 or more" & loc$size >= 30) | loc$size_bin == b)
      paired[[length(paired) + 1L]] <- data.frame(dataset = ds, level = lv, arm = a, size_bin = b, n_regulons = sum(sel), median_ratio_vs_LOCAL = if (any(sel)) stats::median(rat[sel]) else NA, mean_log2_ratio = if (any(sel)) mean(log2(rat[sel])) else NA,
        wins = sum(rat[sel] > 1), losses = sum(rat[sel] < 1), ties = sum(rat[sel] == 1)) } } }
paired <- do.call(rbind, paired); W(paired, "regulon_paired_vs_LOCAL")
binstat <- do.call(rbind, lapply(names(REG), function(lv) { x <- RA[RA$level == lv & RA$arm == "LOCAL", ]; data.frame(dataset = ds, level = lv, size_bin = levels(bins(5)), n_regulons = as.integer(table(factor(x$size_bin, levels = levels(bins(5)))))) })); W(binstat, "regulon_bins")
say("per-regulon tables written; FliZ regulon rows: ", paste(fl, collapse = ", "))

## ---- 2. TF influence ----------------------------------------------------------------------------------------------------------------------------------------
LOTO <- list(); LOTOR <- list(); BOOT <- list(); TERT <- list(); PT <- list(); FZ <- do.call(rbind, FLIZ)
for (nm in names(D$edge)) { u <- D$edge[[nm]]; tfs <- u$tfs; isTF <- logical(G); isTF[tfs] <- TRUE; own <- ifelse(isTF[u$i], u$i, u$j); ownpos <- match(own, tfs); y <- u$label
  PP <- lapply(ARMS, function(a) wap_prep(EDGEV[[paste(a, nm)]], y)); names(PP) <- ARMS; one <- rep(1, length(y))
  full <- vapply(ARMS, function(a) wap(PP[[a]], one), 0); chk <- max(abs(full - vapply(ARMS, function(a) ap_fast(EDGEV[[paste(a, nm)]], y) / mean(y), 0))); say(sprintf("%s: weighted AP equals ap_fast/base (max abs diff %.3g)", nm, chk)); stopifnot(chk < 1e-9)
  ## leave one TF out (every TF of the universe; a block = the pairs owned by that TF)
  lo <- vapply(ARMS, function(a) vapply(seq_along(tfs), function(b) wap(PP[[a]], as.numeric(ownpos != b)), 0), numeric(length(tfs))); colnames(lo) <- ARMS
  for (a in ARMS) { x <- lo[, a]; dd <- x - full[a]; LOTO[[paste(nm, a)]] <- data.frame(dataset = ds, truth = nm, arm = a, full = full[a], n_tfs = length(tfs), loto_min = min(x), loto_q25 = unname(quantile(x, .25)), loto_median = stats::median(x), loto_q75 = unname(quantile(x, .75)), loto_max = max(x),
      tf_whose_removal_lowers_most = genes[tfs[which.min(dd)]], lowest_change = min(dd), tf_whose_removal_raises_most = genes[tfs[which.max(dd)]], highest_change = max(dd)) }
  r_loto <- lo / lo[, "LOCAL"]; rr <- do.call(rbind, lapply(setdiff(ARMS, "LOCAL"), function(a) data.frame(dataset = ds, truth = nm, arm = a, ratio_full = full[a] / full["LOCAL"], ratio_loto_min = min(r_loto[, a]), ratio_loto_median = stats::median(r_loto[, a]), ratio_loto_max = max(r_loto[, a]),
      share_loto_ratio_gt_1 = mean(r_loto[, a] > 1)))); LOTOR[[nm]] <- rr
  ## TF-block bootstrap of the arm / LOCAL ratio (1000 resamples, seed 1; the same resamples for every arm)
  set.seed(HCE$boot_seed); R <- vapply(seq_len(HCE$boot), function(b) { cnt <- tabulate(sample.int(length(tfs), replace = TRUE), length(tfs)); w <- cnt[ownpos]; vapply(ARMS, function(a) wap(PP[[a]], w), 0) }, numeric(length(ARMS))); rownames(R) <- ARMS
  for (a in setdiff(ARMS, "LOCAL")) { q <- R[a, ] / R["LOCAL", ]; BOOT[[paste(nm, a)]] <- data.frame(dataset = ds, truth = nm, arm = a, resamples = HCE$boot, ratio_point = full[a] / full["LOCAL"], ratio_boot_median = stats::median(q), ratio_boot_q025 = unname(quantile(q, .025)), ratio_boot_q975 = unname(quantile(q, .975)), share_ratio_gt_1 = mean(q > 1)) }
  ## per-TF paired AP against LOCAL (TFs with >= 5 targets, as tf_rows)
  pt <- do.call(rbind, PERTF[paste(ARMS, nm)]); loc <- pt[pt$arm == "LOCAL", ]
  for (a in setdiff(ARMS, "LOCAL")) { x <- pt[pt$arm == a, ]; x <- x[match(loc$tf_idx, x$tf_idx), ]; ok <- loc$ap > 0; rat <- x$ap / loc$ap
    PT[[paste(nm, a)]] <- data.frame(dataset = ds, truth = nm, arm = a, n_tfs = nrow(loc), n_tfs_ratio_defined = sum(ok), median_ap_ratio_vs_LOCAL = stats::median(rat[ok]), wins = sum(x$ap > loc$ap), losses = sum(x$ap < loc$ap), ties = sum(x$ap == loc$ap),
      median_auroc = stats::median(x$auroc), median_auroc_LOCAL = stats::median(loc$auroc)) }
  ## tertiles of the TF row's V2 effective partners
  ev <- PG$V2_eff[tfs]; fin <- is.finite(ev); cut3 <- stats::quantile(ev[fin], c(1 / 3, 2 / 3)); grp <- ifelse(!fin, NA, ifelse(ev <= cut3[1], 1L, ifelse(ev <= cut3[2], 2L, 3L)))
  for (g in 1:3) { w <- as.numeric(!is.na(grp[ownpos]) & grp[ownpos] == g); w[is.na(w)] <- 0; base <- sum(w * y) / sum(w)
    for (a in ARMS) TERT[[paste(nm, g, a)]] <- data.frame(dataset = ds, truth = nm, tertile = g, v2_eff_lo = if (g == 1) min(ev[fin]) else cut3[g - 1], v2_eff_hi = if (g == 3) max(ev[fin]) else cut3[g], n_tfs = sum(grp == g, na.rm = TRUE), n_pairs = sum(w), n_pos = sum(w * y), arm = a, aupr_over_base = wap(PP[[a]], w)) } }
W(do.call(rbind, LOTO), "tf_loto"); W(do.call(rbind, LOTOR), "tf_loto_ratio"); W(do.call(rbind, BOOT), "tf_bootstrap"); W(do.call(rbind, PT), "tf_per_tf_paired"); W(do.call(rbind, TERT), "tf_tertiles"); W(FZ, "tf_fliz_share"); W(do.call(rbind, POOL), "pooled_split_tf")
W(do.call(rbind, PERTF), "per_tf_ap")
say(sprintf("done: %.0f s, peak RSS %.2f GB", as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb()))
