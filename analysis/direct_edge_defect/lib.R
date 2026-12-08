# Shared helpers of docs/plans/direct_edge_defect_diagnostics_plan.md (EXPLORATORY, DESCRIPTIVE; spent E. coli truths; no test dataset, no B. subtilis). Source from the repo root.
# Reused unchanged: analysis/hc_eig_scoring/hc_lib.R (-> global_temp_ladder/gt_lib.R V2 operator, width_ladder/wl_lib.R, grid_lib.R gl_walk / gl_zmat), analysis/direct_edge_diag/lib.R
# (cache loader, orig_ratio, tf_rows), analysis/regulons.R (regulon table, operon map). wap_prep / wap are copied from analysis/hc_eig_scoring/hc_read.R (that file is a script, not a library).
suppressPackageStartupMessages(source("analysis/hc_eig_scoring/hc_lib.R")); source("analysis/direct_edge_diag/lib.R"); source("analysis/regulons.R")
DD <- list(out = "results/direct_edge_defect", boot = 1000L, boot_seed = 1L,
           gate = list(m3d = c(CLR = 6.752, tcaCLR = 5.840), ecomac = c(CLR = 5.168, tcaCLR = 5.558)))   # lead's gate values, strong/confirmed truth, 3 decimals
dd_say <- function(f) { dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE); function(...) { m <- paste0(format(Sys.time(), "[%H:%M:%S] "), ...); cat(m, "\n", sep = ""); cat(m, "\n", sep = "", file = f, append = TRUE) } }
dd_args <- function(defaults) { a <- commandArgs(TRUE); o <- defaults; k <- 1L; while (k <= length(a)) { nm <- sub("^--", "", a[k]); o[[nm]] <- if (is.integer(defaults[[nm]])) as.integer(a[k + 1L]) else a[k + 1L]; k <- k + 2L }; o }
## weighted AP over the positive rate (equals ap_fast / base rate when all weights are 1; same tie convention)
wap_prep <- function(v, y) { o <- order(v, decreasing = TRUE, method = "radix"); s <- v[o]; list(o = o, last = c(s[-1L] != s[-length(s)], TRUE), y = y) }
wap <- function(pp, w) { w <- w[pp$o]; yy <- pp$y[pp$o]; cw <- cumsum(w); cp <- cumsum(w * yy); k <- cw[pp$last]; tp <- cp[pp$last]; ok <- k > 0
  ap <- sum((diff(c(0, tp)) * tp / k)[ok]) / sum(w * yy); ap / (sum(w * yy) / sum(w)) }
## same-operon pairs of the edge universe (operon map of the co-membership truth: build_operon_map on RegulonDBExtract, comembership_pairs rule: both genes mapped and the same operon id)
dd_same_operon <- function(genes, i, j) { to_bn <- make_bnumber_mapper("analysis/ecoli_k12_genes.tsv"); op <- build_operon_map("data/RegulonDBExtract", to_bn)
  oi <- op[genes[i]]; oj <- op[genes[j]]; !is.na(oi) & !is.na(oj) & oi == oj }
## TF-block bootstrap + leave-one-TF-out of arms (list of score vectors on the universe pairs) for one truth u; w0 = base pair weights (1, or 0 for pairs dropped neutrally).
## A block = the pairs owned by one TF (the TF end of the pair; for a TF-TF pair the first index, as hc_read.R). The same resamples are used for every arm and for every w0.
dd_blocks <- function(u, arms, w0, nboot = DD$boot, seed = DD$boot_seed) {
  G <- max(u$i, u$j); tfs <- u$tfs; isTF <- logical(G); isTF[tfs] <- TRUE; own <- ifelse(isTF[u$i], u$i, u$j); ownpos <- match(own, tfs); y <- u$label
  PP <- lapply(arms, function(v) wap_prep(v, y)); nm <- names(arms)
  full <- vapply(PP, function(p) wap(p, w0), 0)
  lo <- vapply(PP, function(p) vapply(seq_along(tfs), function(b) wap(p, w0 * as.numeric(ownpos != b)), 0), numeric(length(tfs))); colnames(lo) <- nm
  set.seed(seed); R <- vapply(seq_len(nboot), function(b) { cnt <- tabulate(sample.int(length(tfs), replace = TRUE), length(tfs)); w <- cnt[ownpos] * w0; vapply(PP, function(p) wap(p, w), 0) }, numeric(length(arms)))
  rownames(R) <- nm; list(full = full, loto = lo, boot = R, n_tfs = length(tfs), n_pairs = sum(w0 > 0), n_pos = sum(w0 * y), tfs = tfs) }
dd_ratio_rows <- function(B, num, den, meta) {
  q <- B$boot[num, ] / B$boot[den, ]; r <- B$loto[, num] / B$loto[, den]; qq <- stats::quantile(q, c(.025, .5, .975)); rr <- stats::quantile(r, c(.05, .5, .95))
  data.frame(meta, ratio = paste(num, "/", den), point = B$full[[num]] / B$full[[den]], boot_median = qq[[2]], boot_q025 = qq[[1]], boot_q975 = qq[[3]], boot_share_below_1 = mean(q < 1), boot_resamples = length(q),
             loto_min = min(r), loto_q05 = rr[[1]], loto_median = rr[[2]], loto_q95 = rr[[3]], loto_max = max(r), loto_share_below_1 = mean(r < 1), n_loto = length(r), stringsAsFactors = FALSE) }
