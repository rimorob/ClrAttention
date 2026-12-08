#!/usr/bin/env Rscript
# Read-outs of the symmetrised-log arm (plan sections 2-4): TF-block bootstrap of TF-to-gene AUPR/base ratios (with and without same-operon TF-target pairs), FliZ share and distinct TFs of the top 100
# TF edges, per-regulon AP paired against LOCAL and CLR by size bin. Reads cache/scores_<ds>.rds of sl_run.R. Parallel (parallel::mclapply over resamples and over arm x level x regulon-chunk tasks).
#   Rscript analysis/symlog_arm/sl_read.R --ds m3d|ecomac [--threads 24] [--genes 0] [--tag ""] [--out results/symlog_arm]
suppressPackageStartupMessages(source("analysis/direct_edge_defect/lib.R")); library(parallel)
O <- gl_options(commandArgs(TRUE), list(ds = "", threads = 24L, genes = 0L, tag = "", out = "results/symlog_arm")); ds <- O$ds; stopifnot(ds %in% c("m3d", "ecomac")); smoke <- O$genes > 0L; NC <- O$threads
say <- gl_say(file.path(O$out, sprintf("read_%s%s.log", ds, O$tag))); say("options: ", paste(names(O), unlist(O), sep = "=", collapse = " ")); T0 <- Sys.time()
fn <- function(x) file.path(O$out, sprintf("%s_%s%s.csv", x, ds, O$tag)); W <- function(x, f) utils::write.csv(x, fn(f), row.names = FALSE)
D <- hc_data(ds, O$genes, FALSE); G <- D$G; genes <- D$genes; U <- D$U; K <- readRDS(file.path(O$out, "cache", sprintf("scores_%s%s.rds", ds, O$tag))); stopifnot(K$G == G)
ARMS <- c("CLR", "LOCAL", "SYMLOG"); b1921 <- match("b1921", genes)
pm <- function(X, FUN, pre = FALSE) { r <- mclapply(X, FUN, mc.cores = NC, mc.preschedule = pre); bad <- vapply(r, function(z) inherits(z, "try-error"), NA); if (any(bad)) stop("worker failed: ", r[bad][[1]]); r }

## ---- TF-to-gene: bootstrap of ratios, with and without same-operon TF-target pairs ---------------------------------------------------------------------
AV <- list(); RR <- list(); FLIZ <- list()
for (nm in names(D$edge)) { u <- D$edge[[nm]]; y <- u$label; tfs <- u$tfs; isTF <- logical(G); isTF[tfs] <- TRUE; own <- ifelse(isTF[u$i], u$i, u$j); ownpos <- match(own, tfs)
  ev <- lapply(ARMS, function(a) { S <- wl_unpack(K$VEC[[a]], D); S[cbind(u$i, u$j)] }); names(ev) <- ARMS; PP <- lapply(ev, wap_prep, y = y)
  same <- dd_same_operon(genes, u$i, u$j); W0 <- list(main = rep(1, length(y)), same_operon_dropped = as.numeric(!same))
  say(sprintf("%s: %d TFs, %d universe pairs, %d positives; same-operon TF-target pairs dropped in the sensitivity: %d (%d positive)", nm, length(tfs), length(y), sum(y), sum(same), sum(same & y == 1)))
  set.seed(1L); CNT <- lapply(seq_len(1000L), function(b) tabulate(sample.int(length(tfs), replace = TRUE), length(tfs)))        # the stream of dd_blocks (seed 1, 1000 resamples)
  for (vr in names(W0)) { w0 <- W0[[vr]]; t1 <- Sys.time()
    full <- vapply(PP, function(p) wap(p, w0), 0); if (vr == "main") stopifnot(max(abs(full - vapply(ev, function(v) ap_fast(v, y) / mean(y), 0))) < 1e-9)
    R <- do.call(cbind, pm(CNT, function(cnt) { w <- cnt[ownpos] * w0; vapply(PP, function(p) wap(p, w), 0) }, pre = TRUE)); rownames(R) <- ARMS
    AV[[length(AV) + 1L]] <- data.frame(dataset = ds, truth = nm, variant = vr, arm = ARMS, aupr_over_base = unname(full), n_tfs = length(tfs), n_pairs = sum(w0 > 0), n_pos = sum(w0 * y), stringsAsFactors = FALSE)
    for (cp in list(c("SYMLOG", "LOCAL"), c("SYMLOG", "CLR"), c("LOCAL", "CLR"))) { q <- R[cp[1], ] / R[cp[2], ]; qq <- stats::quantile(q, c(.025, .5, .975))
      RR[[length(RR) + 1L]] <- data.frame(dataset = ds, truth = nm, variant = vr, ratio = paste(cp[1], "/", cp[2]), point = full[[cp[1]]] / full[[cp[2]]], boot_median = qq[[2]], boot_q025 = qq[[1]], boot_q975 = qq[[3]],
        boot_share_above_1 = mean(q > 1), boot_resamples = length(q), stringsAsFactors = FALSE) }
    say(sprintf("  %s %s: %s (%.0f s)", nm, vr, paste(sprintf("%s %.3f", ARMS, full), collapse = ", "), as.numeric(difftime(Sys.time(), t1, units = "secs")))) }
  for (a in ARMS) { o <- order(ev[[a]], decreasing = TRUE, method = "radix")[1:100]; tfm <- c(u$i[o][isTF[u$i[o]]], u$j[o][isTF[u$j[o]]])
    FLIZ[[paste(nm, a)]] <- data.frame(dataset = ds, truth = nm, arm = a, fliz_share_top100 = mean(u$i[o] == b1921 | u$j[o] == b1921), n_distinct_tfs_top100 = length(unique(tfm)), max_tf_share_top100 = max(table(tfm)) / 100, precision_top100 = mean(u$label[o])) } }
W(do.call(rbind, AV), "edge_arm_values"); W(do.call(rbind, RR), "edge_ratios"); W(do.call(rbind, FLIZ), "fliz_share")

## ---- per-regulon AP (as hc_read.R: regulons of at least 5 genes; a pair sharing ANOTHER regulon or a complex is not a negative; same-operon pairs dropped) ---------------------------------
if (!smoke) {
  to_bn <- make_bnumber_mapper("analysis/ecoli_k12_genes.tsv"); rtab <- build_regulon_table("data/RegulonDBExtract", to_bn); operon_of <- build_operon_map("data/RegulonDBExtract", to_bn)
  REG <- list(SC = make_regulons(rtab, genes, conf_keep = c("C", "S")), all = make_regulons(rtab, genes, conf_keep = c("C", "S", "W", "?")))
  cxm <- build_truths_ecoli(ds, genes, NULL, only = "complexes")$bench$complexes$reg
} else {
  set.seed(5L); operon_of <- stats::setNames(character(0), character(0))
  mk <- function() { s <- lapply(1:60, function(k) sort(sample(G, sample(5:60, 1L)))); names(s) <- paste0("TF:syn", 1:60); list(members = s, class = stats::setNames(rep("TF", 60), names(s))) }
  REG <- list(SC = mk(), all = mk()); cxm <- list(members = lapply(1:30, function(k) sort(sample(G, sample(3:12, 1L)))))
}
co_cx <- comember_matrix(cxm, G); CO <- lapply(REG, function(r) comember_matrix(r, G) | co_cx); bins <- function(n) cut(n, c(4, 9, 29, 99, Inf), labels = c("5-9", "10-29", "30-99", "100+"))
say("regulons >= 5 genes: ", paste(names(REG), vapply(REG, function(r) length(r$members), 0L), collapse = ", "), "; complexes ", length(cxm$members))
SM <- lapply(ARMS, function(a) wl_unpack(K$VEC[[a]], D)); names(SM) <- ARMS
tasks <- list(); for (a in ARMS) for (lv in names(REG)) { nr <- length(REG[[lv]]$members); ch <- split(seq_len(nr), rep_len(seq_len(min(12L, nr)), nr)); for (k in seq_along(ch)) tasks[[length(tasks) + 1L]] <- list(a = a, lv = lv, idx = ch[[k]]) }
res <- pm(tasks, function(tk) { r <- REG[[tk$lv]]; nmz <- names(r$members)[tk$idx]; sub <- list(members = r$members[tk$idx], class = r$class[nmz])
  x <- regulon_ap_table(SM[[tk$a]], sub, CO[[tk$lv]], operon_of, genes, min_pos = 1L); x$arm <- tk$a; x$level <- tk$lv; x })
RA <- do.call(rbind, res); rownames(RA) <- NULL; RA$ap_over_base <- RA$ap / RA$base_rate; RA$size_bin <- as.character(bins(RA$size)); RA$dataset <- ds; W(RA, "regulon_ap_long")
paired <- list()
for (lv in names(REG)) for (refa in c("LOCAL", "CLR")) { ref <- RA[RA$level == lv & RA$arm == refa, ]
  x <- RA[RA$level == lv & RA$arm == "SYMLOG", ]; x <- x[match(ref$regulon, x$regulon), ]; ok <- is.finite(x$ap) & is.finite(ref$ap) & ref$ap > 0; rat <- x$ap / ref$ap
  for (b in c("5-9", "10-29", "30-99", "100+", "all")) { sel <- ok & (b == "all" | ref$size_bin == b)
    paired[[length(paired) + 1L]] <- data.frame(dataset = ds, level = lv, arm = "SYMLOG", versus = refa, size_bin = b, n_regulons = sum(sel), median_ratio = if (any(sel)) stats::median(rat[sel]) else NA, wins = sum(rat[sel] > 1), losses = sum(rat[sel] < 1), ties = sum(rat[sel] == 1)) } }
W(do.call(rbind, paired), "regulon_paired")
say(sprintf("done: %.0f s, peak RSS %.2f GB", as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb()))
