#!/usr/bin/env Rscript
# DIAGNOSTIC (descriptive, exploratory): detail of the head of the pooled direct-edge ranking. (i) share of the pooled AP (sum over positives of precision at their rank / n positives) earned
# in rank bands; (ii) composition of the top 100 / top 1000 by TF; (iii) precision of top-1000 pairs split by whether they involve one of the 5 TFs with the highest stationary mass
# (among TFs) and by the stationary mass of the pair's non-TF gene; (iv) the 30 top pairs of CLR, tcaCLR and tcaCLR2 (M3D / EcoMAC, strong-evidence truth) with names, labels, two-hop flag.
#   nice -n 19 Rscript analysis/direct_edge_diag/04_head_detail.R --matrix m3d|ecomac
source("analysis/direct_edge_diag/lib.R")
O <- tsb_args(list(matrix = "", out = "results/direct_edge_diag")); ds <- O$matrix; stopifnot(ds %in% c("m3d", "ecomac"))
K <- load_cache(ds, O$out); G <- K$G; genes <- K$genes; S <- K$S; q <- K$q
W <- function(x, f) utils::write.csv(x, file.path(O$out, sprintf(f, ds)), row.names = FALSE)
band <- list(`1-100` = c(1, 100), `101-1000` = c(101, 1000), `1001-5000` = c(1001, 5000), `5001-50000` = c(5001, 50000), `>50000` = c(50001, Inf))
bandrows <- list(); comp <- list(); split <- list(); toplist <- list()
for (tr in names(K$U)) { u <- K$U[[tr]]; i <- u$i; j <- u$j; lab <- u$label; n <- length(lab); npos <- sum(lab); isTF <- logical(G); isTF[u$tfs] <- TRUE
  Adj <- Matrix::sparseMatrix(i = c(i[lab == 1], j[lab == 1]), j = c(j[lab == 1], i[lab == 1]), x = 1, dims = c(G, G)); two <- as.logical(((Adj %*% Adj) > 0)[cbind(i, j)])
  hubq <- as.integer(u$tfs[order(-q[u$tfs])][1:5]); qrank <- rank(-q)
  for (m in c("CLR", "aCLR", "tcaCLR", "tcaCLR2", "GENIE3")) { v <- S[[m]][cbind(i, j)]; o <- order(v, decreasing = TRUE, method = "radix"); l <- lab[o]; prec <- cumsum(l) / seq_len(n)
    contrib <- l * prec / npos                                                                   # tie blocks ignored here (no ties in the head); sum differs from AP only by ties
    for (b in names(band)) { r <- band[[b]]; ix <- r[1]:min(r[2], n); bandrows[[length(bandrows) + 1L]] <- data.frame(dataset = ds, truth = tr, method = m, band = b, n_pos_in_band = sum(l[ix]), ap_contribution = sum(contrib[ix]), stringsAsFactors = FALSE) }
    for (k in c(100L, 1000L)) { tp <- o[1:k]; tf1 <- ifelse(isTF[i[tp]], i[tp], j[tp]); tb <- sort(table(tf1), decreasing = TRUE)
      comp[[length(comp) + 1L]] <- data.frame(dataset = ds, truth = tr, method = m, k = k, n_distinct_tf_first = length(tb), top_tf = genes[as.integer(names(tb)[1])], top_tf_pairs = as.integer(tb[1]),
        top3_tf_pairs = sum(tb[1:3]), top_tf_n_truth_targets = length(unique(u$targets[[names(tb)[1]]])), stringsAsFactors = FALSE) }
    tp <- o[1:1000]; hh <- i[tp] %in% hubq | j[tp] %in% hubq; other <- ifelse(isTF[i[tp]], j[tp], i[tp]); qh <- qrank[other] <= G * 0.05      # non-TF member (or j) among the 5% genes with the largest stationary mass
    split[[length(split) + 1L]] <- data.frame(dataset = ds, truth = tr, method = m, n_with_top5_q_tf = sum(hh), precision_with = if (any(hh)) mean(lab[tp][hh]) else NA, precision_without = mean(lab[tp][!hh]),
      n_other_gene_in_top5pct_q = sum(qh), precision_other_top_q = if (any(qh)) mean(lab[tp][qh]) else NA, precision_other_rest = mean(lab[tp][!qh]), universe_share_other_top_q = mean(qrank[ifelse(isTF[i], j, i)] <= G * 0.05), stringsAsFactors = FALSE)
    if (tr == "SC" && m %in% c("CLR", "tcaCLR", "tcaCLR2")) { tp <- o[1:30]; tf1 <- ifelse(isTF[i[tp]], i[tp], j[tp]); g1 <- ifelse(isTF[i[tp]], j[tp], i[tp])
      toplist[[length(toplist) + 1L]] <- data.frame(dataset = ds, method = m, rank = 1:30, tf = genes[tf1], other = genes[g1], true_edge = lab[tp], two_hop = two[tp], tf_n_targets = vapply(tf1, function(t) length(unique(u$targets[[as.character(t)]])), 0L),
        q_rank_other = qrank[g1], stringsAsFactors = FALSE) } } }
bandrows <- do.call(rbind, bandrows); comp <- do.call(rbind, comp); split <- do.call(rbind, split); toplist <- do.call(rbind, toplist)
W(bandrows, "head_ap_bands_%s.csv"); W(comp, "head_tf_composition_%s.csv"); W(split, "head_hubq_split_%s.csv"); W(toplist, "head_top30_%s.csv")
options(width = 250, digits = 3); print(reshape(bandrows[bandrows$truth == "SC", c("method", "band", "ap_contribution")], idvar = "method", timevar = "band", direction = "wide"), row.names = FALSE)
print(comp[comp$truth == "SC", -(1:2)], row.names = FALSE); print(split[split$truth == "SC", -(1:2)], row.names = FALSE)
