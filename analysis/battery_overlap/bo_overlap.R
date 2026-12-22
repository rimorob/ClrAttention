#!/usr/bin/env Rscript
# Regulator overlap (docs/plans/heldout_battery_overlap_addendum.md). LABEL-FREE: target-set overlap of regulators (and member-set overlap of groups) in the SPENT truths
# (structure_<ds>.rds), in the Arabidopsis DAP-seq truth (results/arabidopsis_truth) and in CollecTRI (data/human_truth). No arm is scored and no expression value is read.
# RULES FIXED BEFORE ANY POWER NUMBER OR BOOTSTRAP WAS LOOKED AT (stated here and in the addendum):
#   similarity of two regulators = Jaccard index of their target sets (targets = the other end of the positive pairs the regulator owns in the evaluation universe);
#   effective N, design-effect form:  N_DE = N^2 / sum_ij J_ij  (J_ii = 1; = N / (1 + (N - 1) x mean off-diagonal Jaccard));
#   effective N, eigenvalue form:     N_PR = (sum lambda)^2 / sum lambda^2 of the N x N Jaccard matrix (participation ratio; = N^2 / sum_ij J_ij^2);
#   clusters (primary): average-linkage hierarchical clustering of 1 - J, cut so that two clusters merge only while their average Jaccard is at least 0.25;
#   sensitivity cuts: 0.10 and 0.50. Regulators with an empty target set are singletons. The same rules are applied to the groups of the co-membership axis (member sets).
#   Predicted ratio of standard errors, cluster bootstrap over regulator bootstrap: sqrt(N / N_eff).
suppressPackageStartupMessages(library(Matrix))
out <- "results/battery_overlap"; dir.create(out, showWarnings = FALSE, recursive = TRUE)
THR <- c(primary = 0.25, loose = 0.10, strict = 0.50)
jac <- function(sets, ngene) {            # sets: list of integer vectors; returns Jaccard matrix, diagonal 1 (empty sets: 1 on the diagonal, 0 elsewhere)
  n <- length(sets); M <- sparseMatrix(i = rep(seq_len(n), lengths(sets)), j = unlist(sets), x = 1, dims = c(n, ngene)); M@x[] <- 1
  I <- as.matrix(tcrossprod(M)); s <- diag(I); U <- outer(s, s, "+") - I; J <- ifelse(U > 0, I / U, 0); diag(J) <- 1; J }
stat_row <- function(label, axis, J, extra = NULL, sizes = NULL, ngene = NA) {
  n <- nrow(J); off <- J[upper.tri(J)]; md <- sum(J); ev <- eigen(J, symmetric = TRUE, only.values = TRUE)$values
  cl <- lapply(THR, function(t) { if (n < 2) return(seq_len(n)); cutree(hclust(as.dist(1 - J), "average"), h = 1 - t) })
  mx <- apply(J - diag(n), 1, max)
  # ADDED AFTER the raw numbers were seen (disclosed): chance-corrected design effect. Two random target sets of sizes s_i, s_j in a universe of g genes overlap by s_i s_j / g genes by chance,
  # so the raw Jaccard has a floor that grows with set size (dense truths look redundant). J*_ij = max(0, (J_ij - J0_ij) / (1 - J0_ij)), J0_ij = expected Jaccard of independent random sets.
  Jc <- J; if (!is.null(sizes) && is.finite(ngene)) { e <- outer(sizes, sizes) / ngene; J0 <- e / (outer(sizes, sizes, "+") - e); J0[is.nan(J0)] <- 0; Jc <- (J - J0) / (1 - J0); Jc[Jc < 0] <- 0; diag(Jc) <- 1 }
  r <- data.frame(truth = label, axis = axis, N = n, median_size = if (is.null(sizes)) NA else median(sizes), mean_pairwise_jaccard = mean(off), share_pairs_J_ge_0.10 = mean(off >= 0.10), share_pairs_J_ge_0.25 = mean(off >= 0.25),
    share_pairs_J_ge_0.50 = mean(off >= 0.5), share_with_partner_J_ge_0.25 = mean(mx >= 0.25), share_with_partner_J_ge_0.50 = mean(mx >= 0.50), median_max_jaccard_to_another = median(mx),
    N_design_effect = n^2 / md, N_design_effect_chance_corrected = n^2 / sum(Jc), mean_pairwise_jaccard_chance_corrected = mean(Jc[upper.tri(Jc)]), N_eigenvalue = sum(ev)^2 / sum(ev^2), N_cluster_J0.25 = max(cl$primary), N_cluster_size_weighted_J0.25 = n^2 / sum(table(cl$primary)^2), N_cluster_J0.10 = max(cl$loose), N_cluster_J0.50 = max(cl$strict))
  r$ratio_pred_design_effect <- sqrt(r$N / r$N_design_effect); r$ratio_pred_eigenvalue <- sqrt(r$N / r$N_eigenvalue); r$ratio_pred_design_effect_chance_corrected <- sqrt(r$N / r$N_design_effect_chance_corrected); r$ratio_pred_cluster_J0.25 <- sqrt(r$N / r$N_cluster_J0.25); r$ratio_pred_cluster_size_weighted <- sqrt(r$N / r$N_cluster_size_weighted_J0.25)
  if (!is.null(extra)) r <- cbind(r, extra); list(row = r, clusters = cl) }
rows <- list(); cl_out <- list()
## ---- spent truths ----------------------------------------------------------------------------------------------------------------------------
for (ds in c("yeast", "kemmeren", "m3d", "ecomac", "k562", "hepg2")) {
  f <- file.path(out, sprintf("structure_%s.rds", ds)); if (!file.exists(f)) next
  S <- readRDS(f); pos <- S$label == 1L; own <- S$tf_ids[S$ownpos]; partner <- ifelse(own == S$tf_pair_i, S$tf_pair_j, S$tf_pair_i)
  ng <- length(unique(c(S$tf_pair_i, S$tf_pair_j)))
  tg <- split(partner[pos], factor(S$ownpos[pos], levels = seq_len(S$n_tf))); tg <- lapply(tg, function(z) sort(unique(as.integer(z))))
  a <- stat_row(ds, "regulators (TF-to-gene axis)", jac(tg, S$G), sizes = lengths(tg), ngene = ng); b <- stat_row(ds, "groups (co-membership axis)", jac(S$groups, S$G), sizes = lengths(S$groups), ngene = length(unique(unlist(S$groups))))
  rows[[length(rows) + 1]] <- a$row; rows[[length(rows) + 1]] <- b$row; cl_out[[ds]] <- list(tf = a$clusters, co = b$clusters, n_tf = S$n_tf, K = length(S$groups))
}
## ---- Arabidopsis (proposed truth rule and its pre-declared sensitivity rule), families from the chosen experiments --------------------------------------
ex <- read.csv("results/arabidopsis_truth/experiments.csv"); ex <- ex[ex$chosen == "True", ]; fam <- setNames(ex$family, ex$agi)
for (nm in c(primary = "edges_primary_top1000_m1000to0_any.csv.gz", sensitivity = "edges_sensitivity_top500_m1000to0_nearest.csv.gz")) {
  e <- read.csv(file.path("results/arabidopsis_truth", nm)); regs <- sort(unique(e$regulator)); genes <- sort(unique(c(e$regulator, e$target)))
  tg <- lapply(split(match(e$target, genes), factor(e$regulator, levels = regs)), function(z) sort(unique(z))); J <- jac(tg, length(genes)); ff <- fam[regs]
  same <- outer(ff, ff, "=="); up <- upper.tri(J); nd <- J >= 0.5 & up
  x <- data.frame(n_families = length(unique(ff)), near_duplicate_pairs_J_ge_0.5 = sum(nd), near_duplicate_within_family_share = if (sum(nd)) mean(same[nd]) else NA,
                  pairs_J_ge_0.25 = sum(J >= 0.25 & up), pairs_J_ge_0.25_within_family_share = mean(same[J >= 0.25 & up]), mean_jaccard_within_family = mean(J[same & up]), mean_jaccard_between_families = mean(J[!same & up]))
  a <- stat_row(paste0("Arabidopsis DAP-seq, ", names(which(nm == c(primary = "edges_primary_top1000_m1000to0_any.csv.gz", sensitivity = "edges_sensitivity_top500_m1000to0_nearest.csv.gz")))), "regulators (TF-to-gene axis)", J, x, lengths(tg), length(genes))
  # family-level effective count and a family-aggregated target set (union of the targets of a family's members)
  fs <- lapply(split(seq_along(regs), ff), function(ix) sort(unique(unlist(tg[ix])))); Jf <- jac(fs, length(genes))
  a$row$mean_jaccard_between_family_unions <- mean(Jf[upper.tri(Jf)]); rows[[length(rows) + 1]] <- a$row
  if (nm == "edges_primary_top1000_m1000to0_any.csv.gz") { saveRDS(list(regs = regs, family = ff, cluster = a$clusters, J = J), file.path(out, "clusters_arabidopsis.rds")) }
}
## ---- CollecTRI (the primary truth of the planned CD4 T-cell dataset), whole table, regulators with at least 5 targets; no expression filter available ---------------------
d <- read.delim("data/human_truth/collectri.tsv", stringsAsFactors = FALSE); parts <- strsplit(d$source_genesymbol, "_", fixed = TRUE)
net <- unique(data.frame(tf = unlist(parts), target = rep(d$target_genesymbol, lengths(parts)), stringsAsFactors = FALSE)); net <- net[net$tf != net$target, ]
nt <- table(net$tf); keep <- names(nt)[nt >= 5]; net <- net[net$tf %in% keep, ]; genes <- sort(unique(c(net$tf, net$target)))
tg <- lapply(split(match(net$target, genes), factor(net$tf, levels = keep)), function(z) sort(unique(z)))
a <- stat_row("CollecTRI, whole table (regulators with >= 5 targets; no expression filter)", "regulators (TF-to-gene axis)", jac(tg, length(genes)), sizes = lengths(tg), ngene = length(genes)); rows[[length(rows) + 1]] <- a$row
## ---- not in the repository --------------------------------------------------------------------------------------------------------------------
tab <- do.call(rbind, lapply(rows, function(r) r[, intersect(names(r), names(rows[[1]]))]))
for (r in rows) for (n in setdiff(names(r), names(tab))) { if (!n %in% names(tab)) tab[[n]] <- NA; tab[match(r$truth, tab$truth) , n] <- NA }
ext <- do.call(rbind, lapply(rows, function(r) { x <- r[, setdiff(names(r), names(rows[[1]])), drop = FALSE]; if (ncol(x)) cbind(truth = r$truth, axis = r$axis, x) else NULL }))
write.csv(do.call(rbind, lapply(rows, function(r) r[, names(rows[[1]])])), file.path(out, "overlap_summary.csv"), row.names = FALSE)
write.csv(ext, file.path(out, "overlap_arabidopsis_family_detail.csv"), row.names = FALSE)
saveRDS(cl_out, file.path(out, "clusters_spent.rds"))
print(do.call(rbind, lapply(rows, function(r) r[, names(rows[[1]])])), digits = 3, row.names = FALSE); print(ext, digits = 3)
